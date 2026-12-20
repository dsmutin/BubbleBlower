"""Bootstrap wrapper over BubbleBlower debubbling runs.

Repeats full resolution across ``B`` replicates with resampling along one or
more axes (``seed``, ``namespaces``, ``reads``) and aggregates edit, link, and
contig confidence using stable sequence-derived keys rather than per-run ids.
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import random
import tempfile
from typing import Iterable

import metametro
from metametro.contracts.assembly import read_fastq
import yaml

from bubbleblower import __version__
from bubbleblower.bench_input import load_bench_graph
from bubbleblower.colour_reads import colour_from_fastq
from bubbleblower.contigs import contig_sequences
from bubbleblower.detect import detect_bubbles
from bubbleblower.graph import AssemblyGraph, sequence_hash
from bubbleblower.search import SearchResult, beam_search, greedy_search, mcmc_search

VALID_AXES = ("seed", "namespaces", "reads")
_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(sequence: str) -> str:
    return sequence.translate(_RC)[::-1]


def _canonical(sequence: str) -> str:
    rc = _revcomp(sequence)
    return sequence if sequence <= rc else rc


def _oriented(sequence: str, strand: str) -> str:
    return sequence if strand == "+" else _revcomp(sequence)


def _poisson(rng: random.Random, lam: float) -> float:
    """Draw a Poisson sample (Knuth for small lambda, normal approx for large)."""
    if lam <= 0.0:
        return 0.0
    if lam > 60.0:
        return max(0.0, round(rng.gauss(lam, math.sqrt(lam))))
    limit = math.exp(-lam)
    count = 0
    product = 1.0
    while product > limit:
        count += 1
        product *= rng.random()
    return float(count - 1)


def _oriented_junction(source: str, target: str, overlap: int | None) -> str:
    if (
        overlap is not None
        and overlap > 0
        and len(source) > overlap
        and len(target) > overlap
        and source[-overlap:] == target[:overlap]
    ):
        return _canonical(source[-(overlap + 1) :] + target[overlap : overlap + 1])
    pair = f"{sequence_hash(source)[:16]}:{sequence_hash(target)[:16]}"
    reverse = f"{sequence_hash(_revcomp(target))[:16]}:{sequence_hash(_revcomp(source))[:16]}"
    return min(pair, reverse)


def _link_overlap(link, k: object) -> int | None:
    if link.overlap is not None:
        return link.overlap
    if isinstance(k, int) and not isinstance(k, bool) and k > 1:
        return k - 1
    return None


def link_junction_key(graph: AssemblyGraph, link) -> str:
    """Return a canonical (k+1)-mer junction key for one link."""
    seqs = {unitig.unitig_id: unitig.sequence for unitig in graph.cdbg.unitigs}
    ori = link.orientation or "++"
    src_seq = _oriented(seqs[link.source], ori[0])
    tgt_seq = _oriented(seqs[link.target], ori[1])
    overlap = link.overlap
    if overlap is None:
        raw_k = graph.cdbg.metadata.get("k")
        overlap = int(raw_k) - 1 if isinstance(raw_k, int) and raw_k > 1 else None
    if overlap is not None and overlap > 0 and len(src_seq) > overlap and len(tgt_seq) > overlap:
        kmer = src_seq[-(overlap + 1) :] + tgt_seq[overlap : overlap + 1]
        return _canonical(kmer)
    pair = f"{sequence_hash(src_seq)[:16]}:{sequence_hash(tgt_seq)[:16]}"
    rev_pair = f"{sequence_hash(_revcomp(tgt_seq))[:16]}:{sequence_hash(_revcomp(src_seq))[:16]}"
    return min(pair, rev_pair)


def debranch_junction_key(edit) -> str:
    """Return the sequence-derived junction key of a debranch cut.

    Both stored orientations contribute, and the smaller key is kept, so the
    key does not depend on which reverse-complement twin is listed first.
    """
    sequences = edit.payload["endpoint_sequences"]
    keys = []
    for link in edit.payload["links"]:
        orientation = link.orientation or "++"
        source = _oriented(sequences[link.source], orientation[0])
        target = _oriented(sequences[link.target], orientation[1])
        junction = _oriented_junction(source, target, _link_overlap(link, edit.payload.get("k")))
        pair = f"{sequence_hash(source)[:16]}:{sequence_hash(target)[:16]}"
        reverse = f"{sequence_hash(_revcomp(target))[:16]}:{sequence_hash(_revcomp(source))[:16]}"
        keys.append(f"{junction}|{min(pair, reverse)}")
    return min(keys)


def _edit_target_signature(graph: AssemblyGraph, source_ids: tuple[str, ...]) -> str:
    seqs = {unitig.unitig_id: unitig.sequence for unitig in graph.cdbg.unitigs}
    tokens = sorted(_canonical(seqs[uid]) for uid in source_ids if uid in seqs)
    if not tokens:
        return ""
    return hashlib.sha256("|".join(tokens).encode("ascii")).hexdigest()[:16]


def _graph_namespaces(graph: AssemblyGraph) -> list[str]:
    seen: list[str] = []
    for row in graph.cdbg.colors:
        ns = str(row.get("namespace") or "default")
        if ns not in seen:
            seen.append(ns)
    return seen


def _subset_graph_namespaces(graph: AssemblyGraph, keep: set[str]) -> AssemblyGraph:
    """Return a copy of ``graph`` keeping only colour entries in ``keep`` namespaces."""
    updated = graph.copy()
    kept_ids = {
        int(row["color_id"])
        for row in updated.cdbg.colors
        if str(row.get("namespace") or "default") in keep and "color_id" in row
    }
    updated.cdbg.colors = [
        dict(row)
        for row in updated.cdbg.colors
        if str(row.get("namespace") or "default") in keep
    ]
    for unitig in updated.cdbg.unitigs:
        unitig.color_ids = [cid for cid in unitig.color_ids if cid in kept_ids]
        unitig.internal_edge_colors = [
            [cid for cid in group if cid in kept_ids]
            for group in unitig.internal_edge_colors
        ]
    for mapping in updated.cdbg.mapping:
        mapping.color_ids = [cid for cid in mapping.color_ids if cid in kept_ids]
    for link in updated.cdbg.links:
        link.color_ids = [cid for cid in link.color_ids if cid in kept_ids]
    return updated


def _resample_fastq_reads(
    graph: AssemblyGraph,
    fastq_paths: tuple[str, ...],
    rng: random.Random,
    *,
    k: int = 31,
    min_depth: int = 2,
) -> AssemblyGraph:
    """Resample FASTQ reads with replacement and recolour ``graph`` via ``colour_from_fastq``."""
    records: list[tuple[str, str]] = []
    for path in fastq_paths:
        records.extend(read_fastq(path))
    if not records:
        raise ValueError("no reads in the FASTQ files")
    sampled = [records[rng.randrange(len(records))] for _ in range(len(records))]
    with tempfile.TemporaryDirectory() as tmp:
        tmp_fq = Path(tmp) / "resampled.fastq"
        lines: list[str] = []
        for idx, (read_id, seq) in enumerate(sampled):
            lines.append(f"@{read_id}_bs{idx}")
            lines.append(seq)
            lines.append("+")
            lines.append("I" * len(seq))
        tmp_fq.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return colour_from_fastq(graph, [tmp_fq], k=k, min_depth=min_depth)


def _resample_coverage(graph: AssemblyGraph, rng: random.Random) -> AssemblyGraph:
    """Bootstrap-resample path/link coverage via Poisson draws with conserved node flow."""
    updated = graph.copy()
    orig_node = dict(updated.node_coverage)
    out_links: dict[str, list[str]] = {u.unitig_id: [] for u in updated.cdbg.unitigs}
    in_links: dict[str, list[str]] = {u.unitig_id: [] for u in updated.cdbg.unitigs}
    for link in updated.cdbg.links:
        out_links[link.source].append(link.link_id)
        in_links[link.target].append(link.link_id)
    # Resample internal branch unitigs and propagate to their incident links, then reconcile fork nodes.
    new_node: dict[str, float] = {}
    for uid, cov in orig_node.items():
        if len(in_links[uid]) == 1 and len(out_links[uid]) == 1:
            new_node[uid] = max(0.1, _poisson(rng, float(cov)))
    for link in updated.cdbg.links:
        lid = link.link_id
        if lid not in updated.link_coverage:
            continue
        if link.source in new_node:
            updated.link_coverage[lid] = new_node[link.source]
        elif link.target in new_node:
            updated.link_coverage[lid] = new_node[link.target]
        else:
            updated.link_coverage[lid] = max(0.1, _poisson(rng, float(updated.link_coverage[lid])))
    for uid, cov in orig_node.items():
        if uid in new_node:
            updated.node_coverage[uid] = new_node[uid]
            continue
        in_sum = sum(updated.link_coverage[lid] for lid in in_links[uid] if lid in updated.link_coverage)
        out_sum = sum(updated.link_coverage[lid] for lid in out_links[uid] if lid in updated.link_coverage)
        if in_sum > 0.0 and out_sum > 0.0:
            updated.node_coverage[uid] = 0.5 * (in_sum + out_sum)
        elif in_sum > 0.0:
            updated.node_coverage[uid] = in_sum
        elif out_sum > 0.0:
            updated.node_coverage[uid] = out_sum
        else:
            updated.node_coverage[uid] = max(0.1, _poisson(rng, float(cov)))
    if updated.read_support:
        for lid, sup in list(updated.read_support.items()):
            updated.read_support[lid] = _poisson(rng, float(sup))
    return updated


@dataclass(frozen=True)
class BootstrapReplicateSummary:
    """Sequence-keyed outputs from one bootstrap replicate."""

    replicate: int
    seed: int
    accepted_edits: tuple[tuple[str, str, str], ...]
    link_keys: tuple[str, ...]
    contigs: tuple[tuple[str, int], ...]
    namespaces_used: tuple[str, ...]


@dataclass(frozen=True)
class BootstrapResult:
    """Aggregated confidence tables and manifest metadata for ``B`` replicates."""

    replicates: int
    axes: tuple[str, ...]
    search: str
    base_seed: int
    replicate_seeds: tuple[int, ...]
    workers: int
    edit_rows: list[dict[str, object]]
    link_rows: list[dict[str, object]]
    contig_rows: list[dict[str, object]]
    colourings_used: list[dict[str, object]]


def _run_one_replicate(payload: dict) -> BootstrapReplicateSummary:
    replicate: int = payload["replicate"]
    rep_seed: int = payload["seed"]
    axes: tuple[str, ...] = payload["axes"]
    search: str = payload["search"]
    mode: str = payload["mode"]
    max_runtime_s: float | None = payload["max_runtime_s"]
    n_steps: int = payload["n_steps"]
    max_iterations: int = payload["max_iterations"]
    bench_name: str | None = payload["bench_name"]
    bench_root: str | None = payload["bench_root"]
    available_namespaces: tuple[str, ...] = payload["available_namespaces"]
    fastq_paths: tuple[str, ...] = payload["fastq_paths"]
    fastq_k: int = payload["fastq_k"]
    fastq_min_depth: int = payload["fastq_min_depth"]

    rng = random.Random(rep_seed)
    used_namespaces: tuple[str, ...] = available_namespaces

    if "namespaces" in axes and available_namespaces:
        size = rng.randint(1, len(available_namespaces))
        chosen = tuple(sorted(rng.sample(list(available_namespaces), size)))
        used_namespaces = chosen
        if bench_name is not None:
            _root, graph = load_bench_graph(bench_name, namespaces=chosen, root=bench_root)
        else:
            graph = _subset_graph_namespaces(payload["graph"], set(chosen))
    else:
        if bench_name is not None:
            _root, graph = load_bench_graph(
                bench_name,
                namespaces=available_namespaces or None,
                root=bench_root,
            )
        else:
            graph = payload["graph"].copy()

    if "reads" in axes:
        if fastq_paths:
            graph = _resample_fastq_reads(graph, fastq_paths, rng, k=fastq_k, min_depth=fastq_min_depth)
        else:
            graph = _resample_coverage(graph, rng)

    initial_graph = graph.copy()
    if search == "mcmc":
        found: SearchResult = mcmc_search(
            graph,
            n_steps=n_steps,
            seed=rep_seed,
            mode=mode,
            max_runtime_s=max_runtime_s,
        )
    elif search == "beam":
        found = beam_search(graph, max_iterations=max_iterations, mode=mode)
    else:
        found = greedy_search(
            graph,
            max_iterations=max_iterations,
            mode=mode,
            max_runtime_s=max_runtime_s,
        )

    accepted_keys: set[tuple[str, str, str]] = set()
    for step in found.steps:
        if not step.accepted or step.edit is None:
            continue
        if step.edit.edit_type == "debranch":
            junction = debranch_junction_key(step.edit)
            accepted_keys.add((junction, "debranch", junction))
            continue
        if not step.edit.bubble_id:
            continue
        target_sig = _edit_target_signature(initial_graph, step.edit.source_ids)
        accepted_keys.add((step.edit.bubble_id, step.edit.edit_type, target_sig))

    link_keys = tuple(sorted({link_junction_key(found.graph, link) for link in found.graph.cdbg.links}))
    contig_entries: dict[str, int] = {}
    try:
        contig_records = contig_sequences(found.graph)
    except ValueError:
        contig_records = [(u.unitig_id, u.sequence) for u in found.graph.cdbg.unitigs]
    for _cid, seq in contig_records:
        canon = _canonical(seq)
        chash = sequence_hash(canon)
        contig_entries[chash] = len(canon)

    return BootstrapReplicateSummary(
        replicate=replicate,
        seed=rep_seed,
        accepted_edits=tuple(sorted(accepted_keys)),
        link_keys=link_keys,
        contigs=tuple(sorted(contig_entries.items())),
        namespaces_used=used_namespaces,
    )


def run_bootstrap(
    graph: AssemblyGraph | None = None,
    *,
    replicates: int = 20,
    axes: Iterable[str] = ("seed",),
    search: str = "mcmc",
    seed: int = 42,
    mode: str = "coverage",
    workers: int = 1,
    max_runtime_s: float | None = 90.0,
    n_steps: int = 20,
    max_iterations: int = 25,
    bench_name: str | None = None,
    bench_root: str | Path | None = None,
    namespaces: Iterable[str] | None = None,
    fastq_paths: Iterable[str | Path] = (),
    fastq_k: int = 31,
    fastq_min_depth: int = 2,
) -> BootstrapResult:
    """Run ``replicates`` independent debubbling passes and aggregate confidence."""
    if replicates < 1:
        raise ValueError("replicates must be at least 1")
    if workers < 1:
        raise ValueError("workers must be at least 1")
    axes_tuple = tuple(dict.fromkeys(str(ax).strip() for ax in axes if str(ax).strip()))
    if not axes_tuple:
        raise ValueError(f"axes must be non-empty; valid axes: {VALID_AXES}")
    unknown = [ax for ax in axes_tuple if ax not in VALID_AXES]
    if unknown:
        raise ValueError(f"unknown bootstrap axis: {unknown}; valid axes: {VALID_AXES}")
    normalized_search = "greedy" if search == "none" else search
    if normalized_search not in {"greedy", "beam", "mcmc"}:
        raise ValueError(f"unknown search: {search}")
    if axes_tuple == ("seed",) and normalized_search != "mcmc":
        raise ValueError(
            "seed-only bootstrap requires search='mcmc'; greedy and beam search are deterministic and need 'reads' or 'namespaces'"
        )
    if graph is None and bench_name is None:
        raise ValueError("provide either graph or bench_name")

    if namespaces is not None:
        avail_ns = tuple(sorted({str(ns) for ns in namespaces}))
    elif graph is not None:
        avail_ns = tuple(sorted(_graph_namespaces(graph)))
    else:
        avail_ns = ()

    fq_tuple = tuple(str(Path(p)) for p in fastq_paths)
    rep_seeds = tuple(seed + i for i in range(replicates))
    payloads = [
        {
            "replicate": i,
            "seed": rep_seeds[i],
            "axes": axes_tuple,
            "search": normalized_search,
            "mode": mode,
            "max_runtime_s": max_runtime_s,
            "n_steps": n_steps,
            "max_iterations": max_iterations,
            "bench_name": bench_name,
            "bench_root": str(bench_root) if bench_root is not None else None,
            "available_namespaces": avail_ns,
            "fastq_paths": fq_tuple,
            "fastq_k": fastq_k,
            "fastq_min_depth": fastq_min_depth,
            "graph": graph,
        }
        for i in range(replicates)
    ]

    if workers > 1 and replicates > 1:
        with ProcessPoolExecutor(max_workers=min(workers, replicates)) as pool:
            summaries = list(pool.map(_run_one_replicate, payloads))
    else:
        summaries = [_run_one_replicate(p) for p in payloads]

    edit_counts: Counter[tuple[str, str, str]] = Counter()
    link_counts: Counter[str] = Counter()
    contig_counts: Counter[tuple[str, int]] = Counter()
    ns_counts: Counter[str] = Counter()

    for summary in summaries:
        for edit_key in summary.accepted_edits:
            edit_counts[edit_key] += 1
        for lkey in summary.link_keys:
            link_counts[lkey] += 1
        for ckey in summary.contigs:
            contig_counts[ckey] += 1
        for ns in summary.namespaces_used:
            ns_counts[ns] += 1

    edit_rows = [
        {
            "bubble_id": bubble_id,
            "edit_type": edit_type,
            "target_signature": target_sig,
            "count": count,
            "replicates": replicates,
            "confidence": count / replicates,
        }
        for (bubble_id, edit_type, target_sig), count in sorted(
            edit_counts.items(), key=lambda item: (-item[1], item[0])
        )
    ]
    link_rows = [
        {
            "link_key": lkey,
            "count": count,
            "replicates": replicates,
            "confidence": count / replicates,
        }
        for lkey, count in sorted(link_counts.items(), key=lambda item: (-item[1], item[0]))
    ]
    contig_rows = [
        {
            "contig_hash": chash,
            "length": length,
            "count": count,
            "replicates": replicates,
            "confidence": count / replicates,
        }
        for (chash, length), count in sorted(contig_counts.items(), key=lambda item: (-item[1], item[0]))
    ]

    source_kind = "bench" if bench_name is not None else ("fastq" if fq_tuple else "graph")
    colourings_used = [
        {
            "namespace": ns,
            "replicates_used": count,
            "source": source_kind,
            "schema_ref": "CAM1-110",
        }
        for ns, count in sorted(ns_counts.items())
    ]

    return BootstrapResult(
        replicates=replicates,
        axes=axes_tuple,
        search=normalized_search,
        base_seed=seed,
        replicate_seeds=rep_seeds,
        workers=workers,
        edit_rows=edit_rows,
        link_rows=link_rows,
        contig_rows=contig_rows,
        colourings_used=colourings_used,
    )


def _write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    lines = ["\t".join(header)]
    lines.extend("\t".join(row) for row in rows)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_bootstrap(result: BootstrapResult, directory: str | Path) -> Path:
    """Write ``bootstrap/`` confidence tables and ``manifest.yaml`` under ``directory``."""
    out = Path(directory)
    if out.name != "bootstrap":
        out = out / "bootstrap"
    out.mkdir(parents=True, exist_ok=True)

    _write_tsv(
        out / "edit_confidence.tsv",
        ["bubble_id", "edit_type", "target_signature", "count", "replicates", "confidence"],
        [
            [
                str(r["bubble_id"]),
                str(r["edit_type"]),
                str(r["target_signature"]),
                str(r["count"]),
                str(r["replicates"]),
                f"{float(r['confidence']):.6g}",
            ]
            for r in result.edit_rows
        ],
    )
    _write_tsv(
        out / "link_confidence.tsv",
        ["link_key", "count", "replicates", "confidence"],
        [
            [
                str(r["link_key"]),
                str(r["count"]),
                str(r["replicates"]),
                f"{float(r['confidence']):.6g}",
            ]
            for r in result.link_rows
        ],
    )
    _write_tsv(
        out / "contig_confidence.tsv",
        ["contig_hash", "length", "count", "replicates", "confidence"],
        [
            [
                str(r["contig_hash"]),
                str(r["length"]),
                str(r["count"]),
                str(r["replicates"]),
                f"{float(r['confidence']):.6g}",
            ]
            for r in result.contig_rows
        ],
    )

    manifest = {
        "schema": "bubbleblower.bootstrap.v1",
        "colourings_schema_ref": "CAM1-110",
        "replicates": result.replicates,
        "axes": list(result.axes),
        "search": result.search,
        "base_seed": result.base_seed,
        "replicate_seeds": list(result.replicate_seeds),
        "workers": result.workers,
        "colourings_used": result.colourings_used,
        "versions": {
            "bubbleblower": __version__,
            "metametro": getattr(metametro, "__version__", "unknown"),
        },
    }
    (out / "manifest.yaml").write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")
    return out
