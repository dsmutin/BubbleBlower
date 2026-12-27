#!/usr/bin/env python3
"""Reproducible comparison runner for BubbleBlower debubbling and assembler manifests (#230, #231).

Reads ``examples/half/manifest.yaml`` for the pinned MetaMetro bench, seed, and
recorded assembler commands. Reports AMBER F1, contig F1, misassemblies,
mismatches per 100 kbp, N50, and runtime. External assemblers whose binaries or
local inputs are absent in this environment are reported honestly as
``unavailable`` rather than mocked; when all prerequisites are present, passing
``--run-external`` executes the recorded commands and scores their assemblies.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
_METAMETRO = ROOT.parent / "metametro" / "src"
if _METAMETRO.is_dir():
    sys.path.insert(0, str(_METAMETRO))

from bubbleblower.assembly_metrics import (  # noqa: E402
    contig_f1_against_references,
    n50,
    quast_like,
)
from bubbleblower.bench_input import load_bench_graph  # noqa: E402
from bubbleblower.contigs import contig_sequences  # noqa: E402
from bubbleblower.debubblers import DEBUBBLERS, resolve_debubbler  # noqa: E402
from bubbleblower.evaluate import resolution_metrics  # noqa: E402
from bubbleblower.search import greedy_search  # noqa: E402
from metametro.tables import read_tsv  # noqa: E402

MANIFEST_PATH = Path(__file__).resolve().parent / "manifest.yaml"


def load_manifest(path: Path = MANIFEST_PATH) -> dict[str, Any]:
    """Load and return the reproducibility manifest YAML."""
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def _which(binary: str, env_var: str | None = None) -> str | None:
    if env_var and os.environ.get(env_var):
        candidate = os.environ[env_var]
        if Path(candidate).is_file() and os.access(candidate, os.X_OK):
            return candidate
    if os.path.sep in binary:
        candidate_path = Path(binary)
        if candidate_path.is_file() and os.access(candidate_path, os.X_OK):
            return str(candidate_path)
        return None
    return shutil.which(binary)


def _mapped_truth(root: Path, graph: Any) -> list[dict[str, str]]:
    _header, truth = read_tsv(root / "ground_truth" / "bubbles.tsv")
    unitig_of = {
        member: unitig.unitig_id
        for unitig in graph.cdbg.unitigs
        for member in unitig.members
    }
    mapped: list[dict[str, str]] = []
    for row in truth:
        item = dict(row)
        item["source_id"] = unitig_of[item["source_id"]]
        item["sink_id"] = unitig_of[item["sink_id"]]
        item["branch_ids"] = ",".join(unitig_of[b] for b in item["branch_ids"].split(","))
        mapped.append(item)
    return mapped


def _emitted_sequences(graph: Any) -> list[str]:
    """Walk contigs when links declare overlaps; otherwise emit unitig sequences."""
    if graph.cdbg.links and all(link.overlap is not None for link in graph.cdbg.links):
        return [seq for _cid, seq in contig_sequences(graph)]
    return [u.sequence for u in graph.cdbg.unitigs]


def _offline_reference_sequences(graph: Any, truth: list[dict[str, str]]) -> list[str]:
    """Non-error unitig sequences from the synthetic bench used for offline contig metrics."""
    error_branches = {
        row["branch_ids"].split(",")[-1]
        for row in truth
        if row["type"] == "error"
    }
    return [u.sequence for u in graph.cdbg.unitigs if u.unitig_id not in error_branches]


def _apply_seed(seed: int) -> None:
    """Seed Python and NumPy RNGs from the manifest for repeatable runs."""
    random.seed(seed)
    np.random.seed(seed)


def _run_external_assembler(
    name: str,
    spec: dict[str, Any],
    *,
    work_dir: Path,
    out_root: Path,
    minimap2_bin: str,
    min_align: int,
    bench_name: str,
) -> dict[str, Any]:
    """Execute one manifest assembler command and score its output assembly with quast_like."""
    out_dir = out_root / name
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd_template = str(spec.get("pop_command") or spec.get("command") or "")
    fmt_vars = {
        "reads_r1": str(work_dir / "reads_R1.fastq"),
        "reads_r2": str(work_dir / "reads_R2.fastq"),
        "ont_reads": str(work_dir / "reads_ont.fastq"),
        "out_keep": str(out_dir / "keep"),
        "out_pop": str(out_dir / "pop"),
        "out_megahit": str(out_dir / "megahit"),
        "out_flye": str(out_dir / "flye"),
        "out_dir": str(out_dir),
    }
    rendered = cmd_template.format(**fmt_vars)
    t0 = time.perf_counter()
    proc = subprocess.run(
        ["bash", "-lc", rendered],
        check=False,
        capture_output=True,
        text=True,
    )
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"assembler {name} failed (exit {proc.returncode}): {proc.stderr.strip()}")

    fasta_candidates = [
        out_dir / "contigs.fasta",
        out_dir / "pop" / "contigs.fasta",
        out_dir / "megahit" / "final.contigs.fa",
        out_dir / "flye" / "assembly.fasta",
    ]
    assembly_fasta = next((p for p in fasta_candidates if p.is_file()), None)
    references_fasta = work_dir / "references.fasta"
    if assembly_fasta is None or not references_fasta.is_file():
        raise RuntimeError(
            f"assembler {name} finished but expected assembly FASTA or {references_fasta} is missing"
        )
    scored = quast_like(assembly_fasta, references_fasta, minimap2=minimap2_bin, min_align=min_align)
    return {
        "method": name.replace("_", " "),
        "bench": bench_name,
        "status": "ok",
        "command": rendered,
        "amber_f1": None,
        "contig_f1": scored["contig_f1"],
        "misassemblies": scored["misassemblies"],
        "mismatches_per_100kbp": scored["mismatches_per_100kbp"],
        "n50": scored["n50"],
        "runtime_s": elapsed,
    }


def run_comparison(
    manifest_path: Path = MANIFEST_PATH,
    *,
    bench_root: Path | str | None = None,
    work_dir: Path | str | None = None,
    run_external: bool = False,
    external_out_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Execute deterministic BubbleBlower rows and check/run external assembler baselines."""
    manifest = load_manifest(manifest_path)
    seed = int(manifest["seed"])
    _apply_seed(seed)

    offline_cfg = manifest["pinned_benches"]["offline_bubble_bench"]
    bench_name = str(offline_cfg["name"])
    namespace = str(offline_cfg["namespace"])

    bench_dir, graph = load_bench_graph(bench_name, namespaces=(namespace,), root=bench_root)
    truth = _mapped_truth(bench_dir, graph)
    references = _offline_reference_sequences(graph, truth)

    rows: list[dict[str, Any]] = []

    # 1. BubbleBlower greedy_search (merge/split/pop via EditProposal)
    _apply_seed(seed)
    t0 = time.perf_counter()
    resolved = greedy_search(graph, max_iterations=60, patience=1, max_runtime_s=60.0)
    elapsed = time.perf_counter() - t0
    res_metrics = resolution_metrics(
        resolved.graph,
        truth,
        score_before=resolved.scores[0],
        score_after=resolved.scores[-1],
    )
    contigs = _emitted_sequences(resolved.graph)
    cf1 = contig_f1_against_references(contigs, references)
    rows.append(
        {
            "method": "BubbleBlower greedy_search",
            "bench": bench_name,
            "status": "ok",
            "amber_f1": res_metrics["amber_f1"],
            "contig_f1": cf1["contig_f1"],
            "misassemblies": cf1["misassemblies"],
            "mismatches_per_100kbp": cf1["mismatches_per_100kbp"],
            "n50": float(n50([len(c) for c in contigs])),
            "runtime_s": elapsed,
        }
    )

    # 2. BubbleBlower graph debubblers (kmer_divergence, colour_topology)
    for deb in DEBUBBLERS:
        _apply_seed(seed)
        t0 = time.perf_counter()
        deb_graph = resolve_debubbler(graph, deb)
        elapsed = time.perf_counter() - t0
        res_m = resolution_metrics(deb_graph, truth)
        contigs = _emitted_sequences(deb_graph)
        cf1 = contig_f1_against_references(contigs, references)
        rows.append(
            {
                "method": f"BubbleBlower {deb}",
                "bench": bench_name,
                "status": "ok",
                "amber_f1": res_m["amber_f1"],
                "contig_f1": cf1["contig_f1"],
                "misassemblies": cf1["misassemblies"],
                "mismatches_per_100kbp": cf1["mismatches_per_100kbp"],
                "n50": float(n50([len(c) for c in contigs])),
                "runtime_s": elapsed,
            }
        )

    # 3. External assembler baselines (honest availability check or real execution via --run-external)
    minimap2_bin = _which(str(manifest.get("aligner", {}).get("binary", "minimap2")), "MINIMAP2")
    resolved_work_dir = Path(work_dir) if work_dir is not None else (ROOT / "examples" / "half" / "work" / "close")
    close_cfg = manifest["pinned_benches"]["close_strains_half"]
    close_bench_name = str(close_cfg["name"])
    min_align = int(close_cfg.get("min_align", 200))
    out_root = Path(external_out_dir) if external_out_dir is not None else (resolved_work_dir / "external_runs")

    for name, spec in manifest["assemblers"].items():
        binary = str(spec["binary"])
        found = _which(binary)
        missing: list[str] = []
        if not found:
            missing.append(f"binary:{binary}")
        if not minimap2_bin:
            missing.append("binary:minimap2")
        if not resolved_work_dir.is_dir():
            missing.append("inputs:examples/half/work/close")
        if not missing and run_external:
            assert minimap2_bin is not None
            rows.append(
                _run_external_assembler(
                    name,
                    spec,
                    work_dir=resolved_work_dir,
                    out_root=out_root,
                    minimap2_bin=minimap2_bin,
                    min_align=min_align,
                    bench_name=close_bench_name,
                )
            )
        else:
            rows.append(
                {
                    "method": name.replace("_", " "),
                    "bench": close_bench_name,
                    "status": "unavailable" if missing else "ready_external",
                    "missing": missing,
                    "amber_f1": None,
                    "contig_f1": None,
                    "misassemblies": None,
                    "mismatches_per_100kbp": None,
                    "n50": None,
                    "runtime_s": None,
                }
            )

    return {
        "metametro_version": manifest["metametro_version"],
        "metametro_commit": manifest["metametro_commit"],
        "seed": seed,
        "rows": rows,
    }


def format_markdown_table(report: dict[str, Any]) -> str:
    """Format unified comparison table with bench and all #230 metric columns."""
    lines = [
        "| method | bench | status | AMBER F1 | contig F1 | misassemblies | mismatches / 100 kbp | N50 | runtime (s) |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in report["rows"]:
        if row["status"] != "ok":
            note = f"unavailable ({', '.join(row.get('missing', []))})" if row.get("missing") else row["status"]
            lines.append(f"| {row['method']} | `{row['bench']}` | {note} | — | — | — | — | — | — |")
            continue
        amber_str = "—" if row["amber_f1"] is None else f"{row['amber_f1']:.4f}"
        lines.append(
            f"| {row['method']} | `{row['bench']}` | ok | {amber_str} | {row['contig_f1']:.4f} | "
            f"{int(row['misassemblies'])} | {row['mismatches_per_100kbp']:.1f} | "
            f"{int(row['n50'])} | {row['runtime_s']:.3f} |"
        )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", default=str(MANIFEST_PATH), help="path to manifest.yaml")
    parser.add_argument("--out", default=None, help="optional JSON output path")
    parser.add_argument("--markdown", action="store_true", help="print Markdown table instead of JSON")
    parser.add_argument(
        "--run-external",
        action="store_true",
        help="execute recorded external assembler commands when binaries and inputs are available",
    )
    args = parser.parse_args(argv)
    report = run_comparison(Path(args.manifest), run_external=args.run_external)
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.markdown:
        print(format_markdown_table(report))
    else:
        print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
