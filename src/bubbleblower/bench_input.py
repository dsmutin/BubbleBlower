"""Load a generalised example from a MetaMetro benchbuild directory.

Mandatory tests keep their own fixtures. These helpers are for the example
runners, which must use the bench build rather than a second copy of the graph.
"""

from __future__ import annotations

import os
from pathlib import Path

from bubbleblower.graph import AssemblyGraph, adopt_cfa


BENCH_ROOT_ENV = "BUBBLEBLOWER_BENCH_ROOT"

# Gold ground-truth namespaces. They are scored, never loaded as input colours.
GOLD_NAMESPACES = ("taxon",)


def _bench_root(root: Path | str | None) -> Path | None:
    """``root``, else ``$BUBBLEBLOWER_BENCH_ROOT``, else ``None`` (MetaMetro repository)."""
    if root is not None:
        return Path(root)
    value = os.environ.get(BENCH_ROOT_ENV)
    return Path(value) if value else None


def _default_colourings(applied: list[str]) -> bool:
    """Whether manifest ``colourings`` look like a default build (``colourings=None``).

    MetaMetro does not record the request in the manifest. A default build runs
    every automatic colouring that can run, in registration order, starting
    with ``as_built``. An explicit selection either omits ``as_built``, names a
    non-automatic colouring, or breaks that order.
    """
    from metametro.bench.colourings import listed_colourings

    auto = [colouring for colouring, _namespace, is_auto in listed_colourings() if is_auto]
    if not applied or applied[0] != "as_built" or any(item not in auto for item in applied):
        return False
    positions = [auto.index(item) for item in applied]
    return positions == sorted(positions)


def check_reused_build(name: str, destination: Path) -> None:
    """Reject a bench directory that a current MetaMetro would not have written.

    A manifest without ``gold_namespaces`` predates gold ground truth outside
    the colour layers (MetaMetro 0.23.0). When ``canonical_identity(name)`` is
    known and the build used the default colourings, its ``identity.sha256``
    (or the manifest ``identity``) must equal it. A build with an explicit
    colouring selection, or a bench without a canonical identity (roxel, spb,
    communities), is not compared. Raises ``ContractError`` with a rebuild hint.
    """
    from metametro.errors import ContractError
    from metametro.tables import read_yaml

    hint = f"remove {destination} and rerun metametro benchbuild {name}"
    manifest_path = destination / "manifest.yaml"
    manifest = read_yaml(manifest_path) if manifest_path.is_file() else {}
    if "gold_namespaces" not in manifest:
        raise ContractError([f"bench {name} at {destination} has no gold_namespaces in manifest.yaml (stale build); {hint}"])
    try:
        from metametro.bench import canonical_identity
    except ImportError:
        return
    expected = canonical_identity(name)
    if expected is None or not _default_colourings([str(item) for item in manifest.get("colourings") or []]):
        return
    identity_path = destination / "identity.sha256"
    if identity_path.is_file():
        found = (identity_path.read_text(encoding="utf-8").split() or [""])[0]
    else:
        found = str(manifest.get("identity", ""))
    if found != expected:
        raise ContractError(
            [f"bench {name} at {destination} has identity {found or 'none'}, not the canonical {expected} (stale build); {hint}"]
        )


def ensure_bench(name: str, *, root: Path | str | None = None) -> Path:
    """Return the bench directory, building an in-process graph when it is absent.

    The directory is ``{root}/data/bench/{name}/...`` as in MetaMetro
    ``default_outdir``. ``root`` falls back to ``$BUBBLEBLOWER_BENCH_ROOT`` and
    then to the MetaMetro repository. A directory that is already built is
    checked with :func:`check_reused_build` before it is reused.
    """
    try:
        from metametro.bench.build import build
        from metametro.bench.paths import default_outdir
        from metametro.bench.registry import resolve
    except ImportError as exc:
        raise SystemExit(
            "metametro.bench is not importable. Install MetaMetro or set PYTHONPATH to its src."
        ) from exc
    spec = resolve(name)
    destination = default_outdir(spec, root=_bench_root(root))
    if (destination / "cfa" / "metadata.yaml").is_file() and (destination / "cdbg" / "metadata.yaml").is_file():
        check_reused_build(spec.name, destination)
        return destination
    if destination.exists() and any(destination.iterdir()):
        raise SystemExit(
            f"bench {spec.name} at {destination} is incomplete. Remove that directory and rerun "
            f"metametro benchbuild {spec.name}"
        )
    build(spec.name, outdir=destination)
    return destination


def load_bench_graph(
    name: str, *, namespaces: tuple[str, ...] | None = None, root: Path | str | None = None
) -> tuple[Path, AssemblyGraph]:
    """Build or reuse ``name`` and copy CFA coverage onto the compacted graph.

    Links without a CFA coverage (MEGAHIT builds) get one from
    :func:`bubbleblower.graph.split_link_coverage` when every unitig has coverage.

    ``namespaces`` keeps those colour layers from the MetaMetro ToCUMG. ``None``
    keeps every layer; an empty tuple drops every layer (a colourless baseline).
    A requested namespace that the build does not have raises ``ContractError``.
    ``taxon`` is gold ground truth since MetaMetro 0.20.0; requesting it raises
    ``ContractError`` even when the build still has that layer. Read it with
    ``metametro.bench.load_bench_gold``. ``root`` is passed to :func:`ensure_bench`.
    """
    from metametro.contracts.colour_filter import filter_colours
    from metametro.errors import ContractError
    from metametro.formats.cdbg.io import load_cdbg
    from metametro.formats.cfa.io import load_cfa

    gold = [namespace for namespace in namespaces or () if namespace.strip().lower() in GOLD_NAMESPACES]
    if gold:
        raise ContractError(
            [
                f"namespace {', '.join(gold)} is gold ground truth, not an input colouring; "
                "read it with metametro.bench.load_bench_gold"
            ]
        )

    root = ensure_bench(name, root=root)
    cfa = load_cfa(root / "cfa")
    cdbg = load_cdbg(root / "cdbg")
    if namespaces is not None and len(namespaces) == 0:
        cfa = filter_colours(cfa, color_ids=[])
        cdbg = filter_colours(cdbg, color_ids=[])
    elif namespaces:
        present = {row["namespace"] for row in cfa.colors}
        missing = [name for name in namespaces if name not in present]
        if missing:
            raise ContractError(
                [f"bench {name} has no colour namespace {', '.join(missing)} (has {', '.join(sorted(present))})"]
            )
        cfa = filter_colours(cfa, namespaces=namespaces)
        cdbg = filter_colours(cdbg, namespaces=namespaces)
    graph = adopt_cfa(cfa, cdbg=cdbg, coverage_source="cfa_coverage_column")
    return root, graph


def load_read_taxids(bench_dir: Path | str) -> dict[str, str]:
    """Read pre-generation read-to-genome taxids from ``ground_truth/read_to_genome.tsv``.

    Raises ``ContractError`` when the table is absent, empty, malformed, lacks
    ``read_id`` / ``genome_id`` columns, has blank ids, or contains duplicate
    ``read_id`` rows. Returned taxids are for evaluation only and must never be
    loaded onto ``AssemblyGraph`` as input colours.
    """
    from metametro.errors import ContractError
    from metametro.tables import read_tsv

    base = Path(bench_dir)
    path = base if base.is_file() else base / "ground_truth" / "read_to_genome.tsv"
    if not path.is_file():
        raise ContractError([f"missing pre-generation read taxid table: {path}"])
    try:
        header, rows = read_tsv(path)
    except ValueError as exc:
        raise ContractError([f"empty or malformed read_to_genome.tsv at {path}: {exc}"]) from exc
    if "read_id" not in header or "genome_id" not in header:
        raise ContractError([f"read_to_genome.tsv at {path} must have read_id and genome_id columns"])
    mapping: dict[str, str] = {}
    for index, row in enumerate(rows, start=2):
        read_id = (row.get("read_id") or "").strip()
        genome_id = (row.get("genome_id") or "").strip()
        if not read_id or not genome_id:
            raise ContractError([f"read_to_genome.tsv at {path} line {index} has empty read_id or genome_id"])
        if read_id in mapping:
            raise ContractError([f"duplicate read_id {read_id!r} in read_to_genome.tsv at {path}"])
        mapping[read_id] = genome_id
    if not mapping:
        raise ContractError([f"read_to_genome.tsv at {path} has no read rows"])
    return mapping


def read_taxid_colours(graph: AssemblyGraph, bench_dir: Path | str) -> dict[str, list[str]]:
    """Derive evaluation-only per-unitig genome taxids from ``read_to_genome.tsv`` and ``reads/reads.fastq``.

    Does not mutate ``graph`` or inject ``taxon`` colours into ``graph.cdbg.colors``.
    Raises ``ContractError`` when ``ground_truth/read_to_genome.tsv`` or ``reads/reads.fastq`` is absent.
    """
    from metametro.contracts.assembly import read_fastq
    from metametro.errors import ContractError

    base = Path(bench_dir)
    taxids = load_read_taxids(base)
    fastq_path = base / "reads" / "reads.fastq"
    if not fastq_path.is_file():
        fastq_path = base / "reads.fastq"
    if not fastq_path.is_file():
        raise ContractError([f"missing reads FASTQ for read_taxid_colours in {base}"])
    reads = read_fastq(fastq_path)
    _rc = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    unitig_taxids: dict[str, set[str]] = {u.unitig_id: set() for u in graph.cdbg.unitigs}
    for read_id, seq in reads:
        genome = taxids.get(read_id)
        if genome is None:
            continue
        rc_seq = seq.translate(_rc)[::-1]
        for unitig in graph.cdbg.unitigs:
            u_seq = unitig.sequence.upper()
            if u_seq in seq or u_seq in rc_seq or seq in u_seq or rc_seq in u_seq:
                unitig_taxids[unitig.unitig_id].add(genome)
    return {uid: sorted(vals) for uid, vals in unitig_taxids.items()}
