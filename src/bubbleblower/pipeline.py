"""Detect, classify, and greedily edit a coloured graph."""

from __future__ import annotations

from pathlib import Path

from metametro.formats.cdbg.io import load_cdbg
from metametro.formats.cfa.io import load_cfa

from bubbleblower.classify import classify_bubble
from bubbleblower.detect import detect_bubbles
from bubbleblower.features import extract_features
from bubbleblower.graph import AssemblyGraph, adopt_cfa, from_cdbg
from bubbleblower.search import SearchResult, greedy_search


def _read_coverage(path: Path) -> dict[str, float] | None:
    if not path.is_file():
        return None
    rows: dict[str, float] = {}
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"empty coverage table: {path}")
    for line in lines[1:]:
        ident, value = line.split("\t")
        rows[ident] = float(value)
    return rows


def _check_coverage_complete(graph: AssemblyGraph, root: Path) -> None:
    missing_nodes = len(graph.cdbg.unitigs) - len(graph.node_coverage)
    missing_links = len(graph.cdbg.links) - len(graph.link_coverage)
    if missing_nodes:
        raise ValueError(
            f"CDBG at {root} is missing node coverage for {missing_nodes} unitigs; provide node_coverage.tsv"
        )
    if missing_links:
        raise ValueError(
            f"CDBG at {root} is missing link coverage for {missing_links} links; provide link_coverage.tsv"
        )


def load_assembly(path: str | Path, node_coverage: dict[str, float] | None = None) -> AssemblyGraph:
    """Load a MetaMetro CDBG or bench directory and validate the graph.

    When ``path`` is a MetaMetro bench directory containing ``cfa/`` and
    ``cdbg/`` (or a ``cdbg/`` directory beside a sibling ``cfa/`` with no
    local coverage TSVs), coverage is adopted from the CFA via
    :func:`bubbleblower.graph.adopt_cfa`. Otherwise ``node_coverage.tsv`` and
    ``link_coverage.tsv`` must cover every unitig and link; missing coverage
    raises ``ValueError`` before ``graph.validate()`` runs.
    """
    root = Path(path)
    if (root / "cfa" / "metadata.yaml").is_file() and (root / "cdbg" / "metadata.yaml").is_file():
        graph = adopt_cfa(load_cfa(root / "cfa"), cdbg=load_cdbg(root / "cdbg"))
    elif (
        node_coverage is None
        and not (root / "node_coverage.tsv").is_file()
        and not (root / "link_coverage.tsv").is_file()
        and (root.parent / "cfa" / "metadata.yaml").is_file()
    ):
        graph = adopt_cfa(load_cfa(root.parent / "cfa"), cdbg=load_cdbg(root))
    else:
        nodes = node_coverage if node_coverage is not None else _read_coverage(root / "node_coverage.tsv")
        links = _read_coverage(root / "link_coverage.tsv")
        graph = from_cdbg(load_cdbg(root), node_coverage=nodes, link_coverage=links)
    _check_coverage_complete(graph, root)
    graph.validate()
    return graph


def resolve(graph: AssemblyGraph, **kwargs) -> SearchResult:
    """Run greedy debubbling. The input graph is copied inside the search."""
    return greedy_search(graph, **kwargs)


def summarize(graph: AssemblyGraph, *, mode: str = "coverage") -> dict:
    """Classify current bubbles without editing."""
    bubbles = detect_bubbles(graph)
    posteriors = [classify_bubble(extract_features(graph, bubble), mode=mode) for bubble in bubbles]
    return {
        "n_bubbles": len(bubbles),
        "bubbles": [
            {
                "bubble_id": posterior.bubble_id,
                "p_error": posterior.p_error,
                "p_strain": posterior.p_strain,
                "p_other": posterior.p_other,
                "decision": posterior.decision,
                "confidence": posterior.confidence,
            }
            for posterior in posteriors
        ],
    }


def run_demo() -> dict:
    """Classify the built-in strain bubble without editing.

    The return value keeps ``status``, ``ok``, and ``input_path``.
    """
    from bubbleblower.fixtures import strain_bubble

    summary = summarize(strain_bubble())
    decision = summary["bubbles"][0]["decision"] if summary["bubbles"] else None
    return {
        "status": "resolved",
        "ok": decision == "strain",
        "input_path": None,
        "decision": decision,
        "n_bubbles": summary["n_bubbles"],
    }
