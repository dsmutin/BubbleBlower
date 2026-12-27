#!/usr/bin/env python3
"""Compare MetaMetro input colourings for BubbleBlower debubblers (#1172).

Evaluates ``none`` (colourless baseline), ``composition``, ``decaying``, and
``kraken2`` on a MetaMetro bench without ever loading gold ``taxon`` as input.
Missing colour layers on the build are reported as ``unavailable`` rather than
mocked.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
_METAMETRO = ROOT.parent / "metametro" / "src"
if _METAMETRO.is_dir():
    sys.path.insert(0, str(_METAMETRO))

from bubbleblower.bench_input import GOLD_NAMESPACES, load_bench_graph  # noqa: E402
from bubbleblower.classify import classify_bubble  # noqa: E402
from bubbleblower.debubblers import DEBUBBLERS, resolve_debubbler  # noqa: E402
from bubbleblower.detect import detect_bubbles  # noqa: E402
from bubbleblower.evaluate import classification_metrics, resolution_metrics  # noqa: E402
from bubbleblower.features import extract_features  # noqa: E402
from bubbleblower.search import greedy_search  # noqa: E402
from metametro.errors import ContractError  # noqa: E402
from metametro.tables import read_tsv  # noqa: E402

DEFAULT_NAMESPACES: tuple[str, ...] = ("none", "composition", "decaying", "kraken2")
RECOMMENDED_DEFAULT = "composition"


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


def compare_colourings(
    bench_name: str = "bubble_strain_3_n50",
    namespaces: tuple[str, ...] = DEFAULT_NAMESPACES,
    *,
    root: Path | str | None = None,
) -> dict[str, Any]:
    """Run greedy search and graph debubblers across ``namespaces`` on ``bench_name``.

    Raises ``ContractError`` if any requested namespace is gold ground truth
    (e.g. ``taxon``). A non-gold namespace absent from the bench build is
    recorded with ``status: "unavailable"`` instead of being mocked.
    """
    gold = [ns for ns in namespaces if ns.strip().lower() in GOLD_NAMESPACES]
    if gold:
        raise ContractError(
            [f"namespace {', '.join(gold)} is gold ground truth and must never be used as debubbler input"]
        )

    results: dict[str, Any] = {}
    for namespace in namespaces:
        requested = () if namespace == "none" else (namespace,)
        try:
            bench_dir, graph = load_bench_graph(bench_name, namespaces=requested, root=root)
        except ContractError as exc:
            if "has no colour namespace" not in str(exc):
                raise
            results[namespace] = {"status": "unavailable", "reason": str(exc)}
            continue

        truth = _mapped_truth(bench_dir, graph)
        by_source = {bubble.source: bubble for bubble in detect_bubbles(graph)}
        rows = [
            (row["type"], classify_bubble(extract_features(graph, by_source[row["source_id"]])))
            for row in truth
        ]
        classified = classification_metrics(rows)
        resolved = greedy_search(graph, max_iterations=60, patience=1, max_runtime_s=60.0)
        resolution = resolution_metrics(
            resolved.graph,
            truth,
            score_before=resolved.scores[0],
            score_after=resolved.scores[-1],
        )
        debubbler_scores: dict[str, dict[str, float]] = {}
        for debubbler in DEBUBBLERS:
            deb_graph = resolve_debubbler(graph, debubbler)
            debubbler_scores[debubbler] = resolution_metrics(deb_graph, truth)

        results[namespace] = {
            "status": "ok",
            "n_colours": len(graph.cdbg.colors or []),
            "classification": classified,
            "resolution": resolution,
            "debubblers": debubbler_scores,
        }

    return {
        "bench": bench_name,
        "recommended_default": RECOMMENDED_DEFAULT,
        "namespaces": results,
    }


def format_markdown_table(report: dict[str, Any]) -> str:
    """Render a compact Markdown comparison table from ``compare_colourings`` output."""
    lines = [
        "| namespace | status | cls AMBER F1 | AUROC | res AMBER F1 | delta_score | false_pops | kmer_divergence F1 | colour_topology F1 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for ns, entry in report["namespaces"].items():
        if entry["status"] != "ok":
            lines.append(f"| `{ns}` | unavailable | — | — | — | — | — | — | — |")
            continue
        cls = entry["classification"]
        res = entry["resolution"]
        deb = entry["debubblers"]
        lines.append(
            f"| `{ns}` | ok | {cls['amber_f1']:.4f} | {cls['auroc_error']:.4f} | "
            f"{res['amber_f1']:.4f} | {res['delta_score']:.2f} | {int(res['false_pops'])} | "
            f"{deb['kmer_divergence']['amber_f1']:.4f} | {deb['colour_topology']['amber_f1']:.4f} |"
        )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", default="bubble_strain_3_n50", help="MetaMetro bench name")
    parser.add_argument(
        "--namespaces",
        nargs="+",
        default=list(DEFAULT_NAMESPACES),
        help="colouring namespaces to compare (gold 'taxon' exits 2)",
    )
    parser.add_argument("--out", default=None, help="optional JSON output path")
    parser.add_argument("--markdown", action="store_true", help="print Markdown table instead of JSON")
    args = parser.parse_args(argv)
    try:
        report = compare_colourings(args.bench, tuple(args.namespaces))
    except ContractError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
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
