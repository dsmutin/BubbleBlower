"""Compare greedy rankings on the same MetaMetro graph and explicit search budget."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from metametro.formats.cdbg.io import load_cdbg
from metametro.formats.cfa.io import load_cfa
from metametro.tables import read_yaml

from bubbleblower import __version__
from bubbleblower.bench_input import load_bench_graph
from bubbleblower.detect import detect_superbubbles
from bubbleblower.graph import adopt_cfa
from bubbleblower.ml_launch import FORBIDDEN_COLOUR_NAMESPACES
from bubbleblower.order_audit import fingerprints
from bubbleblower.search import greedy_search
from bubbleblower.structure import contig_walks, structure


def _shape(graph):
    paths = contig_walks(graph)
    return dict(**asdict(structure(graph)), walks=len(paths),
                walk_singletons=sum(len(p.nodes) == 1 for p in paths),
                longest_walk=max((len(p.nodes) for p in paths), default=0),
                superbubbles=len(detect_superbubbles(graph)))


def _load(args):
    if args.bench:
        if not args.layer:
            raise ValueError("select at least one layer for a registered bench")
        path, graph = load_bench_graph(args.bench, namespaces=tuple(args.layer))
        manifest = read_yaml(path / "manifest.yaml")
        if set(manifest["gold_namespaces"]).intersection(args.layer):
            raise ValueError("a reference layer was selected")
        identity = manifest["identity"]
    else:
        if args.layer:
            raise ValueError("archive mode uses all existing input layers")
        graph = adopt_cfa(load_cfa(args.archive / "coloured_cfa"), cdbg=load_cdbg(args.archive / "cdbg"))
        identity = fingerprints(graph, graph, [])
    graph.validate()
    layers = sorted({r["namespace"] for r in graph.cdbg.colors or []})
    if FORBIDDEN_COLOUR_NAMESPACES.intersection(name.lower() for name in layers):
        raise ValueError("remove reference layers before search")
    return graph, identity, layers


def main():
    """Write one JSON line per search. Superbubble counts are diagnostics only."""
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--bench")
    source.add_argument("--archive", type=Path, help="Prebuilt MetaMetro coloured_cfa/ and cdbg/ directory")
    parser.add_argument("--layer", action="append")
    parser.add_argument("--ranking", choices=["global", "component", "balanced", "continuity"],
                        help="Run just one search, with routing only if requested")
    parser.add_argument("--route-by", help="Pair links in balanced or continuity search")
    parser.add_argument("--mode", choices=["coverage", "multimodal"], default="coverage")
    parser.add_argument("--iterations", type=int, default=60)
    parser.add_argument("--max-instances", type=int, default=500)
    args = parser.parse_args()
    if args.iterations < 1 or args.max_instances < 1:
        parser.error("budgets must be positive")
    graph, identity, layers = _load(args)
    if args.route_by is not None and args.route_by not in layers:
        parser.error("routing layer is missing")
    if len(graph.cdbg.unitigs) > args.max_instances:
        parser.error("input exceeds --max-instances, specify an explicit comparison budget")
    initial = _shape(graph)
    settings = dict(mode=args.mode, max_iterations=args.iterations, max_instances=args.max_instances,
                    min_score_gain=0.001, max_debranch=0, max_runtime_s=None)
    variants = [("global", None), ("component", None), ("balanced", None)]
    if args.route_by:
        variants.append(("balanced", args.route_by))
    if args.ranking:
        if args.route_by and args.ranking not in {"balanced", "continuity"}:
            parser.error("--route-by requires balanced or continuity ranking")
        variants = [(args.ranking, args.route_by)]
    for ranking, route in variants:
        trace = []
        run = greedy_search(graph, ranking=ranking, route_by=route, candidate_trace=trace, **settings)
        run.graph.validate()
        if any(b.total - a.total <= settings["min_score_gain"] for a, b in zip(run.scores, run.scores[1:])):
            raise RuntimeError("non-improving transition")
        record = dict(
            version=__version__, bench=args.bench, identity=identity, layers=layers,
            coverage_source=graph.coverage_source, settings=settings, ranking=ranking, route_by=route,
            initial=initial, final=_shape(run.graph), scores=[asdict(s) for s in run.scores],
            stop="budget" if len(run.edits) == args.iterations else "exhausted",
            operations=dict(Counter(e.edit_type for e in run.edits)),
            primitives=dict(Counter(part.edit_type for step in run.edits
                                    for part in step.payload.get("parts", (step,)))),
            known_overlaps=sum(link.overlap is not None for link in graph.cdbg.links),
            edits=[dict(reason=e.reason, op=e.edit_type, sources=e.source_ids, targets=e.target_ids,
                        bubble=e.bubble_id) for e in run.edits],
            candidates=trace, **fingerprints(graph, run.graph, run.edits),
        )
        print(json.dumps(record, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
