"""Evaluate the largest eligible physical junction on an existing MetaMetro GFA import."""

import argparse
import hashlib
import json
from dataclasses import asdict
from pathlib import Path

from bubbleblower.edits import revert
from bubbleblower.gfa import load_gfa
from bubbleblower.graph import semantic_signature
from bubbleblower.junction import _arms, junction_beam
from bubbleblower.structure import end_degrees, structure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gfa", type=Path)
    parser.add_argument("--width", type=int, default=4)
    parser.add_argument("--max-instances", type=int, required=True)
    parser.add_argument("--trials", type=int, default=64)
    parser.add_argument("--uid")
    args = parser.parse_args()
    graph, _ = load_gfa(args.gfa)
    d = end_degrees(graph)
    candidates = sorted((-(d[u, 0] + d[u, 1]), u) for u in graph.node_coverage
                        if min(d[u, 0], d[u, 1]) >= 2)
    uid = args.uid or next((u for _, u in candidates if _arms(graph, u)), None)
    if not uid:
        parser.error("no eligible junction")
    signature = semantic_signature(graph)
    result = junction_beam(graph, uid, width=args.width, max_instances=args.max_instances,
                           max_trials=args.trials)
    result.graph.validate()
    undo = result.graph
    for edit in reversed(result.edits):
        undo = revert(undo, edit)
    if signature != semantic_signature(undo) or signature != semantic_signature(graph):
        raise RuntimeError("graph changed or inverse failed")
    print(json.dumps(dict(
        sha256=hashlib.sha256(args.gfa.read_bytes()).hexdigest(),
        nodes=len(graph.node_coverage), links=len(graph.link_coverage), uid=uid,
        coverage=graph.coverage_source, ends=[d[uid, 0], d[uid, 1]],
        width=args.width, max_instances=args.max_instances, trials=args.trials,
        initial=asdict(structure(graph)), final=asdict(structure(result.graph)),
        selected=result.selected, truncated=result.truncated, trace=result.trace,
    ), allow_nan=False))


if __name__ == "__main__":
    main()
