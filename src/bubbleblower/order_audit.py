"""Compare deterministic greedy continuations after changing just the first graph edit."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import defaultdict
from dataclasses import asdict, dataclass
from typing import Iterator

from metametro.tables import read_yaml

from bubbleblower import __version__
from bubbleblower.bench_input import load_bench_graph
from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import Edit
from bubbleblower.graph import AssemblyGraph, normalize_orientation, sequence_hash
from bubbleblower.score import score_graph
from bubbleblower.search import (
    _bubble_key,
    _classify_and_launch,
    _edit_adjust,
    _free_merges_allowed,
    greedy_search,
    propose_adjacent_merges,
    propose_edits,
)


@dataclass
class FirstMove:
    """One graph proposal, with the original launch and acceptance gates recorded."""

    graph: AssemblyGraph
    edit: Edit
    gate: str
    gain: float
    adjusted: float | None


def first_moves(
    graph: AssemblyGraph, *, mode: str, min_gain: float, max_instances: int, include_blocked: bool
) -> Iterator[FirstMove]:
    """Enumerate root proposals without changing search or enabling link cuts."""
    bubbles = detect_bubbles(graph)
    posts, decisions = _classify_and_launch(graph, bubbles, mode, None)
    base = score_graph(graph).total
    seen = set()

    def classify(child, edit, allowed, posterior, decision):
        gain = score_graph(child).total - base
        adjusted = gain + _edit_adjust(edit, posterior, decision) if allowed else None
        if not allowed:
            gate = "launch"
        elif gain <= min_gain:
            gate = "raw_gain"
        elif adjusted <= min_gain:
            gate = "adjusted_gain"
        else:
            gate = "eligible"
        return FirstMove(child, edit, gate, gain, adjusted)

    for bubble in bubbles:
        key = _bubble_key(bubble)
        decision = decisions[key]
        for child, edit in propose_edits(
            graph, bubble, decision=decision, max_instances=max_instances, skip_pairs=seen
        ):
            if len(child.cdbg.unitigs) <= max_instances:
                move = classify(child, edit, True, posts[key], decision)
                if move.gate == "eligible" or include_blocked:
                    yield move
    if _free_merges_allowed(decisions):
        for child, edit in propose_adjacent_merges(graph, max_instances=max_instances, skip_pairs=seen):
            move = classify(child, edit, True, None, None)
            if move.gate == "eligible" or include_blocked:
                yield move
    if include_blocked:
        # Keep rejected proposals separate so they cannot suppress an eligible merge.
        for bubble in bubbles:
            action = decisions[_bubble_key(bubble)].action
            for child, edit in propose_edits(graph, bubble, max_instances=max_instances, skip_pairs=seen):
                family = "split" if edit.edit_type == "split" else "merge"
                if family != action and len(child.cdbg.unitigs) <= max_instances:
                    yield classify(child, edit, False, None, None)


def _digest(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _origins(initial, edits):
    roots = {unit.unitig_id: (unit.unitig_id,) for unit in initial.cdbg.unitigs}
    primitives = (part for step in edits for part in step.payload.get("parts", (step,)))
    for edit in primitives:
        pieces = [roots.pop(uid) for uid in edit.source_ids]
        if edit.edit_type == "merge" and edit.target_ids[0] in edit.source_ids:
            pieces.sort()
        origin = tuple(item for part in pieces for item in part)
        for uid in edit.target_ids:
            roots[uid] = origin
    return roots


def fingerprints(initial: AssemblyGraph, graph: AssemblyGraph, edits: list[Edit]) -> dict:
    """Compare oriented topology and observations relative to one fixed input.

    Original unitigs anchor the comparison. Distinguish split siblings by their
    oriented neighbours. Repeated indistinguishable anchors make equality inconclusive.
    """
    roots = _origins(initial, edits)
    units = graph.cdbg.unitigs
    links = graph.cdbg.links
    local = {u.unitig_id: (roots[u.unitig_id], sequence_hash(u.sequence)) for u in units}
    context = defaultdict(list)
    for link in links:
        ends = normalize_orientation(link.orientation), link.overlap
        context[link.source].append(("out", local[link.target], ends))
        context[link.target].append(("in", local[link.source], ends))
    anchor = {uid: _digest((item, sorted(context[uid], key=repr))) for uid, item in local.items()}
    nodes = sorted(anchor.values())
    arcs = {l.link_id: (anchor[l.source], anchor[l.target], normalize_orientation(l.orientation), l.overlap)
            for l in links}
    families = sorted(sorted(anchor[uid] for uid in group)
                      for group in graph.cdbg.metadata.get("bubbleblower_split_families", []))
    topology = _digest((nodes, sorted(arcs.values(), key=repr)))
    observations = defaultdict(list)
    for row in graph.cdbg.color_weights or []:
        observations[row["target_type"], row["target_id"]].append((int(row["color_id"]), float(row["weight"])))

    def obs(kind, name):
        return sorted(observations[kind, name])

    mapping = {row.cfa_node_id: row for row in graph.cdbg.mapping}
    evidence = []
    for u in units:
        uid = u.unitig_id
        members = [(mapping[m].length, sorted(mapping[m].color_ids), obs("node", m)) for m in u.members]
        inner = [(sorted(u.internal_edge_colors[i]) if i < len(u.internal_edge_colors) else None,
                  obs("edge", eid)) for i, eid in enumerate(u.internal_edge_ids)]
        evidence.append(_digest((anchor[uid], graph.node_coverage[uid], sorted(u.color_ids),
                                 sorted(graph.colour_weights.get(uid, {}).items()), members, inner, u.internal_overlaps)))
    for link in links:
        lid = link.link_id
        evidence.append(_digest((arcs[lid], graph.link_coverage[lid], sorted(link.color_ids),
                                 obs("edge", lid), graph.read_support.get(lid))))
    return dict(topology=topology, evidence=_digest((sorted(evidence), families)),
                ambiguous=len(set(nodes)) != len(nodes))


def _describe(edit):
    return dict(operation=edit.edit_type, sources=edit.source_ids, targets=edit.target_ids,
                bubble=edit.bubble_id, reason=edit.reason, priority=edit.payload.get("split_priority"))


def audit_order(
    graph: AssemblyGraph, *, mode: str = "coverage", iterations: int = 60,
    min_gain: float = 0.001, max_instances: int = 500, include_blocked: bool = False,
) -> Iterator[dict]:
    """Yield the baseline followed by each alternative with the same total edit budget."""
    if mode not in {"coverage", "multimodal"}:
        raise ValueError("order audit requires coverage or multimodal mode")
    if not math.isfinite(min_gain):
        raise ValueError("min_gain must be finite")
    if iterations < 1 or max_instances < 1:
        raise ValueError("iterations and max_instances must be positive")
    graph.validate()
    options = dict(mode=mode, min_score_gain=min_gain, max_instances=max_instances,
                   max_runtime_s=None, max_debranch=0)
    baseline = greedy_search(graph, max_iterations=iterations, **options)

    def report(result, edits, gate, gain, adjusted):
        return dict(gate=gate, first_gain=gain, adjusted_gain=adjusted,
                    trajectory=[_describe(e) for e in edits],
                    stop="budget" if len(edits) == iterations else "exhausted",
                    score=asdict(result.scores[-1]), **fingerprints(graph, result.graph, edits))

    first = baseline.edits[0] if baseline.edits else None
    gain = baseline.scores[1].total - baseline.scores[0].total if first else None
    yield report(baseline, baseline.edits, "baseline", gain, None)
    for move in first_moves(graph, mode=mode, min_gain=min_gain, max_instances=max_instances,
                            include_blocked=include_blocked):
        if first and _describe(first) == _describe(move.edit):
            continue
        result = greedy_search(move.graph, max_iterations=iterations - 1, **options)
        yield report(result, [move.edit, *result.edits], move.gate, move.gain, move.adjusted)


def trace_splits(graph: AssemblyGraph, *, mode: str = "coverage", iterations: int = 60,
                 max_instances: int = 500) -> Iterator[dict]:
    """Rescore each launch-approved split along the unmodified greedy trajectory."""
    if iterations < 1 or max_instances < 1:
        raise ValueError("iterations and max_instances must be positive")
    graph.validate()
    frames = []
    result = greedy_search(graph, mode=mode, max_iterations=iterations, max_instances=max_instances,
                           max_runtime_s=None, max_debranch=0, frames=frames)
    for step, state in enumerate(frames):
        bubbles = detect_bubbles(state)
        _, decisions = _classify_and_launch(state, bubbles, mode, None)
        before = result.scores[step]
        proposals = []
        for bubble in bubbles:
            decision = decisions[_bubble_key(bubble)]
            if decision.action != "split":
                continue
            for child, edit in propose_edits(state, bubble, decision=decision):
                if len(child.cdbg.unitigs) > max_instances:
                    continue
                after = score_graph(child)
                delta = {key: getattr(after, key) - getattr(before, key)
                         for key in ("total", "coverage", "flow", "topology", "complexity", "colour", "read_support")}
                proposals.append(dict(edit=_describe(edit), delta=delta,
                                      adjusted=delta["total"] + _edit_adjust(edit, decision.posterior, decision)))
        chosen = _describe(result.edits[step]) if step < len(result.edits) else None
        yield dict(step=step, splits=proposals, chosen=chosen, score=asdict(before))


def main() -> None:
    """Print one JSON record per run on a MetaMetro build."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench")
    parser.add_argument("--layer", action="append", required=True, dest="layers")
    parser.add_argument("--mode", choices=("coverage", "multimodal"), default="coverage")
    parser.add_argument("--iterations", type=int, default=60)
    parser.add_argument("--max-instances", type=int, default=500)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--include-blocked", action="store_true")
    group.add_argument("--trace-splits", action="store_true")
    args = parser.parse_args()
    path, graph = load_bench_graph(args.bench, namespaces=tuple(args.layers))
    manifest = read_yaml(path / "manifest.yaml")
    gold = set(manifest["gold_namespaces"])
    if gold.intersection(args.layers):
        parser.error("reference namespaces cannot enter the search")
    identity = manifest["identity"]
    options = dict(mode=args.mode, iterations=args.iterations, max_instances=args.max_instances)
    settings = dict(**options, min_gain=0.001, include_blocked=args.include_blocked,
                    trace_splits=args.trace_splits, max_debranch=0, max_runtime_s=None)
    records = (trace_splits(graph, **options) if args.trace_splits
               else audit_order(graph, include_blocked=args.include_blocked, **options))
    for row in records:
        print(json.dumps(dict(bench=args.bench, layers=args.layers, identity=identity,
                              metametro=manifest["metametro_version"], bubbleblower=__version__,
                              settings=settings, **row), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
