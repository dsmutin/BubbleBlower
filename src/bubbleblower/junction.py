"""Experimental, explicitly targeted two-ply search. No automatic launch."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from bubbleblower.components import ComponentScores
from bubbleblower.continuity import split_merges, unresolved_walks
from bubbleblower.edits import Edit, _cut_twins, split_instance
from bubbleblower.graph import AssemblyGraph, normalize_orientation
from bubbleblower.route_mcts import RouteTree
from bubbleblower.routes import route_beam
from bubbleblower.score import score_graph
from bubbleblower.structure import end_degrees, structural_veto, structure


@dataclass
class JunctionResult:
    """The selected endpoint, reversible primitive history and all assessments."""

    graph: AssemblyGraph
    edits: tuple[Edit, ...] = ()
    trace: list[dict] = field(default_factory=list)
    selected: int | None = None
    truncated: bool = False


def _arms(graph: AssemblyGraph, uid: str):
    """One link ID per physical neighbour. Exclude loops and repeated neighbours."""
    sides = ({}, {})
    seen = set()
    for link in graph.cdbg.links:
        if uid not in (link.source, link.target) or link.link_id in seen:
            continue
        if link.source == link.target:
            return None
        strand = normalize_orientation(link.orientation)
        source = uid == link.source
        side = int(strand[0] == "+" if source else strand[1] == "-")
        other = link.target if source else link.source
        if any(other in end.values() for end in sides):
            return None
        twins = _cut_twins(graph, link.link_id)
        seen.update(twins)
        sides[side][min(twins)] = other
    if min(map(len, sides)) < 2:
        return None
    return sides


def _routes(graph, sides, width):
    flows = [{lid: graph.node_coverage[uid] for lid, uid in side.items()} for side in sides]
    if any(not sum(end.values()) for end in flows):
        return []
    return route_beam(*flows, width=width)


def junction_beam(
    graph: AssemblyGraph, uid: str, *, width: int = 4, depth: int = 2,
    max_instances: int = 500, max_trials: int = 64, min_gain: float = 0.001,
    routing: str = "exclusive", support=(), max_extra: int = 2,
    simulations: int = 32, seed: int = 42,
) -> JunctionResult:
    """Try alternative partitions at a named node, then a join or a neighbour split.

    This diagnostic explicitly probes a junction even outside a simple bubble.
    Its copy-all control never competes. The initial graph remains eligible
    throughout. No partial branch is committed on a budget cutoff.

    Optional "shared" or "mcts" routing changes only the first junction.
    Give support as pairs of physical link IDs from opposite sides. Any
    unexplained guide crossing vetoes committing a candidate. The original
    neighbour and join previews remain available at depth two.
    """
    if any(type(n) is not int or n < 1 for n in (width, depth, max_trials, max_instances)):
        raise ValueError("budgets must be positive integers")
    if depth > 2 or not math.isfinite(min_gain) or min_gain < 0:
        raise ValueError("depth must be 1 or 2 and min_gain finite and nonnegative")
    graph.validate()
    if any(not math.isfinite(c) or c < 0 for coverage in (graph.node_coverage, graph.link_coverage)
           for c in coverage.values()):
        raise ValueError("coverage must be finite and nonnegative")
    graph.unitig(uid)
    sides = _arms(graph, uid)
    if not sides:
        raise ValueError("require two or more distinct neighbours per end, without loops or repeats")
    if len(graph.cdbg.unitigs) + min(map(len, sides)) - 1 > max_instances:
        raise ValueError("first split exceeds max_instances")
    if routing == "exclusive":
        if support:
            raise ValueError("select shared or mcts routing to supply crossing support")
        routes = _routes(graph, sides, min(width, max_trials))
        if not routes:
            raise ValueError("no positive coverage at a junction end")
    elif routing in {"shared", "mcts"}:
        flows = [{lid: graph.node_coverage[v] for lid, v in side.items()} for side in sides]
        canonical = {twin: lid for side in sides for lid in side for twin in _cut_twins(graph, lid)}
        pairs = [tuple(canonical.get(lid, lid) for lid in pair) for pair in support]
        tree = RouteTree(*flows, pairs, max_extra=max_extra)
        limit = min(width, max_trials)
        routes = tree.mcts(simulations, seed=seed)[:limit] if routing == "mcts" else tree.beam(limit)
    else:
        raise ValueError("unknown junction routing")
    result = JunctionResult(graph.copy(), truncated=width > max_trials)
    scope = ComponentScores(graph)
    base = score_graph(graph)
    best = None
    frontier = []

    def assess(child, steps, kind, parent=None):
        nonlocal best
        before, original, after = scope.views(child, steps[0])
        local_gain = score_graph(after).total - original.total
        global_gain = score_graph(child).total - base.total
        prior, shape = structure(before), structure(after)
        walk_gain = unresolved_walks(before, prior) - unresolved_walks(after, shape)
        branch_gain = prior.branch_excess - shape.branch_excess
        veto = structural_veto(prior, shape, "split")
        if not veto and walk_gain < 0:
            veto = "more_unresolved_walks"
        if not veto and steps[0].payload.get("guide_misses"):
            veto = "missing_guide_crossing"
        eligible = kind != "copy_control" and not veto and min(local_gain, global_gain) > min_gain
        index = len(result.trace)
        result.trace.append(dict(
            kind=kind, parent=parent, local_gain=local_gain, global_gain=global_gain,
            walk_gain=walk_gain, branch_gain=branch_gain, veto=veto, eligible=eligible,
            targets=[e.source_ids for e in steps],
            partitions=[e.payload.get("route_groups") for e in steps],
        ))
        if routing != "exclusive" and kind != "copy_control":
            result.trace[-1].update(guide_misses=steps[0].payload["guide_misses"],
                                    extra=steps[0].payload["extra"])
        rank = (walk_gain, branch_gain, local_gain, global_gain)
        if eligible and (best is None or rank > best):
            best = rank
            result.graph, result.edits, result.selected = child, steps, index
        return index

    def trial(state, target, groups, steps, kind, parent=None, plan=None):
        if len(result.trace) >= max_trials:
            result.truncated = True
            return
        if len(state.cdbg.unitigs) + len(groups) - 1 > max_instances:
            result.truncated = True
            return
        if plan is None:
            child, edit = split_instance(state, target, [list(group) for group in groups])
        else:
            exclusive, shared = plan.split_args()
            child, edit = split_instance(state, target, exclusive, share_to=shared)
            edit.payload.update(guide_misses=plan.missed, extra=plan.copies)
            edit.reason += f" routing={routing} extra={plan.copies} guide_misses={plan.missed}"
        edit.payload["route_groups"] = groups
        index = assess(child, (*steps, edit), kind, parent)
        if kind == "route" and depth == 2:
            frontier.append((index, child, edit))

    for route in routes:
        trial(graph, uid, route.groups, (), "route", plan=route if routing != "exclusive" else None)
    # This control anchors every link on the smaller side and copies the rest.
    # Actual bubble launches may cover only a subset of that side.
    control = tuple((lid,) for lid in sorted(min(sides, key=len)))
    trial(graph, uid, control, (), "copy_control")
    if not frontier:
        return result

    degrees = end_degrees(graph)
    neighbours = sorted(n for side in sides for n in side.values())
    # Interleave the second ply so a wide first branch cannot consume the budget.
    def continuations(state, first):
        if state.cdbg.colors:
            for child, pair in split_merges(state, first, degrees, None):
                yield child, pair.payload["parts"][1], "join"
        for neighbour in neighbours:
            other = _arms(state, neighbour)
            if not other:
                continue
            if len(state.cdbg.unitigs) + min(map(len, other)) - 1 > max_instances:
                result.truncated = True
                continue
            for route in _routes(state, other, min(width, max_trials)):
                child, edit = split_instance(state, neighbour, [list(g) for g in route.groups])
                edit.payload["route_groups"] = route.groups
                yield child, edit, "neighbour"

    active = [(i, first, continuations(state, first)) for i, state, first in frontier]
    while active:
        again = []
        for index, first, stream in active:
            if len(result.trace) >= max_trials:
                result.truncated = True
                return result
            item = next(stream, None)
            if item is not None:
                child, edit, kind = item
                assess(child, (first, edit), kind, index)
                again.append((index, first, stream))
        active = again
    return result
