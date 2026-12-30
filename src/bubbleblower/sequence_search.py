"""Private multi-edit trajectories at a named junction, with root-relative gates."""

from __future__ import annotations

import math
import random
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import zip_longest

from bubbleblower.components import ComponentScores
from bubbleblower.continuity import unresolved_walks
from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import Edit, merge_adjacent, pop_branch, split_instance
from bubbleblower.graph import AssemblyGraph
from bubbleblower.junction import _arms
from bubbleblower.route_mcts import RouteTree
from bubbleblower.score import score_graph
from bubbleblower.search import _branch_coverage, _groups_for
from bubbleblower.structure import _edges, end_degrees, structural_veto, structure


def through_pairs(original, graph, focus, edits):
    """Trace original neighbours through split copies and ordered ++ joins."""
    paths = {u.unitig_id: (u.unitig_id,) for u in original.cdbg.unitigs}
    for edit in edits:
        removed = [paths.pop(x) for x in edit.source_ids]
        if edit.edit_type == "split":
            paths.update(dict.fromkeys(edit.target_ids, removed[0]))
        elif edit.edit_type == "merge":
            if not edit.reason.startswith("merge adjacent"):
                raise ValueError("only adjacent joins have ordered ancestry")
            paths[edit.target_ids[0]] = removed[0] + removed[1]
        elif edit.edit_type != "pop":
            raise ValueError("unknown trajectory edit")
    adjacent = defaultdict(set)
    for (a, i), (b, j), _ in _edges(graph):
        adjacent[a, i].add(paths[b][-j])
        adjacent[b, j].add(paths[a][-i])
    result = set()
    for uid, path in paths.items():
        for i, old in enumerate(path):
            if old != focus:
                continue
            left = {path[i-1]} if i else adjacent[uid, 0]
            right = {path[i+1]} if i+1 < len(path) else adjacent[uid, 1]
            result.update(frozenset((a, b)) for a in left for b in right)
    return result


@dataclass
class SequenceResult:
    graph: AssemblyGraph
    edits: tuple[Edit, ...] = ()
    trace: list[dict] = field(default_factory=list)
    selected: int | None = None
    attempts: int = 0
    invalid: list[str] = field(default_factory=list)
    simulations: int = 0


@dataclass
class _State:
    graph: AssemblyGraph
    active: set[str]
    edits: tuple = ()
    index: int | None = None
    rank: tuple = ()
    reward: float = 0.
    pending: list | None = None
    children: list = field(default_factory=list)
    visits: int = 0
    value: float = 0.
    done: bool = False


def _moves(state, support, width, max_extra, max_instances):
    g = state.graph
    active = state.active
    pops, splits, joins = [], [], []
    routed = set()
    degree = end_degrees(g)
    for uid in sorted(active, key=lambda x: (-degree[x, 0]-degree[x, 1], x)):
        sides = _arms(g, uid)
        if not sides or len(g.cdbg.unitigs) + min(map(len, sides)) - 1 > max_instances:
            continue
        flows = [{lid: g.node_coverage[v] for lid, v in side.items()} for side in sides]
        if not all(sum(x.values()) for x in flows):
            continue
        by_node = {v: lid for side in sides for lid, v in side.items()}
        guides = [tuple(by_node[v] for v in pair) for pair in support] if not state.edits else []
        plans = RouteTree(*flows, guides, max_extra=max_extra).beam(width)
        routed.add(uid)
        for plan in plans:
            groups, shared = plan.split_args()
            splits.append(("split", uid, groups, shared))
    for bubble in detect_bubbles(g):
        if not {bubble.source, bubble.sink} & active:
            continue
        index = min(range(len(bubble.branches)), key=lambda i: _branch_coverage(g, bubble, i))
        if _branch_coverage(g, bubble, index) > 0:
            pops.append(("pop", bubble, index))
        for end in ("source", "sink"):
            uid = getattr(bubble, end)
            if uid in active and uid not in routed:
                groups = _groups_for(bubble, end)
                if groups and len(g.cdbg.unitigs) + len(groups) - 1 <= max_instances:
                    splits.append(("split", uid, groups, None))
    for link in sorted(g.cdbg.links, key=lambda e: e.link_id):
        if (link.orientation in (None, "++") and link.overlap is not None
                and link.source != link.target and {link.source, link.target} & active
                and degree[link.source, 1] == degree[link.target, 0] == 1):
            joins.append(("merge", link.link_id))
    # Interleave action families so that no one family monopolises a short budget.
    return [m for row in zip_longest(splits, pops, joins) for m in row if m]


def _apply(g, move, allow_uncoloured):
    if move[0] == "pop":
        return pop_branch(g, *move[1:])
    if move[0] == "merge":
        return merge_adjacent(g, move[1], union_colours=True, allow_uncoloured=allow_uncoloured)
    _, uid, groups, shared = move
    return split_instance(g, uid, groups, share_to=shared)


def sequence_search(
    graph: AssemblyGraph, uid: str, *, policy="mcts", support=(), depth=4, width=4,
    budget=64, seed=42, max_instances=500, max_extra=2, min_gain=0.001,
    allow_uncoloured=False, monotone=False,
) -> SequenceResult:
    """Compare UCT and beam over the same legal edits. Support uses neighbour unitig IDs.

    Start at the focus, then allow its neighbours, descendants and the touched
    frontier. The attempt budget includes invalid proposals and rollout moves.
    An improving complete prefix can stop at any depth. Only endpoint checks
    compare against the original component and supplied graph.
    """
    if policy not in ("mcts", "beam"):
        raise ValueError("unknown policy")
    if any(type(n) is not int or n < 1 for n in (depth, width, budget, max_instances)):
        raise ValueError("budgets must be positive integers")
    if type(max_extra) is not int or max_extra < 0 or not math.isfinite(min_gain) or min_gain < 0:
        raise ValueError("invalid sharing or gain limit")
    graph.validate()
    if len(graph.cdbg.unitigs) > max_instances:
        raise ValueError("parent exceeds max_instances")
    if any(not math.isfinite(v) or v < 0 for cov in (graph.node_coverage, graph.link_coverage)
           for v in cov.values()):
        raise ValueError("coverage must be finite and nonnegative")
    graph.unitig(uid)
    guides = {frozenset(pair) for pair in support}
    if not _arms(graph, uid) or not guides <= through_pairs(graph, graph, uid, ()):
        raise ValueError("expected a two-sided junction and opposite neighbour pairs")
    root = _State(graph, {uid})
    result = SequenceResult(graph.copy())
    scope = ComponentScores(graph)
    base = score_graph(graph).total
    rng = random.Random(seed)
    best = None

    def prepare(node):
        if node.pending is None:
            node.pending = ([] if len(node.edits) >= depth else
                            _moves(node, guides, width, max_extra, max_instances))

    def expand(node, randomise=False):
        nonlocal best
        move = node.pending.pop(rng.randrange(len(node.pending)) if randomise else 0)
        result.attempts += 1
        try:
            g, edit = _apply(node.graph, move, allow_uncoloured)
        except ValueError as exc:
            result.invalid.append(f"{move[0]}: {exc}")
            return None
        edits = node.edits + (edit,)
        before, prior, after = scope.views(g, edits[0])
        local = score_graph(after).total - prior.total
        gain = score_graph(g).total - base if len(scope.members) != len(before.cdbg.unitigs) else local
        old, new = structure(before), structure(after)
        walks = unresolved_walks(before, old) - unresolved_walks(after, new)
        branches = old.branch_excess - new.branch_excess
        lost = len(guides - through_pairs(graph, g, uid, edits))
        veto = structural_veto(old, new, "split")
        if lost:
            veto = "missing_guide_crossing"
        elif not veto and walks < 0:
            veto = "more_unresolved_walks"
        elif not veto and min(local, gain) <= min_gain:
            veto = "score"
        previous = result.trace[node.index]["gain"] if node.index is not None else 0.
        delta = gain - previous
        if monotone and delta <= min_gain:
            veto = "non_improving_step"
        index = len(result.trace)
        result.trace.append(dict(parent=node.index, op=edit.edit_type, source=edit.source_ids,
                                 target=edit.target_ids, reason=edit.reason, gain=gain, delta=delta,
                                 local=local, walks=walks, branches=branches, lost=lost, veto=veto))
        rank = (walks, branches, local, gain, -len(edits))
        if not veto and (best is None or rank > best):
            best = rank
            result.graph, result.edits, result.selected = g, edits, index
        active = (node.active - set(edit.source_ids)) | set(edit.target_ids)
        touched = set(edit.source_ids)
        if move[0] == "pop":
            active.update((move[1].source, move[1].sink))
        for e in node.graph.cdbg.links:
            if e.source in touched and e.target not in touched:
                active.add(e.target)
            if e.target in touched and e.source not in touched:
                active.add(e.source)
        reward = (0.5 if not veto else 0.) + 0.45 * math.tanh(
            (2*walks + branches - 3*lost + math.tanh(min(local, gain))) / 5)
        child = _State(g, active, edits, index, (-lost, *rank), reward)
        child.done = len(edits) >= depth or (monotone and delta <= min_gain)
        node.children.append(child)
        return child

    if policy == "beam":
        frontier = [root]
        while frontier and result.attempts < budget:
            for node in frontier:
                prepare(node)
            while result.attempts < budget and any(n.pending for n in frontier):
                for node in frontier:
                    if node.pending and result.attempts < budget:
                        expand(node)
            pool = [c for n in frontier for c in n.children if not c.done]
            frontier = sorted(pool, key=lambda c: c.rank, reverse=True)[:width]
        return result

    while result.attempts < budget and not root.done:
        node = root
        path = [node]
        rollout = False
        while result.attempts < budget and not node.done:
            prepare(node)
            if node.pending:
                child = expand(node, rollout and rng.random() < 0.35)
                if child is None:
                    continue
                rollout = True
            else:
                live = [c for c in node.children if not c.done]
                if not live:
                    node.done = True
                    break
                child = max(live, key=lambda c: c.value / c.visits +
                            math.sqrt(2 * math.log(max(1, node.visits)) / c.visits))
            node = child
            path.append(node)
        result.simulations += 1
        # A rollout may stop at an earlier eligible prefix. Do not reward
        # a descendant for a better result that only its ancestor obtained.
        value = -math.inf
        for current in reversed(path):
            value = max(value, current.reward)
            current.visits += 1
            current.value += value
            if current.pending == [] and all(c.done for c in current.children):
                current.done = True
    return result
