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
from bubbleblower.ml_launch import classify_bubbles_gcn
from bubbleblower.route_mcts import RouteTree
from bubbleblower.repeat_routes import RepeatDecision, repeat_plans
from bubbleblower.score import score_graph
from bubbleblower.search import _branch_coverage, _groups_for
from bubbleblower.structure import _edges, end_degrees, structural_veto, structure
from bubbleblower.trajectory_reward import lengths, origin_paths, safe_completion, utility


def through_pairs(original, graph, focus, edits):
    """Trace original neighbours through split copies and ordered ++ joins."""
    paths = origin_paths(original, edits)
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
    inference_states: int = 0
    reordered_states: int = 0
    repeat: RepeatDecision | None = None
    abstention: str | None = None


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


def _moves(state, support, width, max_extra, max_instances, model=None, result=None):
    g = state.graph
    active = state.active
    repeat = result.repeat if result is not None else None
    if repeat is not None and not state.edits:
        uid, = active
        return [("split", uid, [list(g) for g in p.groups], dict(p.shared))
                for p in repeat.plans]
    pops, splits, joins = [], [], []
    routed = set()
    degree = end_degrees(g)
    for uid in sorted(active, key=lambda x: (-degree[x, 0]-degree[x, 1], x)):
        sides = _arms(g, uid)
        if repeat is not None and sides:
            # A second repeat needs its own evidence in the new coordinates.
            routed.add(uid)
            continue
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
    bubbles = detect_bubbles(g)
    for bubble in bubbles:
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
    moves = [m for row in zip_longest(splits, pops, joins) for m in row if m]
    if model is None or len(moves) < 2 or not (pops or any(
            {b.source, b.sink} & active for b in bubbles)):
        return moves
    scores, _ = classify_bubbles_gcn(g, bubbles, backend=model.backend, model=model)
    result.inference_states += 1
    # The launch model predicts branch collapse, not adjacent compaction.
    # Use its merge probability for pop, as in the main proposal generator.
    margin = defaultdict(list)
    for b in bubbles:
        p = scores[b.bubble_id]
        for end in (b.source, b.sink):
            margin[end].append(p.p_strain - p.p_error)

    def priority(move):
        if move[0] == "pop":
            p = scores[move[1].bubble_id]
            return p.p_error - p.p_strain
        if move[0] == "split" and move[1] in margin:
            values = margin[move[1]]
            return sum(values) / len(values)
        return 0.

    ordered = sorted(moves, key=priority, reverse=True)
    result.reordered_states += int(any(a is not b for a, b in zip(moves, ordered)))
    return ordered


def _apply(g, move, allow_uncoloured):
    if move[0] == "pop":
        return pop_branch(g, *move[1:])
    if move[0] == "merge":
        return merge_adjacent(g, move[1], union_colours=True, allow_uncoloured=allow_uncoloured)
    _, uid, groups, shared = move
    return split_instance(g, uid, groups, share_to=shared)


def repeat_split(graph: AssemblyGraph, uid: str, spanning, *, support=(), min_depth=3,
                 width=4, max_instances=500, max_extra=2) -> SequenceResult:
    """Apply one read-based split without the trajectory score or branch veto.

    This experimental control selects the most selective feasible plan,
    breaking ties by fewer copies and then fewer groups. It may add branches.
    For structural and score checks use sequence_search with spanning instead.
    """
    graph.validate()
    if type(max_instances) is not int or len(graph.cdbg.unitigs) > max_instances:
        raise ValueError("invalid instance limit")
    sides = _arms(graph, uid)
    if not sides:
        raise ValueError("expected a two-sided junction")
    decision = repeat_plans(sides, spanning, required=support, min_depth=min_depth,
                            width=width, max_extra=max_extra,
                            max_groups=max_instances - len(graph.cdbg.unitigs) + 1)
    for plan in decision.plans:
        child, edit = split_instance(graph, uid, [list(g) for g in plan.groups],
                                     share_to=dict(plan.shared))
        actual = through_pairs(graph, child, uid, (edit,))
        if actual != plan.kept or not decision.protected <= actual:
            raise RuntimeError("repeat routing did not preserve the requested crossings")
        return SequenceResult(child, (edit,), trace=[dict(parent=None, op="split", copies=plan.copies)],
                              selected=0, attempts=1, repeat=decision)
    return SequenceResult(graph.copy(), repeat=decision, abstention=decision.reason)


def sequence_search(
    graph: AssemblyGraph, uid: str, *, policy="mcts", support=(), depth=4, width=4,
    budget=64, seed=42, max_instances=500, max_extra=2, min_gain=0.001,
    allow_uncoloured=False, monotone=False, objective="legacy", hints=(),
    audit_lengths=False, allow_completed_components=False, ml_model=None,
    spanning=None, min_depth=3,
) -> SequenceResult:
    """Compare UCT and beam over the same legal edits. Support uses neighbour unitig IDs.

    Start at the focus, then allow its neighbours, descendants and the touched
    frontier. The attempt budget includes invalid proposals and rollout moves.
    An improving complete prefix can stop at any depth. Only endpoint checks
    compare against the original component and supplied graph.

    The length objective uses original unitig lengths. Required support
    remains a hard gate, while optional hints only affect the utility.
    Both use original opposite neighbour IDs. audit_lengths records the
    same diagnostics on the legacy search without affecting its choices.
    allow_completed_components permits a new complete line or circle
    alongside residual branching under the length objective's checks.
    An optional frozen launch GCN orders moves by the split versus collapse
    probability margin. Adjacent joins are neutral. It cannot change the
    legal move set, objective or endpoint checks.

    Supplying spanning read counts keyed by frozensets of opposite original
    neighbours enables repeat-aware first splits. Empty counts abstain.
    Preserve observed pairs and all pairs incident to arms below min_depth.
    Every accepted endpoint must remove at least one unprotected crossing.
    Passing None keeps the original routing and acceptance rules.
    """
    if ml_model is not None and ml_model.backend not in ("numpy", "pyg"):
        raise ValueError("unknown launch model backend")
    if objective not in ("legacy", "length"):
        raise ValueError("unknown objective")
    if allow_completed_components and objective != "length":
        raise ValueError("completed component exception requires the length objective")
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
    optional = {frozenset(pair) for pair in hints}
    if optional and objective != "length":
        raise ValueError("soft hints require the length objective")
    observed = guides | optional
    if not _arms(graph, uid) or not observed <= through_pairs(graph, graph, uid, ()):
        raise ValueError("expected a two-sided junction and opposite neighbour pairs")
    root = _State(graph, {uid})
    result = SequenceResult(graph.copy())
    if spanning is not None:
        initial_pairs = through_pairs(graph, graph, uid, ())
        result.repeat = repeat_plans(_arms(graph, uid), spanning, required=guides,
                                     width=width, max_extra=max_extra, min_depth=min_depth,
                                     max_groups=max_instances - len(graph.cdbg.unitigs) + 1)
        if not result.repeat.plans:
            result.abstention = result.repeat.reason
            return result
        result.abstention = "no_eligible_endpoint"
    scope = ComponentScores(graph)
    base = score_graph(graph).total
    initial_lengths = None
    rng = random.Random(seed)
    best = None

    def prepare(node):
        if node.pending is None:
            node.pending = ([] if len(node.edits) >= depth else
                            _moves(node, guides, width, max_extra, max_instances, ml_model, result))

    def expand(node, randomise=False):
        nonlocal best, initial_lengths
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
        initial_walks = unresolved_walks(before, old)
        walks = initial_walks - unresolved_walks(after, new)
        branches = old.branch_excess - new.branch_excess
        kept = through_pairs(graph, g, uid, edits)
        lost = len(guides - kept)
        details = {}
        if objective == "length" or audit_lengths:
            if initial_lengths is None:
                initial_lengths = lengths(before, before)
            endpoint = lengths(before, after, edits)
            missing = len(observed - kept)
            value = utility(initial_lengths, endpoint, walks=walks, branches=branches,
                            initial_walks=initial_walks, initial_branches=old.branch_excess,
                            lost=missing, observed=len(observed))
            details.update(resolved=endpoint.resolved, deleted=endpoint.deleted,
                           extra=endpoint.extra, missing=missing, utility=value)
        veto = structural_veto(old, new, "split")
        if (allow_completed_components and veto == "unresolved_fragmentation"
                and safe_completion(old, new, initial_lengths, endpoint)):
            details["completion_exception"] = True
            veto = None
        if lost:
            veto = "missing_guide_crossing"
        elif result.repeat and not result.repeat.protected <= kept:
            veto = "missing_repeat_crossing"
        elif result.repeat and not kept < initial_pairs:
            veto = "no_repeat_resolution"
        elif not veto and walks < 0:
            veto = "more_unresolved_walks"
        elif not veto and min(local, gain) <= min_gain:
            veto = "score"
        elif not veto and objective == "length" and details["utility"] <= 0:
            veto = "utility"
        previous = result.trace[node.index]["gain"] if node.index is not None else 0.
        delta = gain - previous
        if monotone and delta <= min_gain:
            veto = "non_improving_step"
        index = len(result.trace)
        result.trace.append(dict(parent=node.index, op=edit.edit_type, source=edit.source_ids,
                                 target=edit.target_ids, reason=edit.reason, gain=gain, delta=delta,
                                 local=local, walks=walks, branches=branches, lost=lost, veto=veto,
                                 **details))
        rank = (walks, branches, local, gain, -len(edits))
        if objective == "length":
            rank = (details["utility"], *rank)
        if not veto and (best is None or rank > best):
            best = rank
            result.abstention = None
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
        signal = (2*walks + branches - 3*lost + math.tanh(min(local, gain))) / 5
        if objective == "length":
            signal = details["utility"]
        reward = (0.5 if not veto else 0.) + 0.45 * math.tanh(signal)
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
