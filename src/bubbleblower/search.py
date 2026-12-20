"""Search over bubble edits: greedy, beam, and a seeded Metropolis chain.

A candidate is accepted only when the global score rises by more than epsilon,
the instance count stays inside the hard limit, and runtime has not expired.
Classifier posteriors adjust pop candidates; they never edit the graph.
"""

from __future__ import annotations

import math
import random
import time
from collections.abc import Iterator
from dataclasses import dataclass, field, replace

from bubbleblower.classify import LaunchDecision, Posterior, choose_launch_action, classify_bubble
from bubbleblower.detect import Bubble, detect_bubbles
from bubbleblower.edits import Edit, merge_adjacent, merge_instances, pop_branch, split_instance
from bubbleblower.features import extract_features
from bubbleblower.graph import AssemblyGraph
from bubbleblower.score import Score, score_graph

# Soft weight: classifier informs the optimiser, it does not pop.
_POSTERIOR_WEIGHT = 6.0
_SPLIT_WEIGHT = 2.0


@dataclass
class SearchStep:
    """One accepted or rejected comparison."""

    iteration: int
    edit: Edit | None
    score_before: float
    score_after: float
    accepted: bool
    state_id: int = 0
    parent_state: int = 0


@dataclass
class SearchResult:
    """Best graph, history, and per-bubble posteriors."""

    graph: AssemblyGraph
    edits: list[Edit] = field(default_factory=list)
    steps: list[SearchStep] = field(default_factory=list)
    scores: list[Score] = field(default_factory=list)
    bubbles: list[Bubble] = field(default_factory=list)
    posteriors: list[Posterior] = field(default_factory=list)
    launch_decisions: list[LaunchDecision] = field(default_factory=list)


def _branch_coverage(graph: AssemblyGraph, bubble: Bubble, index: int) -> float:
    branch = bubble.branches[index]
    if branch.path:
        return sum(graph.node_coverage[unitig_id] for unitig_id in branch.path) / len(branch.path)
    return sum(graph.link_coverage[link_id] for link_id in branch.links) / len(branch.links)


def _candidate_pop(graph: AssemblyGraph, bubble: Bubble) -> tuple[AssemblyGraph, Edit] | None:
    if len(bubble.branches) < 2:
        return None
    coverages = [_branch_coverage(graph, bubble, index) for index in range(len(bubble.branches))]
    index = min(range(len(coverages)), key=lambda item: coverages[item])
    if coverages[index] <= 0:
        return None
    try:
        return pop_branch(graph, bubble, index)
    except ValueError:
        return None


def _groups_for(bubble: Bubble, end: str) -> list[list[str]] | None:
    groups: list[list[str]] = []
    for branch in bubble.branches:
        link_id = branch.links[0] if end == "source" else branch.links[-1]
        groups.append([link_id])
    if len(groups) < 2:
        return None
    return groups


def _split_colour_masks(graph: AssemblyGraph, bubble: Bubble, instance_id: str) -> list[set[int]] | None:
    """Derive per-branch binary colour masks for splitting ``instance_id`` when colours exist."""
    inst_colors = set(graph.unitig(instance_id).color_ids)
    if not inst_colors:
        return None
    masks: list[set[int]] = []
    for branch in bubble.branches:
        branch_colors: set[int] = set()
        for uid in branch.path:
            branch_colors.update(graph.unitig(uid).color_ids)
        for lid in branch.links:
            branch_colors.update(graph.link(lid).color_ids)
        kept = branch_colors & inst_colors
        if not kept:
            return None
        masks.append(kept)
    if all(mask == inst_colors for mask in masks):
        return None
    return masks


def propose_edits(
    graph: AssemblyGraph,
    bubble: Bubble,
    *,
    decision: LaunchDecision | None = None,
    max_instances: int | None = None,
    deadline: float | None = None,
    skip_pairs: set[tuple[str, ...]] | None = None,
) -> Iterator[tuple[AssemblyGraph, Edit]]:
    """Yield edits for ``bubble``, gated by ``decision`` when provided.

    - ``decision.action == "none"``: propose no edits.
    - ``decision.action == "merge"``: propose ``pop`` and colour-union merges.
    - ``decision.action == "split"``: propose only ``split`` (with branch colour masks).
    - ``decision is None``: propose ``pop``, ``split``, and colour-union merges.
    """
    if decision is not None and decision.action == "none":
        return
    if deadline is not None and time.monotonic() >= deadline:
        return
    if decision is None or decision.action == "merge":
        popped = _candidate_pop(graph, bubble)
        if popped is not None:
            yield popped
        yield from _candidate_colour_union_merges(
            graph,
            bubble,
            max_instances=max_instances,
            deadline=deadline,
            skip_pairs=skip_pairs,
        )
    if decision is None or decision.action == "split":
        for end in ("source", "sink"):
            if deadline is not None and time.monotonic() >= deadline:
                break
            groups = _groups_for(bubble, end)
            if groups is None:
                continue
            instance_id = bubble.source if end == "source" else bubble.sink
            masks = _split_colour_masks(graph, bubble, instance_id)
            try:
                edited, edit = split_instance(graph, instance_id, groups, colour_masks=masks)
            except ValueError:
                continue
            edit.bubble_id = bubble.bubble_id
            yield edited, edit


def _branch_overlaps(graph: AssemblyGraph, bubble: Bubble, branch_index: int) -> tuple[int | None, ...]:
    return tuple(graph.link(link_id).overlap for link_id in bubble.branches[branch_index].links)


def _oriented(sequence: str, strand: str) -> str:
    if strand == "+":
        return sequence
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _bubble_unitigs(bubble: Bubble) -> set[str]:
    ids = {bubble.source, bubble.sink}
    for branch in bubble.branches:
        ids.update(branch.path)
    return ids


def _candidate_colour_union_merges(
    graph: AssemblyGraph,
    bubble: Bubble,
    *,
    max_instances: int | None = None,
    deadline: float | None = None,
    skip_pairs: set[tuple[str, ...]] | None = None,
) -> Iterator[tuple[AssemblyGraph, Edit]]:
    """Yield adjacent colour-union merges and same-sequence bubble merges."""
    members = _bubble_unitigs(bubble)
    skipped = skip_pairs if skip_pairs is not None else set()
    for link in graph.cdbg.links:
        if (link.source, link.target) in skipped:
            continue
        if link.source not in members or link.target not in members:
            continue
        if link.overlap is None or link.orientation not in (None, "++"):
            continue
        if max_instances is not None and len(graph.cdbg.unitigs) - 1 > max_instances:
            break
        if deadline is not None and time.monotonic() >= deadline:
            break
        try:
            edited, edit = merge_adjacent(graph, link.link_id, union_colours=True)
        except ValueError:
            skipped.add((link.source, link.target))
            continue
        skipped.add((link.source, link.target))
        edit.bubble_id = bubble.bubble_id
        yield edited, edit
    branch_ids = []
    for branch_index, branch in enumerate(bubble.branches):
        if len(branch.path) != 1:
            continue
        strands = branch.strands or ("+",)
        branch_ids.append((branch_index, branch.path[0], strands[0]))
    for index, (left_branch, left_id, left_strand) in enumerate(branch_ids):
        for right_branch, right_id, right_strand in branch_ids[index + 1 :]:
            if left_branch == right_branch or left_strand != right_strand:
                continue
            if _oriented(graph.unitig(left_id).sequence, left_strand) != _oriented(
                graph.unitig(right_id).sequence, right_strand
            ):
                continue
            if _branch_overlaps(graph, bubble, left_branch) != _branch_overlaps(graph, bubble, right_branch):
                continue
            if max_instances is not None and len(graph.cdbg.unitigs) - 1 > max_instances:
                break
            if deadline is not None and time.monotonic() >= deadline:
                break
            try:
                edited, edit = merge_instances(graph, [left_id, right_id], left_id)
            except ValueError:
                continue
            edit.bubble_id = bubble.bubble_id
            yield edited, edit


def propose_adjacent_merges(
    graph: AssemblyGraph,
    *,
    max_instances: int | None = None,
    deadline: float | None = None,
    skip_pairs: set[tuple[str, ...]] | None = None,
) -> Iterator[tuple[AssemblyGraph, Edit]]:
    """Yield colour-union merges of adjacent unitigs, including graphs with no bubble."""
    if max_instances is not None and len(graph.cdbg.unitigs) - 1 > max_instances:
        return
    skipped = skip_pairs if skip_pairs is not None else set()
    for link in graph.cdbg.links:
        if deadline is not None and time.monotonic() >= deadline:
            break
        if (link.source, link.target) in skipped:
            continue
        if link.overlap is None or link.orientation not in (None, "++"):
            continue
        skipped.add((link.source, link.target))
        try:
            edited, edit = merge_adjacent(graph, link.link_id, union_colours=True)
        except ValueError:
            continue
        yield edited, edit


def _free_merges_allowed(decisions: dict) -> bool:
    """Adjacent merges outside a bubble stay off when any bubble says split or none."""
    return all(decision.action == "merge" for decision in decisions.values())


def _adjacent_merge_key(edit: Edit) -> tuple[str, ...] | None:
    """Return the merged unitig pair when ``edit`` is an adjacent merge."""
    if edit.edit_type == "merge" and edit.reason.startswith("merge adjacent"):
        return tuple(edit.source_ids)
    return None


def _pop_adjust(edit: Edit, posterior: Posterior | None) -> float:
    if edit.edit_type != "pop" or posterior is None:
        return 0.0
    return _POSTERIOR_WEIGHT * (posterior.p_error - posterior.p_strain)


def _edit_adjust(edit: Edit, posterior: Posterior | None, decision: LaunchDecision | None = None) -> float:
    """Combine posterior pop adjustment with launch-criterion guidance for merge/split/none."""
    adjust = _pop_adjust(edit, posterior)
    if decision is None:
        return adjust
    if edit.edit_type == "split":
        if decision.action == "split":
            adjust += _SPLIT_WEIGHT * decision.posterior.p_strain
        elif decision.action == "merge":
            adjust -= 1.0 * decision.posterior.p_error
    return adjust


BubbleKey = tuple[str, str, str, str]


def _bubble_key(bubble: Bubble) -> BubbleKey:
    return (bubble.source, bubble.source_strand, bubble.sink, bubble.sink_strand)


def _classify_map(graph: AssemblyGraph, bubbles: list[Bubble], mode: str) -> dict[BubbleKey, Posterior]:
    return {
        _bubble_key(bubble): classify_bubble(extract_features(graph, bubble), mode=mode)
        for bubble in bubbles
    }


def _launch_map(
    graph: AssemblyGraph,
    bubbles: list[Bubble],
    posteriors: dict[BubbleKey, Posterior],
    mode: str,
) -> dict[BubbleKey, LaunchDecision]:
    return {
        _bubble_key(bubble): choose_launch_action(
            extract_features(graph, bubble),
            mode=mode,
            posterior=posteriors.get(_bubble_key(bubble)),
        )
        for bubble in bubbles
    }


def _stamp_parents(bubbles: list[Bubble], parent_id: str | None) -> list[Bubble]:
    if not parent_id:
        return bubbles
    stamped = []
    for bubble in bubbles:
        stamped.append(replace(bubble, parent_bubble_id=parent_id))
    return stamped


def _deadline(max_runtime_s: float | None, started: float) -> bool:
    if max_runtime_s is None:
        return False
    return time.monotonic() - started >= max_runtime_s


def _cached_proposals(cache: dict, state: AssemblyGraph):
    """Return cached proposals only when they belong to this live graph object."""
    hit = cache.get(id(state))
    if hit is not None and hit[0] is state:
        return hit
    return None


def greedy_search(
    graph: AssemblyGraph,
    *,
    max_iterations: int = 20,
    min_score_gain: float = 1e-3,
    max_instances: int = 500,
    patience: int = 1,
    mode: str = "coverage",
    max_runtime_s: float | None = 90.0,
    frames: list[AssemblyGraph] | None = None,
) -> SearchResult:
    """Accept the single best improving edit at each iteration.

    When ``frames`` is given, it receives a copy of the graph before the
    search and a copy after every accepted edit.
    """
    started = time.monotonic()
    current = graph.copy()
    result = SearchResult(graph=current)
    result.scores.append(score_graph(current))
    if frames is not None:
        frames.append(current.copy())
    stalled = 0
    state_id = 0
    expanded_current: AssemblyGraph | None = None
    for iteration in range(max_iterations):
        if _deadline(max_runtime_s, started):
            break
        if expanded_current is current:
            stalled += 1
            base = result.scores[-1]
            result.steps.append(
                SearchStep(iteration, None, base.total, base.total, False, state_id, state_id)
            )
            if stalled >= patience:
                break
            continue
        bubbles = detect_bubbles(current)
        posteriors = _classify_map(current, bubbles, mode)
        decisions = _launch_map(current, bubbles, posteriors, mode)
        if iteration == 0:
            result.bubbles = bubbles
            result.posteriors = [posteriors[_bubble_key(bubble)] for bubble in bubbles]
            result.launch_decisions = [decisions[_bubble_key(bubble)] for bubble in bubbles]
        base = result.scores[-1]
        best_graph: AssemblyGraph | None = None
        best_edit: Edit | None = None
        best_score: Score | None = None
        best_delta = min_score_gain
        scored_any = False
        seen_adjacent: set[tuple[str, ...]] = set()
        complete = True
        for bubble in bubbles:
            if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                complete = False
                break
            key = _bubble_key(bubble)
            posterior = posteriors.get(key)
            decision = decisions.get(key)
            for candidate, edit in propose_edits(
                current,
                bubble,
                decision=decision,
                max_instances=max_instances,
                deadline=None if max_runtime_s is None else started + max_runtime_s,
                skip_pairs=seen_adjacent,
            ):
                adjacent_key = _adjacent_merge_key(edit)
                if adjacent_key is not None:
                    seen_adjacent.add(adjacent_key)
                scored_any = True
                if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                    complete = False
                    break
                if len(candidate.cdbg.unitigs) > max_instances:
                    continue
                scored = score_graph(candidate)
                if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                    complete = False
                    break
                raw = scored.total - base.total
                if raw <= min_score_gain:
                    continue
                delta = raw + _edit_adjust(edit, posterior, decision)
                if delta > best_delta:
                    best_delta = delta
                    best_graph = candidate
                    best_edit = edit
                    best_score = scored
            if not complete:
                break
        if not scored_any and not _free_merges_allowed(decisions):
            break
        if complete and _free_merges_allowed(decisions) and (
            max_runtime_s is None or time.monotonic() < started + max_runtime_s
        ):
            for candidate, edit in propose_adjacent_merges(
                current,
                max_instances=max_instances,
                deadline=None if max_runtime_s is None else started + max_runtime_s,
                skip_pairs=seen_adjacent,
            ):
                if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                    complete = False
                    break
                if len(candidate.cdbg.unitigs) > max_instances:
                    continue
                scored = score_graph(candidate)
                if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                    complete = False
                    break
                raw = scored.total - base.total
                if raw <= min_score_gain:
                    continue
                delta = raw + _edit_adjust(edit, None, None)
                if delta > best_delta:
                    best_delta = delta
                    best_graph = candidate
                    best_edit = edit
                    best_score = scored
        if complete:
            expanded_current = current
        if best_graph is None and not scored_any and not _free_merges_allowed(decisions):
            break
        parent = state_id
        if best_graph is None or best_score is None:
            stalled += 1
            result.steps.append(
                SearchStep(iteration, None, base.total, base.total, False, state_id, parent)
            )
            if stalled >= patience:
                break
            continue
        stalled = 0
        state_id += 1
        result.steps.append(
            SearchStep(iteration, best_edit, base.total, best_score.total, True, state_id, parent)
        )
        if best_edit is not None:
            result.edits.append(best_edit)
            result.bubbles = _stamp_parents(detect_bubbles(best_graph), best_edit.bubble_id)
        result.scores.append(best_score)
        current = best_graph
        result.graph = current
        expanded_current = None
        if frames is not None:
            frames.append(current.copy())
    return result


def beam_search(
    graph: AssemblyGraph,
    *,
    beam_width: int = 4,
    max_iterations: int = 8,
    min_score_gain: float = 1e-3,
    max_instances: int = 500,
    mode: str = "coverage",
    max_runtime_s: float | None = 90.0,
) -> SearchResult:
    """Keep the top ``beam_width`` graphs at each iteration."""
    if beam_width < 1:
        raise ValueError("beam_width must be >= 1")
    started = time.monotonic()
    start = graph.copy()
    start_score = score_graph(start)
    next_state = 1
    proposal_cache: dict[int, tuple[AssemblyGraph, list, list]] = {}
    beam: list[tuple[int, int, AssemblyGraph, list[Edit], list[Score]]] = [
        (0, 0, start, [], [start_score])
    ]
    result = SearchResult(graph=start, scores=[start_score])
    bubbles = detect_bubbles(start)
    start_posteriors = _classify_map(start, bubbles, mode)
    result.bubbles = bubbles
    result.posteriors = list(start_posteriors.values())
    result.launch_decisions = list(_launch_map(start, bubbles, start_posteriors, mode).values())
    for iteration in range(max_iterations):
        if _deadline(max_runtime_s, started):
            break
        pool: list[tuple[float, int, int, AssemblyGraph, list[Edit], list[Score], Edit | None]] = []
        beam_graphs = {id(item[2]) for item in beam}
        for state_id, parent_id, state, edits, scores in beam:
            base = scores[-1]
            pool.append((base.total, state_id, parent_id, state, edits, scores, None))
            state_bubbles = detect_bubbles(state)
            posteriors = _classify_map(state, state_bubbles, mode)
            decisions = _launch_map(state, state_bubbles, posteriors, mode)
            seen_adjacent: set[tuple[str, ...]] = set()
            cached = _cached_proposals(proposal_cache, state)
            kept_children: list = [] if cached is None else cached[1]
            if cached is None:
                for bubble in state_bubbles:
                    key = _bubble_key(bubble)
                    posterior = posteriors.get(key)
                    decision = decisions.get(key)
                    for candidate, edit in propose_edits(
                        state,
                        bubble,
                        decision=decision,
                        max_instances=max_instances,
                        deadline=None if max_runtime_s is None else started + max_runtime_s,
                        skip_pairs=seen_adjacent,
                    ):
                        adjacent_key = _adjacent_merge_key(edit)
                        if adjacent_key is not None:
                            seen_adjacent.add(adjacent_key)
                        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                            break
                        if len(candidate.cdbg.unitigs) > max_instances:
                            continue
                        scored = score_graph(candidate)
                        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                            break
                        raw = scored.total - base.total
                        if raw <= min_score_gain:
                            continue
                        adjust = _edit_adjust(edit, posterior, decision)
                        child = next_state
                        next_state += 1
                        row = (
                            scored.total + adjust, child, state_id, candidate, [*edits, edit], [*scores, scored], edit
                        )
                        pool.append(row)
                        kept_children.append(row)
                if _free_merges_allowed(decisions):
                    for candidate, edit in propose_adjacent_merges(
                        state,
                        max_instances=max_instances,
                        deadline=None if max_runtime_s is None else started + max_runtime_s,
                        skip_pairs=seen_adjacent,
                    ):
                        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                            break
                        if len(candidate.cdbg.unitigs) > max_instances:
                            continue
                        scored = score_graph(candidate)
                        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                            break
                        raw = scored.total - base.total
                        if raw <= min_score_gain:
                            continue
                        adjust = _edit_adjust(edit, None, None)
                        child = next_state
                        next_state += 1
                        row = (
                            scored.total + adjust, child, state_id, candidate, [*edits, edit], [*scores, scored], edit
                        )
                        pool.append(row)
                        kept_children.append(row)
                proposal_cache[id(state)] = (state, kept_children, [])
            else:
                if max_runtime_s is None or time.monotonic() < started + max_runtime_s:
                    present = {id(item[3]) for item in pool}
                    for row in kept_children:
                        child_id = id(row[3])
                        if child_id not in present and child_id not in beam_graphs:
                            pool.append(row)
                            present.add(child_id)
        pool.sort(key=lambda item: item[0], reverse=True)
        chosen = pool[:beam_width]
        best_adj, best_id, best_parent, best_graph, best_edits, best_scores, _edit = chosen[0]
        improved = best_scores[-1].total > result.scores[-1].total + min_score_gain
        result.graph = best_graph
        result.edits = best_edits
        result.scores = best_scores
        result.steps.append(
            SearchStep(
                iteration,
                best_edits[-1] if best_edits else None,
                result.scores[0].total,
                best_scores[-1].total,
                improved,
                best_id,
                best_parent,
            )
        )
        if best_edits:
            result.bubbles = _stamp_parents(detect_bubbles(best_graph), best_edits[-1].bubble_id)
        beam = [(item[1], item[2], item[3], item[4], item[5]) for item in chosen]
        live = {id(item[2]): item[2] for item in beam}
        proposal_cache = {
            key: value
            for key, value in proposal_cache.items()
            if key in live and value[0] is live[key]
        }
        if not improved:
            break
    return result


def mcmc_search(
    graph: AssemblyGraph,
    *,
    n_steps: int = 20,
    seed: int = 1,
    max_instances: int = 500,
    mode: str = "coverage",
    max_runtime_s: float | None = 90.0,
) -> SearchResult:
    """Metropolis chain. The returned graph is the best scoring state seen."""
    started = time.monotonic()
    rng = random.Random(seed)
    current = graph.copy()
    current_score = score_graph(current)
    result = SearchResult(graph=current.copy(), scores=[current_score])
    result.bubbles = detect_bubbles(current)
    start_posteriors = _classify_map(current, result.bubbles, mode)
    result.posteriors = list(start_posteriors.values())
    result.launch_decisions = list(_launch_map(current, result.bubbles, start_posteriors, mode).values())
    best = current.copy()
    best_score = current_score.total
    best_edits: list[Edit] = []
    accepted_edits: list[Edit] = []
    state_id = 0
    proposal_cache: dict[int, tuple[AssemblyGraph, list]] = {}
    for iteration in range(n_steps):
        if _deadline(max_runtime_s, started):
            break
        bubbles = detect_bubbles(current)
        posteriors = _classify_map(current, bubbles, mode)
        decisions = _launch_map(current, bubbles, posteriors, mode)
        cached = _cached_proposals(proposal_cache, current)
        if cached is not None:
            proposals = cached[1]
        else:
            proposals = []
            complete = True
            seen_adjacent: set[tuple[str, ...]] = set()
            for bubble in bubbles:
                if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                    complete = False
                    break
                key = _bubble_key(bubble)
                for item in propose_edits(
                    current,
                    bubble,
                    decision=decisions.get(key),
                    max_instances=max_instances,
                    deadline=None if max_runtime_s is None else started + max_runtime_s,
                    skip_pairs=seen_adjacent,
                ):
                    adjacent_key = _adjacent_merge_key(item[1])
                    if adjacent_key is not None:
                        seen_adjacent.add(adjacent_key)
                    if len(item[0].cdbg.unitigs) <= max_instances:
                        proposals.append((item[0], item[1], posteriors.get(key), decisions.get(key)))
            if complete and _free_merges_allowed(decisions):
                for candidate, edit in propose_adjacent_merges(
                    current,
                    max_instances=max_instances,
                    deadline=None if max_runtime_s is None else started + max_runtime_s,
                    skip_pairs=seen_adjacent,
                ):
                    if len(candidate.cdbg.unitigs) <= max_instances:
                        proposals.append((candidate, edit, None, None))
            if complete and (max_runtime_s is None or time.monotonic() < started + max_runtime_s):
                proposal_cache[id(current)] = (current, proposals)
        if not proposals:
            result.steps.append(
                SearchStep(iteration, None, current_score.total, current_score.total, False, state_id, state_id)
            )
            break
        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
            break
        candidate, edit, posterior, decision = proposals[rng.randrange(len(proposals))]
        proposed = score_graph(candidate)
        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
            break
        raw = proposed.total - current_score.total
        delta = raw + _edit_adjust(edit, posterior, decision)
        accept = raw >= 0 or rng.random() < math.exp(max(delta, -700.0))
        parent = state_id
        if accept:
            state_id += 1
        result.steps.append(
            SearchStep(iteration, edit, current_score.total, proposed.total, accept, state_id, parent)
        )
        if not accept:
            continue
        current = candidate
        current_score = proposed
        proposal_cache = {
            key: value for key, value in proposal_cache.items() if value[0] is current
        }
        accepted_edits.append(edit)
        result.scores.append(proposed)
        if proposed.total > best_score:
            best = current.copy()
            best_score = proposed.total
            best_edits = list(accepted_edits)
    result.graph = best
    result.edits = best_edits
    if best_edits:
        result.bubbles = _stamp_parents(detect_bubbles(best), best_edits[-1].bubble_id)
    return result
