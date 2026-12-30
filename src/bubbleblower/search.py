"""Search over bubble edits: greedy, beam, and a seeded Metropolis chain.

A candidate is accepted only when the global score rises by more than epsilon,
the instance count stays inside the hard limit, and runtime has not expired.
Classifier posteriors adjust pop candidates; they never edit the graph.
"""

from __future__ import annotations

import math
import random
import time
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field, replace

from bubbleblower.classify import LaunchDecision, Posterior, choose_launch_action, classify_bubble
from bubbleblower.components import ComponentScores
from bubbleblower.continuity import split_merges, unresolved_walks
from bubbleblower.detect import Bubble, detect_bubbles
from bubbleblower.edits import (
    Edit, cut_link, merge_adjacent, merge_instances, paired_split_groups, pop_branch, split_groups_with_twins, split_instance,
)
from bubbleblower.features import extract_features
from bubbleblower.graph import AssemblyGraph, normalize_orientation
from bubbleblower.ml_launch import FORBIDDEN_COLOUR_NAMESPACES, GCN_MODES, LaunchGcnModel, classify_bubbles_gcn
from bubbleblower.score import Score, score_graph
from bubbleblower.structure import end_degrees, structural_veto, structure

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
    debranch: dict = field(default_factory=dict)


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


def split_priority(graph: AssemblyGraph, bubble: Bubble, end: str) -> tuple[int, int, int, float]:
    """Prefer fewer replicated links, fewer copies, clear labels and balanced flow."""
    if end not in {"source", "sink"}:
        raise ValueError(f"unknown split end {end!r}")
    uid = bubble.source if end == "source" else bubble.sink
    links = [graph.link(branch.links[0 if end == "source" else -1]) for branch in bubble.branches]
    groups = split_groups_with_twins(graph, [[link.link_id] for link in links])
    named = {lid for group in groups for lid in group}
    extra = sum(
        1 for link in graph.cdbg.links
        if uid in (link.source, link.target) and link.link_id not in named
    )
    parent = set(graph.unitig(uid).color_ids)
    labels = [parent.intersection(link.color_ids) for link in links]
    counts = Counter(cid for group in labels for cid in group)
    ambiguous = sum(not any(counts[cid] == 1 for cid in group) for group in labels)
    flow = sum(graph.link_coverage[link.link_id] for link in links)
    coverage = graph.node_coverage[uid]
    residual = abs(flow - coverage) / (max(flow, coverage) or 1.0)
    return extra * (len(links) - 1), len(links), ambiguous, residual


def _prefer_split(candidate: Edit, previous: Edit | None) -> bool:
    return (
        previous is not None
        and previous.edit_type == candidate.edit_type == "split"
        and candidate.payload["split_priority"] < previous.payload["split_priority"]
    )


def _routing_palette(graph: AssemblyGraph, namespace: str) -> set[int]:
    if namespace.strip().lower() in FORBIDDEN_COLOUR_NAMESPACES:
        raise ValueError(f"reference namespace cannot guide splits: {namespace}")
    ids = {int(r["color_id"]) for r in graph.cdbg.colors or [] if r["namespace"] == namespace}
    if not ids:
        raise ValueError(f"missing routing namespace: {namespace}")
    return ids


def propose_edits(
    graph: AssemblyGraph,
    bubble: Bubble,
    *,
    decision: LaunchDecision | None = None,
    max_instances: int | None = None,
    deadline: float | None = None,
    skip_pairs: set[tuple[str, ...]] | None = None,
    route_by: str | None = None,
) -> Iterator[tuple[AssemblyGraph, Edit]]:
    """Yield edits for ``bubble``, gated by ``decision`` when provided.

    - ``decision.action == "none"``: propose no edits.
    - ``decision.action == "merge"``: propose ``pop`` and colour-union merges.
    - ``decision.action == "split"``: propose only ``split`` (with namespace policies).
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
        ends = []
        palette = _routing_palette(graph, route_by) if route_by is not None else set()
        for end in ("source", "sink"):
            groups = _groups_for(bubble, end)
            if groups is None:
                continue
            uid = bubble.source if end == "source" else bubble.sink
            try:
                priority = split_priority(graph, bubble, end)
                paired = paired_split_groups(graph, uid, groups, palette) if palette else None
                if paired:
                    priority = (0, *priority[1:])
                ends.append((priority, end, uid, paired or groups, bool(paired)))
            except ValueError:
                continue
        for priority, end, instance_id, groups, paired in sorted(ends, key=lambda pair: pair[0]):
            if deadline is not None and time.monotonic() >= deadline:
                break
            try:
                edited, edit = split_instance(graph, instance_id, groups)
            except ValueError:
                continue
            edit.bubble_id = bubble.bubble_id
            edit.payload["split_priority"] = priority
            edit.reason += f" end={end} split_priority={priority}"
            if paired:
                edit.payload["route_by"] = route_by
                edit.reason += f" paired_by={route_by}"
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


def _classify_map(
    graph: AssemblyGraph,
    bubbles: list[Bubble],
    mode: str,
    ml_model: LaunchGcnModel | None = None,
) -> dict[BubbleKey, Posterior]:
    if mode in GCN_MODES:
        posteriors_by_id, _ = classify_bubbles_gcn(
            graph, bubbles, backend=GCN_MODES[mode], model=ml_model
        )
        return {_bubble_key(bubble): posteriors_by_id[bubble.bubble_id] for bubble in bubbles}
    return {
        _bubble_key(bubble): classify_bubble(extract_features(graph, bubble), mode=mode)
        for bubble in bubbles
    }


def _launch_map(
    graph: AssemblyGraph,
    bubbles: list[Bubble],
    posteriors: dict[BubbleKey, Posterior],
    mode: str,
    ml_model: LaunchGcnModel | None = None,
) -> dict[BubbleKey, LaunchDecision]:
    if mode in GCN_MODES:
        _, decisions_by_id = classify_bubbles_gcn(
            graph, bubbles, backend=GCN_MODES[mode], model=ml_model
        )
        return {_bubble_key(bubble): decisions_by_id[bubble.bubble_id] for bubble in bubbles}
    return {
        _bubble_key(bubble): choose_launch_action(
            extract_features(graph, bubble),
            mode=mode,
            posterior=posteriors.get(_bubble_key(bubble)),
        )
        for bubble in bubbles
    }


def _classify_and_launch(
    graph: AssemblyGraph,
    bubbles: list[Bubble],
    mode: str,
    ml_model: LaunchGcnModel | None = None,
) -> tuple[dict[BubbleKey, Posterior], dict[BubbleKey, LaunchDecision]]:
    if mode in GCN_MODES:
        posteriors_by_id, decisions_by_id = classify_bubbles_gcn(
            graph, bubbles, backend=GCN_MODES[mode], model=ml_model
        )
        return (
            {_bubble_key(bubble): posteriors_by_id[bubble.bubble_id] for bubble in bubbles},
            {_bubble_key(bubble): decisions_by_id[bubble.bubble_id] for bubble in bubbles},
        )
    posteriors = _classify_map(graph, bubbles, mode, ml_model)
    return posteriors, _launch_map(graph, bubbles, posteriors, mode, ml_model)


def _stamp_parents(bubbles: list[Bubble], parent_id: str | None) -> list[Bubble]:
    if not parent_id:
        return bubbles
    stamped = []
    for bubble in bubbles:
        stamped.append(replace(bubble, parent_bubble_id=parent_id))
    return stamped


_DEBRANCH_FRACTION = 0.05
_DEBRANCH_PENALTY = 0.25
_DEBRANCH_NAMESPACES = ("sample", "accession")


def debranch_reason(
    graph: AssemblyGraph,
    link_id: str,
    *,
    coverage_fraction: float = _DEBRANCH_FRACTION,
    links: dict | None = None,
    unitigs: dict | None = None,
    incident: dict | None = None,
    twins: dict | None = None,
    ambiguous: set[str] | None = None,
    sample_ids: set[int] | None = None,
) -> str | None:
    """Return the cut reason when ``link_id`` is a debranch candidate.

    The colour check runs only for the ``sample`` namespace. A candidate also
    needs link coverage below ``coverage_fraction`` of the lower endpoint
    coverage. A cut that would leave a covered unitig with no links is refused.
    Categorical colours on both unitigs stay unchanged. Proportional namespaces
    are not defined yet (CAM1-110); the default is to leave endpoint values alone.
    """
    link_map = links if links is not None else {item.link_id: item for item in graph.cdbg.links}
    unitig_map = unitigs if unitigs is not None else {item.unitig_id: item for item in graph.cdbg.unitigs}
    link = link_map[link_id]
    if sample_ids is None:
        sample_ids = {
            int(row["color_id"])
            for row in (graph.cdbg.colors or [])
            if row.get("namespace") in _DEBRANCH_NAMESPACES
        }
    if not sample_ids:
        return None
    link_colours = {int(color) for color in link.color_ids if int(color) in sample_ids}
    source_colours = {int(color) for color in unitig_map[link.source].color_ids if int(color) in sample_ids}
    target_colours = {int(color) for color in unitig_map[link.target].color_ids if int(color) in sample_ids}
    unsupported = not link_colours or (
        link_colours.isdisjoint(source_colours) and link_colours.isdisjoint(target_colours)
    )
    if not unsupported:
        return None
    if not math.isfinite(coverage_fraction) or coverage_fraction < 0:
        return None
    coverage = graph.link_coverage[link_id]
    source_coverage = graph.node_coverage[link.source]
    target_coverage = graph.node_coverage[link.target]
    if not all(math.isfinite(value) for value in (coverage, source_coverage, target_coverage)):
        return None
    floor = coverage_fraction * min(source_coverage, target_coverage)
    if coverage >= floor:
        return None
    if twins is not None:
        if ambiguous is not None and link_id in ambiguous:
            return None
        twin_id = twins.get(link_id)
        removed = {link_id} if twin_id is None else {link_id, twin_id}
    else:
        from bubbleblower.edits import _cut_twins

        try:
            removed = set(_cut_twins(graph, link_id))
        except ValueError:
            return None
    for twin_id in removed:
        twin_coverage = graph.link_coverage.get(twin_id)
        if twin_coverage is None or not math.isfinite(twin_coverage) or twin_coverage >= floor:
            return None
        if twin_id != link_id:
            twin = link_map[twin_id]
            twin_colours = {int(color) for color in twin.color_ids if int(color) in sample_ids}
            twin_source = {
                int(color) for color in unitig_map[twin.source].color_ids if int(color) in sample_ids
            }
            twin_target = {
                int(color) for color in unitig_map[twin.target].color_ids if int(color) in sample_ids
            }
            if twin_colours and not (
                twin_colours.isdisjoint(twin_source) and twin_colours.isdisjoint(twin_target)
            ):
                return None
    incident_map = incident
    if incident_map is None:
        incident_map = {}
        for item in link_map.values():
            incident_map.setdefault(item.source, set()).add(item.link_id)
            incident_map.setdefault(item.target, set()).add(item.link_id)
    for unitig_id in (link.source, link.target):
        if graph.node_coverage[unitig_id] <= 0:
            continue
        incident_ids = incident_map.get(unitig_id, set())
        if len(incident_ids) > len(removed):
            continue
        if not any(item_id not in removed for item_id in incident_ids):
            return None
    twin_note = ""
    for twin_id in sorted(removed):
        if twin_id == link_id:
            continue
        twin = link_map[twin_id]
        twin_note = (
            f" twin={twin_id} twin_coverage={graph.link_coverage[twin_id]:.17g} "
            f"twin_colours={sorted(int(color) for color in twin.color_ids if int(color) in sample_ids)}"
        )
    return (
        f"debranch {link_id} coverage={coverage:.17g} floor={floor:.17g} "
        f"link_colours={sorted(link_colours)} source_colours={sorted(source_colours)} "
        f"target_colours={sorted(target_colours)} namespace=sample|accession "
        f"colour_rule=empty_or_disjoint bridge_rule=keep_covered_unitig_linked{twin_note}"
    )


def _with_twins_for_cut(graph: AssemblyGraph, link_id: str) -> tuple[str, ...]:
    from bubbleblower.edits import _with_twins

    return _with_twins(graph, (link_id,))


def propose_debranch(
    graph: AssemblyGraph,
    *,
    coverage_fraction: float = _DEBRANCH_FRACTION,
    limit: int = 1,
    accepted: int = 0,
    deadline: float | None = None,
):
    """Yield rare link cuts. ``limit`` is the maximum cuts in one run."""
    if accepted >= limit:
        return
    if not any(row.get("namespace") in _DEBRANCH_NAMESPACES for row in (graph.cdbg.colors or [])):
        return
    seen: set[str] = set()
    link_map = {item.link_id: item for item in graph.cdbg.links}
    unitig_map = {item.unitig_id: item for item in graph.cdbg.unitigs}
    incident: dict[str, set[str]] = {}
    reverse: dict[tuple[str, str, str], set[str]] = {}
    for item in graph.cdbg.links:
        incident.setdefault(item.source, set()).add(item.link_id)
        incident.setdefault(item.target, set()).add(item.link_id)
        reverse.setdefault(
            (item.source, item.target, normalize_orientation(item.orientation), item.overlap),
            set(),
        ).add(item.link_id)
    from bubbleblower.edits import _twin_orientation

    twins: dict[str, str | None] = {}
    ambiguous: set[str] = set()
    claimant_counts = {
        key: len(ids) for key, ids in reverse.items()
    }
    for item in graph.cdbg.links:
        want = (item.target, item.source, _twin_orientation(item.orientation), item.overlap)
        bucket = reverse.get(want, set())
        if item.link_id in bucket:
            match_count = len(bucket) - 1
        else:
            match_count = len(bucket)
        if match_count != 1:
            twins[item.link_id] = None
            if match_count:
                ambiguous.add(item.link_id)
            continue
        matches = [next(link_id for link_id in bucket if link_id != item.link_id)]
        reverse_link = link_map[matches[0]]
        forward_key = (
            reverse_link.target,
            reverse_link.source,
            _twin_orientation(reverse_link.orientation),
            reverse_link.overlap,
        )
        claimant_count = claimant_counts.get(forward_key, 0)
        if reverse_link.link_id in reverse.get(forward_key, set()):
            claimant_count -= 1
        if claimant_count == 1:
            twins[item.link_id] = matches[0]
        else:
            twins[item.link_id] = None
            ambiguous.add(item.link_id)
    sample_ids = {
        int(row["color_id"])
        for row in (graph.cdbg.colors or [])
        if row.get("namespace") in _DEBRANCH_NAMESPACES
    }
    for link in graph.cdbg.links:
        if deadline is not None and time.monotonic() >= deadline:
            break
        if link.link_id in seen:
            continue
        reason = debranch_reason(
            graph,
            link.link_id,
            coverage_fraction=coverage_fraction,
            links=link_map,
            unitigs=unitig_map,
            incident=incident,
            twins=twins,
            ambiguous=ambiguous,
            sample_ids=sample_ids,
        )
        if reason is None:
            continue
        if deadline is not None and time.monotonic() >= deadline:
            break
        try:
            twin_id = twins.get(link.link_id)
            removed = (link.link_id,) if twin_id is None else (link.link_id, twin_id)
            edited, edit = cut_link(graph, link.link_id, reason=reason, removed=removed)
        except ValueError:
            continue
        seen.update(edit.source_ids)
        edit.payload["stranded_before"] = [list(pair) for pair in sorted(_stranded_pairs(graph, edit))]
        yield edited, edit


def _score_with_cut(score: Score, cuts: int) -> Score:
    penalty = -_DEBRANCH_PENALTY * cuts
    return replace(score, cut=penalty, total=score.total + penalty)


def _stranded_pairs(graph: AssemblyGraph, edit: Edit) -> set[tuple[str, int]]:
    """Return surviving unitig and colour pairs left stranded by one cut."""
    endpoints = set()
    for link in edit.payload["links"]:
        endpoints.add(link.source)
        endpoints.add(link.target)
    unitigs = {unitig.unitig_id: unitig for unitig in graph.cdbg.unitigs}
    resolved: list[str] = []
    for unitig_id in endpoints:
        if unitig_id in unitigs:
            resolved.append(unitig_id)
            continue
        for current_id in unitigs:
            pending = [graph.lineage.get(current_id, {}).get("parent_instance")]
            pending.extend(graph.lineage.get(current_id, {}).get("parent_instances", []))
            seen_parents = set()
            found = False
            while pending:
                parent = pending.pop()
                if not parent or parent in seen_parents:
                    continue
                if parent == unitig_id:
                    found = True
                    break
                seen_parents.add(parent)
                pending.append(graph.lineage.get(parent, {}).get("parent_instance"))
                pending.extend(graph.lineage.get(parent, {}).get("parent_instances", []))
            if found:
                resolved.append(current_id)
    incident: dict[str, set[int]] = {}
    for link in graph.cdbg.links:
        incident.setdefault(link.source, set()).update(link.color_ids)
        incident.setdefault(link.target, set()).update(link.color_ids)
    pairs: set[tuple[str, int]] = set()
    for unitig_id in resolved:
        if unitig_id not in unitigs:
            continue
        missing = set(unitigs[unitig_id].color_ids) - incident.get(unitig_id, set())
        for colour in missing:
            pairs.add((unitig_id, int(colour)))
    return pairs


def _stranded_penalty(graph: AssemblyGraph, edit: Edit) -> float:
    """Penalty for endpoint colours that no remaining incident link carries."""
    return sum(graph.node_coverage[unitig_id] for unitig_id, _colour in _stranded_pairs(graph, edit))


def _path_stranded(graph: AssemblyGraph, edits: list[Edit]) -> float:
    pairs: set[tuple[str, int]] = set()
    for edit in edits:
        if edit.edit_type == "debranch":
            before = set()
            for unitig_id, colour in edit.payload.get("stranded_before", []):
                for current_id, current_colour in _stranded_pairs(graph, edit):
                    if int(current_colour) != int(colour):
                        continue
                    if current_id == unitig_id or unitig_id in graph.lineage.get(current_id, {}).get(
                        "parent_instances", []
                    ):
                        before.add((current_id, int(colour)))
            pairs.update(_stranded_pairs(graph, edit) - before)
    return sum(graph.node_coverage[unitig_id] for unitig_id, _colour in pairs)


def _apply_stranded(score: Score, stranded: float) -> Score:
    if not stranded:
        return score
    return replace(score, colour=score.colour - stranded, total=score.total - stranded)


def _apply_colour_debt(score: Score, debt: float) -> Score:
    """Keep a cut from reclaiming colour credit that the cut itself withheld."""
    if not debt:
        return score
    return replace(score, colour=score.colour - debt, total=score.total - debt)


def _score_debranch(
    before_colour: float,
    graph: AssemblyGraph,
    edit: Edit,
    cuts: int,
    prior_edits: list[Edit],
    before: AssemblyGraph | None = None,
    colour_debt: float = 0.0,
) -> Score:
    """Score a cut. Colour cannot improve merely because an empty end is skipped."""
    scored = score_graph(graph)
    baseline = before if before is not None else graph
    previous = _stranded_pairs(baseline, edit)
    for prior in prior_edits:
        if prior.edit_type == "debranch":
            previous.update(_stranded_pairs(baseline, prior))
    new_pairs = _stranded_pairs(graph, edit) - previous
    stranded = sum(graph.node_coverage[unitig_id] for unitig_id, _colour in new_pairs)
    colour = min(scored.colour - colour_debt, before_colour) - stranded
    adjusted = replace(scored, colour=colour, total=scored.total - scored.colour + colour)
    return _score_with_cut(adjusted, cuts)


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
    max_debranch: int = 1,
    debranch_fraction: float = _DEBRANCH_FRACTION,
    ml_model: LaunchGcnModel | None = None,
    ranking: str = "global",
    route_by: str | None = None,
    candidate_trace: list[dict] | None = None,
) -> SearchResult:
    """Accept a globally improving edit at each iteration.

    With ranking="component", require local improvement, then check global
    improvement and rank survivors by adjusted local gain. Optional candidate_trace
    records both gains, including diagnostics for locally rejected candidates.
    Ranking "balanced" also screens physical unitig ends for fragmentation.
    "continuity" ranks eligible transactions by fewer unresolved walks, then
    less physical branching, then adjusted local gain. Split + join counts once.

    When ``frames`` is given, it receives a copy of the graph before the
    search and a copy after every accepted edit.
    """
    if route_by is not None:
        if ranking not in {"balanced", "continuity"}:
            raise ValueError("route_by requires balanced or continuity ranking")
        _routing_palette(graph, route_by)
    if ranking not in {"global", "component", "balanced", "continuity"}:
        raise ValueError(f"unknown greedy ranking: {ranking}")
    if ranking != "global" and (min_score_gain < 0 or not math.isfinite(min_score_gain)):
        raise ValueError("component ranking requires a finite nonnegative min_score_gain")
    started = time.monotonic()
    current = graph.copy()
    result = SearchResult(graph=current)
    result.scores.append(score_graph(current))
    if not math.isfinite(debranch_fraction) or debranch_fraction < 0:
        raise ValueError("debranch_fraction must be a finite non-negative number")
    if not isinstance(max_debranch, int) or isinstance(max_debranch, bool) or max_debranch < 0:
        raise ValueError("max_debranch must be a non-negative integer")
    result.debranch = {
        "coverage_fraction": debranch_fraction,
        "max_cuts": max_debranch,
        "colour_namespace": "sample|accession",
        "penalty": _DEBRANCH_PENALTY,
        "colour_rule": "sample link colours empty or disjoint from both endpoint sample colours",
        "bridge_rule": "refuse a cut that leaves a covered unitig with no links",
    }
    if frames is not None:
        frames.append(current.copy())
    stalled = 0
    state_id = 0
    expanded_current: AssemblyGraph | None = None
    cuts = 0
    colour_debt = 0.0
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
        posteriors, decisions = _classify_and_launch(current, bubbles, mode, ml_model)
        if iteration == 0:
            result.bubbles = bubbles
            result.posteriors = [posteriors[_bubble_key(bubble)] for bubble in bubbles]
            result.launch_decisions = [decisions[_bubble_key(bubble)] for bubble in bubbles]
        base = result.scores[-1]
        best_graph: AssemblyGraph | None = None
        best_edit: Edit | None = None
        best_score: Score | None = None
        best_rank = None
        continuity = ranking == "continuity"
        parent_degrees = end_degrees(current) if continuity else None
        parent_walks = {}
        scored_any = False
        seen_adjacent: set[tuple[str, ...]] = set()
        complete = True

        local = ComponentScores(current) if ranking != "global" else None
        shapes = {}

        def consider(candidate: AssemblyGraph, edit: Edit, adjust: float) -> None:
            nonlocal best_graph, best_score, best_rank, best_edit
            walk_gain = branch_gain = None if continuity else 0
            local_gain = None
            is_cut = edit.edit_type == "debranch"
            local_ok = True
            veto = None
            if local is not None:
                before, parent_score, after = local.views(candidate, edit)
                # Previous cut penalties and debt cancel in a marginal gain.
                if is_cut:
                    trial = _score_debranch(parent_score.colour, after, edit, 1, result.edits, before)
                else:
                    trial = score_graph(after)
                local_gain = trial.total - parent_score.total
                local_ok = local_gain > min_score_gain and local_gain + adjust > min_score_gain
                if continuity and edit.edit_type == "split":
                    edit.payload["trial_local_gain"] = local_gain
                if ranking in {"balanced", "continuity"} and local_ok:
                    if id(before) not in shapes:
                        shapes[id(before)] = structure(before)
                    prior, trial_shape = shapes[id(before)], structure(after)
                    veto = structural_veto(prior, trial_shape, edit.edit_type)
                    if continuity and not veto:
                        if id(before) not in parent_walks:
                            parent_walks[id(before)] = unresolved_walks(before, prior)
                        walk_gain = parent_walks[id(before)] - unresolved_walks(after, trial_shape)
                        branch_gain = prior.branch_excess - trial_shape.branch_excess
                        if walk_gain < 0:
                            veto = "more_unresolved_walks"
                if (not local_ok or veto) and candidate_trace is None:
                    return

            if is_cut:
                scored = _score_debranch(
                    base.colour, candidate, edit, cuts + 1, result.edits, current, colour_debt
                )
            else:
                scored = score_graph(candidate)
                if cuts:
                    scored = _score_with_cut(_apply_colour_debt(scored, colour_debt), cuts)
            if _deadline(max_runtime_s, started):
                return
            raw = scored.total - base.total
            global_ok = raw > min_score_gain and raw + adjust > min_score_gain
            if candidate_trace is not None:
                candidate_trace.append(dict(
                    iteration=iteration, operation=edit.edit_type, sources=edit.source_ids,
                    bubble=edit.bubble_id, reason=edit.reason, local_gain=local_gain,
                    global_gain=raw, adjustment=adjust, local_ok=local_ok if local else None,
                    global_ok=global_ok, structural_veto=veto,
                ))
                if continuity:
                    candidate_trace[-1].update(
                        walk_gain=walk_gain, branch_gain=branch_gain,
                        split_local_gain=edit.payload.get("split_local_gain"),
                    )
            if not local_ok or not global_ok or veto:
                return
            delta = (raw if local_gain is None else local_gain) + adjust
            rank = (walk_gain, branch_gain, delta)
            if best_rank is None or rank > best_rank or (rank == best_rank and _prefer_split(edit, best_edit)):
                best_rank = rank
                # Keep the primitive unchanged for any further lookahead.
                if continuity:
                    edit = replace(edit, payload=dict(edit.payload))
                    edit.payload.update(walk_gain=walk_gain, branch_gain=branch_gain)
                    edit.reason += f" walk_gain={walk_gain} branch_gain={branch_gain}"
                best_graph = candidate
                best_edit = edit
                best_score = scored
                if local_gain is not None:
                    edit.payload["component_gain"] = local_gain
                    edit.payload["global_gain"] = raw
                    edit.reason += f" component_gain={local_gain:.9g} global_gain={raw:.9g}"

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
                route_by=route_by,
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
                adjust = _edit_adjust(edit, posterior, decision)
                consider(candidate, edit, adjust)
                # Preview regardless of the standalone split's score. Only a
                # complete transaction may replace the current best state.
                if continuity and edit.edit_type == "split" and not _deadline(max_runtime_s, started):
                    deadline = None if max_runtime_s is None else started + max_runtime_s
                    for final, pair in split_merges(candidate, edit, parent_degrees, deadline):
                        if _deadline(max_runtime_s, started):
                            break
                        gain = edit.payload["trial_local_gain"]
                        pair.payload["split_local_gain"] = gain
                        pair.reason += f" split_local_gain={gain:.9g}"
                        consider(final, pair, adjust)
                if _deadline(max_runtime_s, started):
                    complete = False
                    break
            if not complete:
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
                consider(candidate, edit, 0.0)
                if _deadline(max_runtime_s, started):
                    complete = False
                    break
        if complete and cuts < max_debranch:
            for candidate, edit in propose_debranch(
                current,
                coverage_fraction=debranch_fraction,
                limit=max_debranch,
                accepted=cuts,
                deadline=None if max_runtime_s is None else started + max_runtime_s,
            ):
                if len(candidate.cdbg.unitigs) > max_instances:
                    continue
                if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                    complete = False
                    break
                scored_any = True
                consider(candidate, edit, 0.0)
                if _deadline(max_runtime_s, started):
                    complete = False
                    break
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
            if best_edit.edit_type == "debranch":
                cuts += 1
                colour_debt = score_graph(best_graph).colour - best_score.colour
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
    max_debranch: int = 1,
    debranch_fraction: float = _DEBRANCH_FRACTION,
    ml_model: LaunchGcnModel | None = None,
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
    beam_steps: dict[int, list[SearchStep]] = {0: []}
    colour_debts: dict[int, float] = {0: 0.0}
    result = SearchResult(graph=start, scores=[start_score])
    if not math.isfinite(debranch_fraction) or debranch_fraction < 0:
        raise ValueError("debranch_fraction must be a finite non-negative number")
    if not isinstance(max_debranch, int) or isinstance(max_debranch, bool) or max_debranch < 0:
        raise ValueError("max_debranch must be a non-negative integer")
    result.debranch = {
        "coverage_fraction": debranch_fraction,
        "max_cuts": max_debranch,
        "colour_namespace": "sample|accession",
        "penalty": _DEBRANCH_PENALTY,
        "colour_rule": "sample link colours empty or disjoint from both endpoint sample colours",
        "bridge_rule": "refuse a cut that leaves a covered unitig with no links",
    }
    bubbles = detect_bubbles(start)
    start_posteriors, start_decisions = _classify_and_launch(start, bubbles, mode, ml_model)
    result.bubbles = bubbles
    result.posteriors = list(start_posteriors.values())
    result.launch_decisions = list(start_decisions.values())
    for iteration in range(max_iterations):
        if _deadline(max_runtime_s, started):
            break
        pool: list[tuple[float, int, int, AssemblyGraph, list[Edit], list[Score], Edit | None]] = []
        beam_graphs = {id(item[2]) for item in beam}
        for state_id, parent_id, state, edits, scores in beam:
            base = scores[-1]
            pool.append((base.total, state_id, parent_id, state, edits, scores, None))
            state_bubbles = detect_bubbles(state)
            posteriors, decisions = _classify_and_launch(state, state_bubbles, mode, ml_model)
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
                        if any(item.edit_type == "debranch" for item in edits):
                            scored = _apply_colour_debt(scored, colour_debts.get(state_id, 0.0))
                            scored = _score_with_cut(
                                scored, sum(1 for item in edits if item.edit_type == "debranch")
                            )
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
                        beam_steps[child] = [
                            *beam_steps.get(state_id, []),
                            SearchStep(iteration, edit, base.total, scored.total, True, child, state_id),
                        ]
                        colour_debts[child] = colour_debts.get(state_id, 0.0)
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
                        if any(item.edit_type == "debranch" for item in edits):
                            scored = _apply_colour_debt(scored, colour_debts.get(state_id, 0.0))
                            scored = _score_with_cut(
                                scored, sum(1 for item in edits if item.edit_type == "debranch")
                            )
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
                        beam_steps[child] = [
                            *beam_steps.get(state_id, []),
                            SearchStep(iteration, edit, base.total, scored.total, True, child, state_id),
                        ]
                        colour_debts[child] = colour_debts.get(state_id, 0.0)
                cuts = sum(1 for item in edits if item.edit_type == "debranch")
                for candidate, edit in propose_debranch(
                    state,
                    coverage_fraction=debranch_fraction,
                    limit=max_debranch,
                    accepted=cuts,
                    deadline=None if max_runtime_s is None else started + max_runtime_s,
                ):
                    if len(candidate.cdbg.unitigs) > max_instances:
                        continue
                    if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                        break
                    scored = _score_debranch(
                        base.colour, candidate, edit, cuts + 1, edits, state, colour_debts.get(state_id, 0.0)
                    )
                    if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
                        break
                    raw = scored.total - base.total
                    if raw <= min_score_gain:
                        continue
                    child = next_state
                    next_state += 1
                    row = (
                        scored.total, child, state_id, candidate, [*edits, edit], [*scores, scored], edit
                    )
                    pool.append(row)
                    kept_children.append(row)
                    beam_steps[child] = [
                        *beam_steps.get(state_id, []),
                        SearchStep(iteration, edit, base.total, scored.total, True, child, state_id),
                    ]
                    colour_debts[child] = score_graph(candidate).colour - scored.colour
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
        # Reorder only tied split slots, preserving parent and non-split positions.
        slots: dict[float, list[int]] = {}
        for idx, row in enumerate(pool):
            if row[-1] is not None and row[-1].edit_type == "split":
                slots.setdefault(row[0], []).append(idx)
        for indices in slots.values():
            ordered = sorted((pool[i] for i in indices), key=lambda r: r[-1].payload["split_priority"])
            for i, row in zip(indices, ordered):
                pool[i] = row
        chosen = pool[:beam_width]
        best_adj, best_id, best_parent, best_graph, best_edits, best_scores, _edit = chosen[0]
        improved = best_scores[-1].total > result.scores[-1].total + min_score_gain
        result.graph = best_graph
        result.edits = best_edits
        result.scores = best_scores
        result.steps = list(beam_steps.get(best_id, []))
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
    max_debranch: int = 1,
    debranch_fraction: float = _DEBRANCH_FRACTION,
    ml_model: LaunchGcnModel | None = None,
) -> SearchResult:
    """Metropolis chain. The returned graph is the best scoring state seen."""
    started = time.monotonic()
    rng = random.Random(seed)
    current = graph.copy()
    current_score = score_graph(current)
    result = SearchResult(graph=current.copy(), scores=[current_score])
    if not math.isfinite(debranch_fraction) or debranch_fraction < 0:
        raise ValueError("debranch_fraction must be a finite non-negative number")
    if not isinstance(max_debranch, int) or isinstance(max_debranch, bool) or max_debranch < 0:
        raise ValueError("max_debranch must be a non-negative integer")
    result.debranch = {
        "coverage_fraction": debranch_fraction,
        "max_cuts": max_debranch,
        "colour_namespace": "sample|accession",
        "penalty": _DEBRANCH_PENALTY,
        "colour_rule": "sample link colours empty or disjoint from both endpoint sample colours",
        "bridge_rule": "refuse a cut that leaves a covered unitig with no links",
    }
    result.bubbles = detect_bubbles(current)
    start_posteriors, start_decisions = _classify_and_launch(current, result.bubbles, mode, ml_model)
    result.posteriors = list(start_posteriors.values())
    result.launch_decisions = list(start_decisions.values())
    best = current.copy()
    best_score = current_score.total
    best_edits: list[Edit] = []
    accepted_edits: list[Edit] = []
    state_id = 0
    colour_debt = 0.0
    proposal_cache: dict[int, tuple[AssemblyGraph, list]] = {}
    for iteration in range(n_steps):
        if _deadline(max_runtime_s, started):
            break
        bubbles = detect_bubbles(current)
        posteriors, decisions = _classify_and_launch(current, bubbles, mode, ml_model)
        cached = _cached_proposals(proposal_cache, current)
        if cached is not None:
            proposals = list(cached[1])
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
            cuts = sum(1 for item in accepted_edits if item.edit_type == "debranch")
            for candidate, edit in propose_debranch(
                current,
                coverage_fraction=debranch_fraction,
                limit=max_debranch,
                accepted=cuts,
                deadline=None if max_runtime_s is None else started + max_runtime_s,
            ):
                if len(candidate.cdbg.unitigs) <= max_instances:
                    proposals.append((candidate, edit, None, None))
            if complete and (max_runtime_s is None or time.monotonic() < started + max_runtime_s):
                proposal_cache[id(current)] = (current, list(proposals))
        if not proposals:
            result.steps.append(
                SearchStep(iteration, None, current_score.total, current_score.total, False, state_id, state_id)
            )
            break
        if max_runtime_s is not None and time.monotonic() >= started + max_runtime_s:
            break
        candidate, edit, posterior, decision = proposals[rng.randrange(len(proposals))]
        proposed = score_graph(candidate)
        if edit.edit_type == "debranch":
            proposed = _score_debranch(
                current_score.colour, candidate, edit, cuts + 1, accepted_edits, current, colour_debt
            )
        elif cuts:
            proposed = _apply_colour_debt(proposed, colour_debt)
            proposed = _score_with_cut(proposed, cuts)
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
        if edit.edit_type == "debranch":
            colour_debt = score_graph(candidate).colour - proposed.colour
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
