"""Length accounting on original unitigs for private edit trajectories."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

from bubbleblower.components import weak_components
from bubbleblower.structure import end_degrees


def origin_paths(original, edits):
    """Report the original, ordered unitig path in each surviving instance."""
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
    return paths


@dataclass(frozen=True)
class Lengths:
    """Original unitig lengths, before overlap trimming, in the edited component."""

    total: int
    resolved: int
    deleted: int
    extra: int


def lengths(original, graph, edits=()):
    """Credit each original once only if all its live occurrences are resolved."""
    paths = origin_paths(original, edits)
    if paths.keys() != {u.unitig_id for u in graph.cdbg.unitigs}:
        raise ValueError("trajectory does not match the endpoint unitigs")
    degree = end_degrees(graph)
    live, unfinished = Counter(), set()
    for part in weak_components(graph):
        ends = [degree[uid, i] for uid in part for i in (0, 1)]
        complete = any(ends) and max(ends) == 1
        for uid in part:
            live.update(paths[uid])
            if not complete:
                unfinished.update(paths[uid])
    total = resolved = deleted = extra = 0
    for u in original.cdbg.unitigs:
        size = len(u.sequence)
        total += size
        count = live[u.unitig_id]
        if count == 0:
            deleted += size
        else:
            extra += (count - 1) * size
            if u.unitig_id not in unfinished:
                resolved += size
    if not total:
        raise ValueError("expected a positive original sequence length")
    return Lengths(total, resolved, deleted, extra)


def utility(before: Lengths, after: Lengths, *, walks, branches, initial_walks,
            initial_branches, lost, observed):
    """Root-relative dimensionless objective. Weights are experimental priors."""
    if before.total != after.total or before.total <= 0:
        raise ValueError("expected the same positive original length")
    return ((4 * (after.resolved - before.resolved) - 6 * after.deleted
             - 0.5 * after.extra) / before.total
            + walks / max(1, initial_walks)
            + branches / max(1, initial_branches)
            - lost / max(1, observed))


def safe_completion(before, after, initial: Lengths, final: Lengths):
    """Exception only to the veto on more components with residual branching."""
    return (after.components > before.components
            and after.branched <= before.branched
            and after.isolated <= before.isolated
            and after.free_ends <= before.free_ends
            and after.branch_excess < before.branch_excess
            and after.lines + after.circles > before.lines + before.circles
            and final.resolved > initial.resolved and not final.deleted)
