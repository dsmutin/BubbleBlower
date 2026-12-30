"""Rank remaining unresolved paths and preview one newly exposed join."""

from __future__ import annotations

import time
from collections import Counter
from collections.abc import Iterator

from bubbleblower.edits import Edit, merge_adjacent
from bubbleblower.graph import AssemblyGraph
from bubbleblower.structure import End, Structure, contig_walks, end_degrees


def unresolved_walks(graph: AssemblyGraph, shape: Structure) -> int:
    """Each complete line, circle or isolate accounts for exactly one walk."""
    return len(contig_walks(graph)) - shape.lines - shape.circles - shape.isolated


def split_merges(
    child: AssemblyGraph, split: Edit, parent_degrees: Counter[End], deadline: float | None,
) -> Iterator[tuple[AssemblyGraph, Edit]]:
    """One more primitive on a private split, including a losing split.

    Only contract an edge from a formerly branched physical end. Keep both
    MetaMetro proposals in order, since the second addresses the first's IDs.
    """
    copies = set(split.target_ids)
    eligible = []
    for edge in child.cdbg.links:
        if edge.overlap is None or edge.orientation not in (None, "++"):
            continue
        if (edge.source in copies) == (edge.target in copies):
            continue
        side = int(edge.source in copies)
        if parent_degrees[split.source_ids[0], side] > 1:
            eligible.append(edge)
    if not eligible:
        return
    degrees = end_degrees(child)
    for edge in sorted(eligible, key=lambda e: e.link_id):
        if deadline is not None and time.monotonic() >= deadline:
            return
        if degrees[edge.source, 1] != 1 or degrees[edge.target, 0] != 1:
            continue
        try:
            final, merge = merge_adjacent(child, edge.link_id, union_colours=True)
        except ValueError:
            continue
        external = tuple(uid for uid in merge.source_ids if uid not in copies)
        remaining = tuple(uid for uid in split.target_ids if uid not in merge.source_ids)
        yield final, Edit(
            edit_id=f"{split.edit_id}+{merge.edit_id}",
            edit_type="split_merge",
            source_ids=split.source_ids + external,
            target_ids=remaining + merge.target_ids,
            reason=f"{split.reason} then {merge.reason} link={edge.link_id}",
            bubble_id=split.bubble_id,
            payload={"parts": (split, merge), "link": edge.link_id},
        )
