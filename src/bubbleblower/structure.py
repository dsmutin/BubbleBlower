"""Physical unitig ends, unambiguous walks and fragmentation diagnostics."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

from bubbleblower.components import weak_components
from bubbleblower.graph import AssemblyGraph, normalize_orientation

End = tuple[str, int]  # 0 is left on the stored sequence, 1 is right.


def _edges(graph: AssemblyGraph):
    """Count reciprocal records once while preserving genuine parallel links."""
    counts = Counter()
    for link in graph.cdbg.links:
        strand = normalize_orientation(link.orientation)
        a = (link.source, int(strand[0] == "+"))
        b = (link.target, int(strand[1] == "-"))
        counts[a, b, link.overlap] += 1
    for (a, b, overlap), count in counts.items():
        reverse = counts[b, a, overlap]
        if a > b and reverse:
            continue
        for _ in range(max(count, reverse)):
            yield a, b, overlap


@dataclass(frozen=True)
class Structure:
    """Counts of physical ends and complete connected components."""

    components: int
    isolated: int
    free_ends: int
    branch_excess: int
    lines: int
    circles: int
    branched: int
    line_nodes: int
    circle_nodes: int
    largest: int


def end_degrees(graph: AssemblyGraph) -> Counter[End]:
    """Count physical links incident on each unitig end."""
    degree = Counter()
    for a, b, _ in _edges(graph):
        degree[a] += 1
        degree[b] += 1
    return degree


def structure(graph: AssemblyGraph) -> Structure:
    """Classify entire components, never counting a free end twice on an isolate."""
    degree = end_degrees(graph)
    parts = weak_components(graph)
    lines = circles = branched = isolated = free = line_nodes = circle_nodes = 0
    for part in parts:
        ends = [degree[uid, side] for uid in part for side in (0, 1)]
        if not any(ends):
            isolated += 1
            continue
        free += ends.count(0)
        if max(ends) > 1:
            branched += 1
        elif 0 in ends:
            lines += 1
            line_nodes += len(part)
        else:
            circles += 1
            circle_nodes += len(part)
    return Structure(len(parts), isolated, free, sum(n - 1 for n in degree.values()),
                     lines, circles, branched, line_nodes, circle_nodes,
                     max(map(len, parts), default=0))


def structural_veto(before: Structure, after: Structure, operation: str) -> str | None:
    """Reject fragmentation in the balanced and continuity search."""
    if operation == "merge":
        # Compacting an entire line can legitimately create a single long unitig.
        return None
    if after.isolated > before.isolated:
        return "new_isolate"
    if operation in {"split", "split_merge"} and after.branch_excess >= before.branch_excess:
        return "no_branch_reduction"
    if after.branched and (after.components > before.components or after.free_ends > before.free_ends):
        return "unresolved_fragmentation"
    return None


@dataclass(frozen=True)
class Walk:
    """One linear stretch or circle with its traversed overlaps, including closure."""

    nodes: tuple[tuple[str, str], ...]
    overlaps: tuple[int | None, ...]
    circular: bool


def contig_walks(graph: AssemblyGraph) -> list[Walk]:
    """Visit every unitig once. Stop on either side of an ambiguous junction."""
    edges = list(_edges(graph))
    degree = Counter(end for a, b, _ in edges for end in (a, b))
    joins = {}
    for a, b, overlap in edges:
        if degree[a] == degree[b] == 1:
            joins[a] = (b, overlap)
            joins[b] = (a, overlap)
    ids = sorted(u.unitig_id for u in graph.cdbg.unitigs)
    starts = [(uid, side) for side in (0, 1) for uid in ids if (uid, side) not in joins]
    seen = set()
    walks = []
    # Every remaining component has no exposed end, so start its circle on the plus strand.
    for start in starts + [(uid, 0) for uid in ids]:
        if start[0] in seen:
            continue
        nodes, overlaps = [], []
        entry = start
        while True:
            uid, side = entry
            nodes.append((uid, "+" if side == 0 else "-"))
            seen.add(uid)
            edge = joins.get((uid, 1 - side))
            if edge is None:
                break
            entry, overlap = edge
            overlaps.append(overlap)
            if entry == start:
                break
            if entry[0] in seen:
                raise ValueError("ambiguous walk revisits an internal unitig")
        walks.append(Walk(tuple(nodes), tuple(overlaps), len(overlaps) == len(nodes)))
    return walks
