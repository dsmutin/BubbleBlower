"""Simple bubble detection on a totally coloured graph.

A bubble is two or more internally disjoint paths that leave one oriented
unitig and enter one oriented unitig. Internal unitigs have in-degree 1 and
out-degree 1. Each link is an arc between oriented unitigs (``orientation``,
default ``++``). A graph that stores both strands of an adjacency (MEGAHIT)
yields every bubble once per strand; the copy with the smaller ``bubble_id``
is kept. ``detect_superbubbles`` finds a region with one entrance and one
exit whose internal unitigs may branch.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass

from bubbleblower.graph import AssemblyGraph, sequence_hash


_FLIP_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

Oriented = tuple[str, str]


@dataclass(frozen=True)
class Branch:
    """One branch from the source.

    For a simple bubble this is the path to the sink, exclusive of both ends.
    For a superbubble the branch stops at the next internal fork or at the sink.

    ``strands`` gives the strand (``+`` or ``-``) of each unitig in ``path``.
    """

    path: tuple[str, ...]
    links: tuple[str, ...]
    strands: tuple[str, ...] = ()


@dataclass(frozen=True)
class Bubble:
    """One detected bubble. ``bubble_id`` is a sequence signature over oriented sequences."""

    bubble_id: str
    source: str
    sink: str
    branches: tuple[Branch, ...]
    parent_bubble_id: str | None = None
    source_strand: str = "+"
    sink_strand: str = "+"


def _oriented_sequence(graph: AssemblyGraph, node: Oriented) -> str:
    sequence = graph.unitig(node[0]).sequence
    return sequence if node[1] == "+" else sequence.translate(_FLIP_COMPLEMENT)[::-1]


def _arcs(graph: AssemblyGraph):
    outgoing: dict[Oriented, list[tuple[str, Oriented]]] = {}
    indeg: dict[Oriented, int] = {}
    outdeg: dict[Oriented, int] = {}
    for link in graph.cdbg.links:
        orientation = link.orientation or "++"
        source, target = (link.source, orientation[0]), (link.target, orientation[1])
        outgoing.setdefault(source, []).append((link.link_id, target))
        outdeg[source] = outdeg.get(source, 0) + 1
        indeg[target] = indeg.get(target, 0) + 1
    for arcs in outgoing.values():
        arcs.sort()
    return outgoing, indeg, outdeg


def _walk(link_id: str, node: Oriented, source: Oriented, outgoing, indeg, outdeg, limit: int):
    """Follow a non-branching oriented path. The far node is the candidate sink."""
    path: list[Oriented] = []
    links = [link_id]
    seen = {source}
    while True:
        if node in seen:
            return None
        if indeg.get(node, 0) != 1 or outdeg.get(node, 0) != 1:
            return tuple(path), tuple(links), node
        if len(path) >= limit:
            return None
        seen.add(node)
        path.append(node)
        links.append(outgoing[node][0][0])
        node = outgoing[node][0][1]


def _signature(graph: AssemblyGraph, source: Oriented, sink: Oriented, branches) -> str:
    tokens = [sequence_hash(_oriented_sequence(graph, source)), sequence_hash(_oriented_sequence(graph, sink))]
    for path, links in branches:
        # An empty branch is a direct link; its id must not enter the signature.
        text = "".join(_oriented_sequence(graph, node) for node in path) if path else ""
        tokens.append(sequence_hash(text))
    return hashlib.sha256("|".join(tokens).encode("ascii")).hexdigest()[:16]


def detect_bubbles(graph: AssemblyGraph, *, max_internal: int = 32) -> list[Bubble]:
    """Return simple bubbles, one per strand pair. Order is stable across identical graphs."""
    outgoing, indeg, outdeg = _arcs(graph)
    found: dict[tuple, Bubble] = {}
    for source in sorted(outgoing):
        arcs = outgoing[source]
        if len(arcs) < 2:
            continue
        grouped: dict[Oriented, list[tuple[tuple[Oriented, ...], tuple[str, ...]]]] = {}
        for link_id, node in arcs:
            walked = _walk(link_id, node, source, outgoing, indeg, outdeg, max_internal)
            if walked is None:
                continue
            path, link_ids, sink = walked
            if sink == source:
                continue
            grouped.setdefault(sink, []).append((path, link_ids))
        for sink, branches in grouped.items():
            unique = list(dict.fromkeys(sorted(branches, key=lambda item: item[1])))
            if len(unique) < 2:
                continue
            internal = [node[0] for path, _ in unique for node in path]
            if len(internal) != len(set(internal)) or {source[0], sink[0]} & set(internal):
                continue
            bubble = Bubble(
                bubble_id=_signature(graph, source, sink, unique),
                source=source[0],
                sink=sink[0],
                branches=tuple(
                    Branch(tuple(node[0] for node in path), links, tuple(node[1] for node in path))
                    for path, links in unique
                ),
                source_strand=source[1],
                sink_strand=sink[1],
            )
            key = (
                frozenset((source[0], sink[0])),
                frozenset(frozenset(branch.path) for branch in bubble.branches),
            )
            if key not in found or bubble.bubble_id < found[key].bubble_id:
                found[key] = bubble
    return sorted(found.values(), key=lambda bubble: bubble.bubble_id)


def _incoming(graph: AssemblyGraph) -> dict[Oriented, list[tuple[str, Oriented]]]:
    incoming: dict[Oriented, list[tuple[str, Oriented]]] = {}
    for link in graph.cdbg.links:
        orientation = link.orientation or "++"
        source, target = (link.source, orientation[0]), (link.target, orientation[1])
        incoming.setdefault(target, []).append((link.link_id, source))
    return incoming


def _reach(start: Oriented, stop: Oriented, arcs: dict[Oriented, list[tuple[str, Oriented]]], limit: int) -> set[Oriented] | None:
    """Return nodes reachable from ``start`` without expanding ``stop``."""
    seen = {start}
    stack = [start]
    while stack:
        node = stack.pop()
        if node == stop and node != start:
            continue
        for _link_id, nxt in arcs.get(node, []):
            if nxt in seen:
                continue
            seen.add(nxt)
            if len(seen) > limit:
                return None
            stack.append(nxt)
    return seen


def _exit_branches(
    source: Oriented,
    sink: Oriented,
    outgoing: dict[Oriented, list[tuple[str, Oriented]]],
    region: set[Oriented],
) -> list[tuple[tuple[Oriented, ...], tuple[str, ...]]]:
    """Return one branch per source exit, walking until the next fork or the sink."""
    branches = []
    for link_id, node in outgoing.get(source, []):
        if node not in region:
            continue
        path: list[Oriented] = []
        links = [link_id]
        seen = {source}
        while node != sink and node not in seen and len(outgoing.get(node, [])) == 1:
            seen.add(node)
            path.append(node)
            links.append(outgoing[node][0][0])
            node = outgoing[node][0][1]
        if node == sink or node in region:
            branches.append((tuple(path), tuple(links)))
    return branches


def _region_has_cycle(
    region: set[Oriented],
    outgoing: dict[Oriented, list[tuple[str, Oriented]]],
) -> bool:
    """Return whether any node in ``region`` can reach itself inside the region."""
    for start in region:
        seen: set[Oriented] = set()
        stack = [nxt for _link_id, nxt in outgoing.get(start, []) if nxt in region]
        while stack:
            node = stack.pop()
            if node == start:
                return True
            if node in seen:
                continue
            seen.add(node)
            stack.extend(nxt for _link_id, nxt in outgoing.get(node, []) if nxt in region)
    return False


def _oriented_exits(
    graph: AssemblyGraph,
    outgoing: dict[Oriented, list[tuple[str, Oriented]]],
    incoming: dict[Oriented, list[tuple[str, Oriented]]],
    indeg: dict[Oriented, int],
    outdeg: dict[Oriented, int],
    max_internal: int,
) -> list[tuple[Oriented, Oriented]]:
    """Return oriented entrance-exit pairs whose region is closed and acyclic."""
    del graph
    exits = []
    limit = max_internal + 2
    for source in sorted(outgoing):
        if outdeg.get(source, 0) < 2:
            continue
        reachable = _reach(source, source, outgoing, 10**9)
        if reachable is None:
            continue
        for sink in sorted(reachable):
            if sink == source or indeg.get(sink, 0) < 2:
                continue
            forward = _reach(source, sink, outgoing, limit)
            backward = _reach(sink, source, incoming, limit)
            if forward is None or backward is None or forward != backward:
                continue
            if _region_has_cycle(forward, outgoing):
                continue
            if any(
                pred not in forward
                for node in forward
                if node != source
                for _link_id, pred in incoming.get(node, [])
            ):
                continue
            if any(
                succ not in forward
                for node in forward
                if node != sink
                for _link_id, succ in outgoing.get(node, [])
            ):
                continue
            exits.append((source, sink))
    return exits


def detect_superbubbles(graph: AssemblyGraph, *, max_internal: int = 32) -> list[Bubble]:
    """Return superbubbles whose internal unitigs may branch.

    A superbubble has one oriented entrance and one oriented exit. Every
    internal node is reached only from inside the region, and every exit
    from an     internal node stays inside until the sink. The region is acyclic and
    minimal: a closer valid exit for the same entrance is preferred. Simple
    bubbles, whose internal unitigs have in-degree 1 and out-degree 1, are
    left to ``detect_bubbles``.
    """
    outgoing, indeg, outdeg = _arcs(graph)
    incoming = _incoming(graph)
    found: dict[tuple, Bubble] = {}
    limit = max_internal + 2
    accepted: list[tuple[Oriented, Oriented, set[Oriented]]] = []
    for source in sorted(outgoing):
        if outdeg.get(source, 0) < 2:
            continue
        reachable = _reach(source, source, outgoing, 10**9)
        if reachable is None:
            continue
        for sink in sorted(reachable):
            if sink == source or indeg.get(sink, 0) < 2:
                continue
            forward = _reach(source, sink, outgoing, limit)
            backward = _reach(sink, source, incoming, limit)
            if forward is None or backward is None or forward != backward:
                continue
            region = forward
            if _region_has_cycle(region, outgoing):
                continue
            if any(
                pred not in region
                for node in region
                if node != source
                for _link_id, pred in incoming.get(node, [])
            ):
                continue
            if any(
                succ not in region
                for node in region
                if node != sink
                for _link_id, succ in outgoing.get(node, [])
            ):
                continue
            if not any(
                node not in (source, sink) and (indeg.get(node, 0) != 1 or outdeg.get(node, 0) != 1)
                for node in region
            ):
                continue
            paths = _exit_branches(source, sink, outgoing, region)
            if len(paths) < 2:
                continue
            unique = list(dict.fromkeys(sorted(paths, key=lambda item: item[1])))
            bubble = Bubble(
                bubble_id=_signature(graph, source, sink, unique),
                source=source[0],
                sink=sink[0],
                branches=tuple(
                    Branch(tuple(node[0] for node in path), links, tuple(node[1] for node in path))
                    for path, links in unique
                ),
                source_strand=source[1],
                sink_strand=sink[1],
            )
            key = (source, sink, frozenset(region))
            if key not in found or bubble.bubble_id < found[key].bubble_id:
                found[key] = bubble
                accepted.append((source, sink, region))
    closer_exits = _oriented_exits(graph, outgoing, incoming, indeg, outdeg, max_internal)
    closer_exits.extend((item[0], item[1]) for item in accepted)
    minimal = []
    for bubble in found.values():
        source = (bubble.source, bubble.source_strand)
        sink = (bubble.sink, bubble.sink_strand)
        region = next(item[2] for item in accepted if item[0] == source and item[1] == sink)
        if any(
            other_source == source and other_sink != sink and other_sink in region
            for other_source, other_sink in closer_exits
        ):
            continue
        minimal.append(bubble)
    return sorted(minimal, key=lambda bubble: bubble.bubble_id)
