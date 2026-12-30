"""Read-only views for scoring a graph edit in its original weak component."""

from __future__ import annotations

from dataclasses import replace

from bubbleblower.edits import Edit
from bubbleblower.graph import AssemblyGraph
from bubbleblower.score import Score, score_graph


def weak_components(graph: AssemblyGraph) -> list[frozenset[str]]:
    """Partition unitigs by physical links, retaining isolated unitigs."""
    neighbours = {unit.unitig_id: [] for unit in graph.cdbg.unitigs}
    for link in graph.cdbg.links:
        neighbours[link.source].append(link.target)
        neighbours[link.target].append(link.source)
    seen = set()
    parts = []
    for root in neighbours:
        if root in seen:
            continue
        members = {root}
        stack = [root]
        while stack:
            for uid in neighbours[stack.pop()]:
                if uid not in members:
                    members.add(uid)
                    stack.append(uid)
        seen.update(members)
        parts.append(frozenset(members))
    return parts


def _score_view(graph: AssemblyGraph, ids: frozenset[str]) -> AssemblyGraph:
    """Restrict the inputs read by score_graph. Never edit or export this shallow view."""
    units = [u for u in graph.cdbg.unitigs if u.unitig_id in ids]
    links = [e for e in graph.cdbg.links if e.source in ids and e.target in ids]
    return replace(
        graph,
        cdbg=replace(graph.cdbg, unitigs=units, links=links),
        node_coverage={uid: v for uid, v in graph.node_coverage.items() if uid in ids},
        link_coverage={e.link_id: graph.link_coverage[e.link_id] for e in links},
    )


class ComponentScores:
    """Cache parent scores for one round. The child retains every descendant fragment."""

    def __init__(self, parent: AssemblyGraph):
        self.parent = parent
        self.members = {uid: part for part in weak_components(parent) for uid in part}
        self.cache: dict[frozenset[str], tuple[AssemblyGraph, Score]] = {}

    def views(self, child: AssemblyGraph, edit: Edit) -> tuple[AssemblyGraph, Score, AssemblyGraph]:
        """Resolve edge-only pops and cuts from saved links, including both orientations."""
        links = edit.payload.get("links", ())
        if edit.edit_type == "debranch" or not edit.source_ids:
            uid = links[0].source
        else:
            uid = edit.source_ids[0]
        part = self.members[uid]
        if part not in self.cache:
            before = _score_view(self.parent, part)
            self.cache[part] = before, score_graph(before)
        before, score = self.cache[part]
        # All new instances belong to this edit, even when it disconnects the parent.
        descendants = frozenset(
            u.unitig_id for u in child.cdbg.unitigs
            if u.unitig_id in part or u.unitig_id not in self.members
        )
        return before, score, _score_view(child, descendants)
