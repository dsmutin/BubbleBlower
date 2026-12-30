"""Exercise multi-k splits on intact, size-bounded weak components of archived FASTG."""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

from metametro.contracts.assembly import fastg_to_cfa

from bubbleblower.edits import revert
from bubbleblower.graph import adopt_cfa, semantic_signature
from bubbleblower.junction import _arms, junction_beam
from bubbleblower.structure import structure


def _components(graph):
    adjacent = defaultdict(set)
    for edge in graph.edges:
        a, b = edge["source"], edge["target"]
        adjacent[a].add(b)
        adjacent[b].add(a)
    parts = {}
    for uid in adjacent:
        if uid in parts:
            continue
        part = {uid}
        stack = [uid]
        while stack:
            for v in adjacent[stack.pop()]:
                if v not in part:
                    part.add(v)
                    stack.append(v)
        parts.update(dict.fromkeys(part, part))
    return parts


def _component(graph, ids):
    """Select whole components before MetaMetro compaction. No artificial tips."""
    return adopt_cfa(replace(
        graph, nodes=[n for n in graph.nodes if n["node_id"] in ids],
        sequences={uid: graph.sequences[uid] for uid in sorted(ids)},
        edges=[e for e in graph.edges if e["source"] in ids],
    ))


def _needs_sharing(row):
    ends = row["flows"]
    pairs = {frozenset(pair) for key in ("k39", "k79") for pair in row[key]}
    used = set().union(*pairs)
    return len(pairs) + max(len(end.keys() - used) for end in ends) > max(map(len, ends))


def _connections(graph, children, arms):
    """Recover actual through-pairs from the final topology, including abstentions."""
    pairs = set()
    for uid in children:
        neighbours = {link.target if link.source == uid else link.source
                      for link in graph.cdbg.links if uid in (link.source, link.target)}
        left, right = [{lid for lid, other in end.items() if other in neighbours} for end in arms]
        pairs.update(frozenset((a, b)) for a in left for b in right)
    return pairs


def replay(initial, profile, limit):
    if hashlib.sha256(initial.read_bytes()).hexdigest() != profile["sha256"]["21"]:
        raise ValueError("input does not match profile")
    graph = fastg_to_cfa(initial, k=21, graph_id="initial")
    parts = _components(graph)
    outputs = []
    for row in profile["sites"]:
        if not _needs_sharing(row):
            continue
        focus = row["uid"]
        ids = parts[focus]
        record = dict(uid=focus, size=len(ids))
        outputs.append(record)
        if len(ids) > limit:
            record["skip"] = "size"
            continue
        g = _component(graph, ids)
        g.validate()
        root = g.unitig_id_for_member(focus)
        arms = _arms(g, root)
        if not arms or len(g.unitig(root).members) != 1:
            record["skip"] = "compaction"
            continue
        member_link = {member: lid for side in arms for lid, other in side.items()
                       for member in g.unitig(other).members}
        needed = set().union(*row["flows"])
        if not needed <= member_link.keys() or len({member_link[x] for x in needed}) != len(needed):
            record["skip"] = "ambiguous_mapping"
            continue
        def witnesses(name):
            return {frozenset(member_link[x] for x in pair) for pair in row[name]}

        late = witnesses("k79")
        guides = late | witnesses("k39")
        signature = semantic_signature(g)
        prior = structure(g)
        for mode, support in (("exclusive", ()), ("shared", guides), ("mcts", guides),
                              ("shared_79", late), ("mcts_79", late)):
            result = junction_beam(g, root, routing=mode.split("_")[0], support=support,
                                   max_instances=limit + 8, depth=1)
            result.graph.validate()
            undone = result.graph
            for edit in reversed(result.edits):
                undone = revert(undone, edit)
            if semantic_signature(undone) != signature or semantic_signature(g) != signature:
                raise RuntimeError("split did not reverse")
            after = structure(result.graph)
            children = result.edits[0].target_ids if result.edits else (root,)
            connections = _connections(result.graph, children, arms)
            if result.edits:
                groups = result.edits[0].payload["route_groups"]
                expected = {frozenset((grp[0], b)) for grp in groups for b in grp[1:]}
                if connections != expected:
                    raise RuntimeError("actual graph differs from proposed groups")
            record[mode] = dict(selected=result.selected, trials=result.trace,
                                possible=len(connections), guide_lost=len(guides - connections),
                                target_lost=len(witnesses("k141") - connections),
                                excess_drop=prior.branch_excess-after.branch_excess,
                                isolate_delta=after.isolated-prior.isolated,
                                free_end_delta=after.free_ends-prior.free_ends)
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("initial", type=Path)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--limit", type=int, default=500)
    args = parser.parse_args()
    print(json.dumps(replay(args.initial, json.loads(args.profile.read_text()), args.limit),
                     allow_nan=False))


if __name__ == "__main__":
    main()
