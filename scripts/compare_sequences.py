"""Evaluate sequential graph edits on the frozen high-degree MetaMetro profiles."""

import argparse
import hashlib
import json
from pathlib import Path
from time import perf_counter

from metametro.contracts.assembly import fastg_to_cfa

from bubbleblower.continuity import unresolved_walks
from bubbleblower.edits import revert
from bubbleblower.graph import semantic_signature
from bubbleblower.junction import _arms, junction_beam
from bubbleblower.score import score_graph
from bubbleblower.search import beam_search
from bubbleblower.sequence_search import sequence_search, through_pairs
from bubbleblower.structure import structure
from bubbleblower.trajectory_reward import lengths
from scripts.replay_multik import _component, _components


def measure(g, root, method, guides, links, depth, budget, seed, limit, *, hints=(), audit=False):
    t = perf_counter()
    if method == "current":
        result = beam_search(g, max_iterations=depth, beam_width=4, max_instances=limit,
                             max_runtime_s=None, max_debranch=0)
    elif method == "junction":
        result = junction_beam(g, root, routing="shared", support=links, depth=2,
                               max_instances=limit, max_trials=budget)
    else:
        result = sequence_search(
            g, root, policy="beam" if method in {"beam", "lengthbeam"} else "mcts",
            monotone=method == "monotone", support=guides, depth=depth, budget=budget,
            seed=seed, max_instances=limit, allow_uncoloured=True, audit_lengths=audit,
            objective="length" if method in {"length", "lengthbeam", "soft", "finish", "finishsoft"}
            else "legacy", allow_completed_components=method in {"finish", "finishsoft"},
            hints=hints)
    elapsed = perf_counter() - t
    graph = result.graph
    graph.validate()
    edits = tuple(result.edits)
    pairs = through_pairs(g, graph, root, edits)
    restored = graph
    for edit in reversed(edits):
        restored = revert(restored, edit)
    if semantic_signature(restored) != semantic_signature(g):
        raise RuntimeError(f"{method} failed round trip")
    old, new = structure(g), structure(graph)
    output = dict(seconds=elapsed, ops=[e.edit_type for e in edits],
                  gain=score_graph(graph).total - score_graph(g).total,
                  branches=old.branch_excess-new.branch_excess,
                  walks=unresolved_walks(g, old)-unresolved_walks(graph, new),
                  isolated=new.isolated-old.isolated, free=new.free_ends-old.free_ends,
                  complete=(new.lines+new.circles)-(old.lines+old.circles),
                  lost=len(guides-pairs), possible=len(pairs))
    if audit:
        original = lengths(g, g)
        final = lengths(g, graph, edits)
        output.update(total=original.total, resolved=final.resolved-original.resolved,
                      deleted=final.deleted, extra=final.extra)
    if hasattr(result, "attempts"):
        trace = result.trace
        chosen = []
        i = result.selected
        while i is not None:
            chosen.append(i)
            i = trace[i]["parent"]
        output.update(attempts=result.attempts, invalid=result.invalid, simulations=result.simulations,
                      chosen=chosen[::-1], trace=trace)
    return output, pairs


def compare(initial, profile, args):
    if hashlib.sha256(initial.read_bytes()).hexdigest() != profile["sha256"]["21"]:
        raise ValueError("input does not match profile")
    graph = fastg_to_cfa(initial, k=21, graph_id="initial")
    parts = _components(graph)
    controls = 0
    for row in sorted(profile["sites"], key=lambda r: r["uid"]):
        focus = row["uid"]
        ids = parts[focus]
        degree = sum(map(len, row["flows"]))
        if len(ids) > 500 or degree < args.min_degree or (degree == 5 and controls >= 4):
            continue
        if degree == 5:
            controls += 1
        g = _component(graph, ids)
        g.validate()
        signature = semantic_signature(g)
        root = g.unitig_id_for_member(focus)
        sides = _arms(g, root)
        if not sides or len(g.unitig(root).members) != 1:
            raise ValueError(f"{focus} changed during compaction")
        member = {m: v for side in sides for v in side.values() for m in g.unitig(v).members}
        mapping = {v: lid for side in sides for lid, v in side.items()}
        if len({member[x] for end in row["flows"] for x in end}) != degree:
            raise ValueError(f"ambiguous neighbour mapping at {focus}")

        def pairs(k):
            return {frozenset(member[x] for x in pair) for pair in row[k]}

        guides = pairs("k79")
        links = [tuple(mapping[x] for x in pair) for pair in guides]
        results = {}
        for method in args.methods:
            policy = method.split("_")[0]
            seed = int(method[5:]) if method.startswith("mcts_") else args.seed
            budget = 256 if method == "beam_long" else args.budget
            output, kept = measure(g, root, policy, guides, links, args.depth, budget,
                                   seed, 500 + args.depth * 4,
                                   hints=pairs("k39") if policy in {"soft", "finishsoft"} else (),
                                   audit=args.audit_lengths)
            output["early_lost"] = len(pairs("k39") - kept)
            output.update(seed=seed, budget=budget)
            if semantic_signature(g) != signature:
                raise RuntimeError("parent changed")
            output["target_lost"] = len(pairs("k141") - kept)
            results[method] = output
        yield dict(uid=focus, root=root, degree=degree, size=len(ids), units=len(g.cdbg.unitigs),
                   component=min(ids), target=len(pairs("k141")), guides=len(guides),
                   early=len(pairs("k39")), observed=len(pairs("k39") | guides),
                   seed=args.seed, depth=args.depth, budget=args.budget,
                   sha256=profile["sha256"], methods=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("initial", type=Path)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--budget", type=int, default=48)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--min-degree", type=int, default=5)
    parser.add_argument("--audit-lengths", action="store_true")
    parser.add_argument("--methods", nargs="+",
                        choices=["current", "junction", "beam", "mcts", "monotone",
                                 "beam_long", "mcts_17", "mcts_89", "length", "lengthbeam", "soft",
                                 "finish", "finishsoft"],
                        default=["current", "junction", "beam", "mcts", "monotone"])
    args = parser.parse_args()
    for record in compare(args.initial, json.loads(args.profile.read_text()), args):
        print(json.dumps(record, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
