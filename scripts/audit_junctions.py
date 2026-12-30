"""Audit observed junctions in two existing MetaMetro FASTG inputs from the same run."""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

from metametro.contracts.assembly import fastg_to_cfa

from bubbleblower.routes import route_beam

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def _rc(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


def _ends(graph):
    """Collapse reciprocal rows. Flag self-links and repeated neighbours."""
    sides = defaultdict(lambda: ({}, {}))
    blocked = set()
    for edge in graph.edges:
        a, b = edge["source"], edge["target"]
        x, y = edge["orientation"]
        if a == b:
            blocked.add(a)
            continue
        for uid, side, neighbour, endpoint in [(a, x == "+", b, y == "-"), (b, y == "-", a, x == "+")]:
            here, other = sides[uid][side], sides[uid][not side]
            if neighbour in other or here.get(neighbour, endpoint) != endpoint:
                blocked.add(uid)
            here[neighbour] = endpoint
    return sides, blocked


def _witnesses(graph, later, sites, k):
    """Find a centre plus its two observed outer bases inside a later segment.

    A pair is a weak consistency check. Repeated occurrences are pooled.
    Neither an unobserved crossing nor a missing centre is a negative label.
    """
    lookup = defaultdict(list)
    for uid, (left, right) in sites.items():
        centre = graph.sequences[uid]
        if "N" in centre:
            continue
        bases = []
        for side, neighbours in enumerate((left, right)):
            index = defaultdict(list)
            for neighbour, end in neighbours.items():
                seq = graph.sequences[neighbour]
                if end == side:
                    seq = _rc(seq)
                base = seq[k] if side else seq[-k - 1]
                if base != "N":
                    index[base].append(neighbour)
            bases.append(index)
        lookup[centre[:k + 1]].append((uid, centre, *bases))
    found = defaultdict(set)
    for forward in later.sequences.values():
        for seq in (forward, _rc(forward)):
            for pos in range(1, len(seq) - k - 1):
                for uid, centre, left, right in lookup.get(seq[pos:pos + k + 1], ()):
                    end = pos + len(centre)
                    if end >= len(seq) or not seq.startswith(centre, pos):
                        continue
                    a, b = left.get(seq[pos - 1], ()), right.get(seq[end], ())
                    if len(a) == len(b) == 1:
                        found[uid].add(frozenset((a[0], b[0])))
    return found


def _pairs(route):
    return {frozenset((group[0], item)) for group in route.groups for item in group[1:]}


def _features(route, flows):
    """Use only the initial graph. Never include a later match, ID or target."""
    shares = {key: value / sum(side.values()) for side in flows for key, value in side.items()}
    errors = [abs(shares[g[0]] - sum(shares[i] for i in g[1:])) for g in route.groups]
    agreement = sum(min(shares[g[0]], shares[i]) for g in route.groups for i in g[1:])
    paired_mass = sum(shares[g[0]] * sum(shares[i] for i in g[1:]) for g in route.groups)
    return [route.loss, max(errors), sum(errors), agreement, paired_mass]


def audit(graph, later, k):
    sides, blocked = _ends(graph)
    coverage = {node["node_id"]: float(node["coverage"]) for node in graph.nodes}
    degree = {uid: len(a.keys() | b.keys()) for uid, (a, b) in sides.items()}
    sites, skipped = {}, Counter()
    for uid, n in degree.items():
        if n < 5:
            continue
        left, right = sides[uid]
        if uid in blocked:
            skipped["self_or_repeated_neighbour"] += 1
        elif n > 8:
            skipped["above_exhaustive_budget"] += 1
        elif min(len(left), len(right)) < 2:
            skipped["too_few_anchors"] += 1
        elif any(not sum(coverage[x] for x in end) for end in sides[uid]):
            skipped["zero_flow"] += 1
        else:
            sites[uid] = sides[uid]

    found = _witnesses(graph, later, sites, k)
    rows = []
    for uid, ends in sorted(sites.items()):
        flows = [{n: coverage[n] for n in side} for side in ends]
        m, n = sorted(map(len, flows))
        # No prefix can have more than m**n possible assignments.
        exact = route_beam(*flows, width=m**n)
        optimum = exact[0].loss
        ties = [r for r in exact if abs(r.loss - optimum) < 1e-12]
        observed = found[uid]
        options = {}
        shortlist = route_beam(*flows, width=4)
        for width, routes in [(1, route_beam(*flows, width=1)), (4, shortlist)]:
            options[str(width)] = dict(
                optimal=abs(routes[0].loss - optimum) < 1e-12,
                regret=max(0.0, routes[0].loss - optimum),
                retained=len(_pairs(routes[0]) & observed),
                best_retained=max(len(_pairs(r) & observed) for r in routes),
                hypotheses=len(routes),
            )
        rows.append(dict(uid=uid, ends=[m, n], routes=len(exact), optima=len(ties),
                         possible=m*n, retained_capacity=n, observed=len(observed),
                         compatible=sum(observed <= _pairs(r) for r in exact),
                         # Abstain if later support is absent, contradictory or ambiguous.
                         unique_support=bool(observed) and sum(observed <= _pairs(r) for r in exact) == 1,
                         supported_optima=sum(observed <= _pairs(r) for r in ties),
                         options=options, features=[_features(r, flows) for r in shortlist],
                         rewards=[len(_pairs(r) & observed) for r in shortlist]))
    return dict(nodes=len(coverage), links=len(graph.edges), degree_max=max(degree.values(), default=0),
                degree_histogram=dict(Counter(degree.get(uid, 0) for uid in coverage)),
                skipped=dict(skipped), sites=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("initial", type=Path)
    parser.add_argument("later", type=Path)
    parser.add_argument("--k", type=int, required=True)
    parser.add_argument("--later-k", type=int, required=True)
    args = parser.parse_args()
    if not 0 < args.k < args.later_k:
        parser.error("require 0 < k < later-k")
    graphs = [fastg_to_cfa(f, k=k, graph_id=f.stem) for f, k in
              [(args.initial, args.k), (args.later, args.later_k)]]
    result = audit(*graphs, args.k)
    result.update(k=args.k, later_k=args.later_k, later_nodes=len(graphs[1].nodes),
                  sha256=[hashlib.sha256(f.read_bytes()).hexdigest() for f in (args.initial, args.later)])
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
