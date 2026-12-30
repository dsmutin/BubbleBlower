"""Compare local policies on the same frozen MetaMetro junctions."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from bubbleblower.route_mcts import RouteTree
from bubbleblower.routes import route_beam


def pairs(groups):
    return {frozenset((group[0], b)) for group in groups for b in group[1:]}


def predict(flows, k39, k79, simulations, seed):
    """The evaluation view is deliberately absent from this interface."""
    support = k39 | k79
    disjoint = RouteTree(*flows, support, max_extra=0)
    shared = RouteTree(*flows, support, max_extra=2)
    plain = RouteTree(*flows, max_extra=0)
    return {
        "beam4": route_beam(*flows)[0].groups,
        "uct_plain": plain.mcts(simulations, seed=seed)[0].groups,
        "beam4_guided": disjoint.beam()[0].groups,
        "uct_guided": disjoint.mcts(simulations, seed=seed)[0].groups,
        "beam4_shared": shared.beam()[0].groups,
        "uct_shared": shared.mcts(simulations, seed=seed)[0].groups,
        "beam4_shared_39": RouteTree(*flows, k39).beam()[0].groups,
        "beam4_shared_79": RouteTree(*flows, k79).beam()[0].groups,
        "uct_shared_39": RouteTree(*flows, k39).mcts(simulations, seed=seed)[0].groups,
        "uct_shared_79": RouteTree(*flows, k79).mcts(simulations, seed=seed)[0].groups,
    }


def evaluate(site, simulations, seed):
    flows = site["flows"]
    k39, k79 = ({frozenset(x) for x in site[key]} for key in ("k39", "k79"))
    support = k39 | k79
    outputs = predict(flows, k39, k79, simulations, seed)
    target = {frozenset(x) for x in site["k141"]}
    smaller, larger = sorted(map(len, flows))
    measurements = {}
    for name, groups in outputs.items():
        edges = pairs(groups)
        measurements[name] = dict(
            retained=len(edges & target), guide_lost=len(support - edges),
            extra=len(edges) - larger, novel=len((target - support) & edges),
            transitions=len(edges), groups=groups,
        )
    return dict(uid=site["uid"], degree=smaller + larger, possible=smaller * larger,
                minimum=larger, guide=len(support), target=len(target),
                novel=len(target - support), methods=measurements)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--simulations", type=int, default=32)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    data = json.loads(args.profile.read_text())
    rows = [evaluate(site, args.simulations, args.seed) for site in data["sites"]]
    print(json.dumps(dict(sha256=data["sha256"], sites=rows, simulations=args.simulations,
                          seed=args.seed), allow_nan=False))


if __name__ == "__main__":
    main()
