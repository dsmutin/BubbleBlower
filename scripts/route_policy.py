"""Fit one linear contextual bandit on archived route shortlists, then freeze it."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def _load(paths):
    rows = []
    identities = set()
    for path in paths:
        data = json.loads(path.read_text())
        if (data["k"], data["later_k"]) != (21, 141):
            raise ValueError("this pilot uses only the 21 and 141 pair")
        if identities.intersection(data["sha256"]):
            raise ValueError("repeated input")
        identities.update(data["sha256"])
        rows.extend(s for s in data["sites"] if s["observed"])
    if not rows:
        raise ValueError("no observed crossings")
    return identities, rows


def train(rows):
    """Exact expected policy gradient over all four actions, no sampling.

    Subtract the current policy mean reward as a baseline for each junction.
    A site has unit weight independent of how many crossings were observed.
    """
    x = np.asarray([s["features"] for s in rows], dtype=float)
    y = np.asarray([s["rewards"] for s in rows], dtype=float)
    if x.shape != (len(rows), 4, 5) or y.shape != (len(rows), 4):
        raise ValueError("expected four routes and five features per route")
    y /= np.asarray([s["observed"] for s in rows])[:, None]
    weights = np.zeros(5)
    for _ in range(200):
        logits = x @ weights
        p = np.exp(logits - logits.max(axis=1, keepdims=True))
        p /= p.sum(axis=1, keepdims=True)
        advantage = y - (p * y).sum(axis=1, keepdims=True)
        weights += ((p * advantage)[:, :, None] * x).sum(axis=1).mean(axis=0)
    return weights


def choose(features, weights):
    """Use only the five first-view flow statistics to select one action."""
    return int(np.argmax(np.asarray(features) @ weights))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train", nargs="+", type=Path, required=True)
    parser.add_argument("--test", nargs="+", type=Path, required=True)
    args = parser.parse_args()
    train_ids, rows = _load(args.train)
    test_ids, test = _load(args.test)
    if train_ids & test_ids:
        parser.error("training and test share an input")
    weights = train(rows)
    choices = [choose(s["features"], weights) for s in test]
    baseline = [s["rewards"][0] for s in test]
    picked = [s["rewards"][i] for s, i in zip(test, choices, strict=True)]
    print(json.dumps(dict(
        train_sites=len(rows), test_sites=len(test), train_hashes=sorted(train_ids),
        test_hashes=sorted(test_ids), weights=weights.tolist(), changed=sum(i != 0 for i in choices),
        observed=sum(s["observed"] for s in test),
        greedy=sum(s["options"]["1"]["retained"] for s in test),
        beam=sum(baseline), policy=sum(picked), ceiling=sum(max(s["rewards"]) for s in test),
        wins=sum(a > b for a, b in zip(picked, baseline)),
        losses=sum(a < b for a, b in zip(picked, baseline)),
    ), allow_nan=False))


if __name__ == "__main__":
    main()
