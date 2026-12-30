"""Extract a fixed local comparison set from existing MetaMetro assembly views."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from metametro.contracts.assembly import fastg_to_cfa

from scripts.audit_junctions import _ends, _witnesses


def extract(paths: dict[int, Path]):
    """Freeze the cohort before inspecting any auxiliary graph."""
    if set(paths) != {21, 39, 79, 141}:
        raise ValueError("expected four distinct stages")
    hashes = {k: hashlib.sha256(path.read_bytes()).hexdigest() for k, path in paths.items()}
    if len(set(hashes.values())) != len(paths):
        raise ValueError("repeated input file")
    graph = fastg_to_cfa(paths[21], k=21, graph_id="initial")
    sides, blocked = _ends(graph)
    coverage = {node["node_id"]: float(node["coverage"]) for node in graph.nodes}
    sites = {
        uid: ends for uid, ends in sides.items()
        if uid not in blocked and 5 <= sum(map(len, ends)) <= 8 and min(map(len, ends)) >= 2
        and all(sum(coverage[x] for x in end) > 0 for end in ends)
    }
    rows = {uid: dict(uid=uid, flows=[{x: coverage[x] for x in end} for end in ends])
            for uid, ends in sorted(sites.items())}
    for k in (39, 79, 141):
        view = fastg_to_cfa(paths[k], k=k, graph_id=f"stage{k}")
        matches = _witnesses(graph, view, sites, 21)
        for uid, record in rows.items():
            record[f"k{k}"] = sorted(sorted(pair) for pair in matches.get(uid, ()))
        del view
    return dict(sha256=hashes, nodes=len(coverage), sites=list(rows.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in (21, 39, 79, 141):
        parser.add_argument(f"--k{k}", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(extract({k: getattr(args, f"k{k}") for k in (21, 39, 79, 141)}),
                     allow_nan=False))


if __name__ == "__main__":
    main()
