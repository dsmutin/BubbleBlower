#!/usr/bin/env python3
"""Read-level example. The graph is the MetaMetro ToCUMG of the simulated reads.

Reads, the de Bruijn CFA, and its colours come from MetaMetro. BubbleBlower
adopts that compacted graph and does not build a second allele graph.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
_METAMETRO = ROOT.parent / "metametro" / "src"
if _METAMETRO.is_dir():
    sys.path.insert(0, str(_METAMETRO))

from bubbleblower.bench_input import load_bench_graph, load_read_taxids, read_taxid_colours  # noqa: E402
from bubbleblower.detect import detect_bubbles  # noqa: E402


def run() -> int:
    """Load the MetaMetro two-strain read graph and count bubbles on that ToCUMG."""
    from metametro.formats.cfa.io import load_cfa

    root, graph = load_bench_graph("bubble_reads_2", namespaces=("sample",))
    cfa = load_cfa(root / "cfa")
    read_taxids = load_read_taxids(root)
    eval_unitig_taxids = read_taxid_colours(graph, root)
    n_reads = len(read_taxids)
    bubbles = detect_bubbles(graph)
    colours = graph.cdbg.colors or []
    samples = sorted(
        str(row["value"]) for row in colours if row.get("namespace") == "sample"
    )
    payload = {
        "n_reads": n_reads,
        "n_cfa_nodes": len(cfa.nodes),
        "n_unitigs": len(graph.cdbg.unitigs),
        "n_bubbles": len(bubbles),
        "n_colours": len(colours),
        "sample_colours": samples,
        "eval_taxid_genomes": sorted(set(read_taxids.values())),
        "n_unitigs_with_eval_taxid": sum(1 for vals in eval_unitig_taxids.values() if vals),
        "coverage_source": graph.coverage_source,
        "graph_source": "metametro.benchbuild bubble_reads_2",
    }
    out = Path(__file__).resolve().parent / "data"
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))
    if payload["n_reads"] != 40 or payload["n_colours"] != 2 or samples != ["sample_A", "sample_B"] or payload["n_unitigs"] < 1:
        return 1
    if graph.cdbg.metadata.get("contract") != "cfa_to_cdbg":
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
