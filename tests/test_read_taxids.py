"""Mandatory tests for evaluation-only pre-generation read taxids (#277)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest
from metametro.errors import ContractError

from bubbleblower.bench_input import (
    BENCH_ROOT_ENV,
    ensure_bench,
    load_bench_graph,
    load_read_taxids,
    read_taxid_colours,
)

pytestmark = pytest.mark.mandatory


def _load_runner():
    path = Path(__file__).resolve().parents[1] / "examples" / "benchmark" / "run.py"
    spec = importlib.util.spec_from_file_location("bb_benchmark_runner_taxids", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_load_read_taxids_and_eval_colours_without_input_leak(tmp_path: Path) -> None:
    bench_dir = ensure_bench("bubble_reads_2", root=tmp_path)
    taxids = load_read_taxids(bench_dir)
    assert len(taxids) == 40
    assert len(set(taxids.values())) >= 2

    # Graph loaded for input must not carry gold taxon colours.
    _root, graph = load_bench_graph("bubble_reads_2", namespaces=("sample",), root=tmp_path)
    namespaces = {str(row.get("namespace")) for row in (graph.cdbg.colors or [])}
    assert "taxon" not in namespaces

    eval_colours = read_taxid_colours(graph, bench_dir)
    assert set(eval_colours) == {u.unitig_id for u in graph.cdbg.unitigs}
    assert any(vals for vals in eval_colours.values())
    # Calling read_taxid_colours must not mutate input graph colours.
    assert {str(row.get("namespace")) for row in (graph.cdbg.colors or [])} == namespaces


def test_load_read_taxids_rejects_missing_empty_blank_and_duplicate(tmp_path: Path) -> None:
    with pytest.raises(ContractError, match="missing pre-generation read taxid table"):
        load_read_taxids(tmp_path / "no_such_bench")

    empty_file = tmp_path / "empty.tsv"
    empty_file.write_text("", encoding="utf-8")
    with pytest.raises(ContractError, match="empty or malformed"):
        load_read_taxids(empty_file)

    blank_genome = tmp_path / "blank.tsv"
    blank_genome.write_text("read_id\tsample_id\tgenome_id\nr1\ts1\t\n", encoding="utf-8")
    with pytest.raises(ContractError, match="empty read_id or genome_id"):
        load_read_taxids(blank_genome)

    dup_read = tmp_path / "dup.tsv"
    dup_read.write_text("read_id\tsample_id\tgenome_id\nr1\ts1\tg1\nr1\ts1\tg2\n", encoding="utf-8")
    with pytest.raises(ContractError, match="duplicate read_id"):
        load_read_taxids(dup_read)


def test_benchmark_runner_require_read_taxids_fails_without_table_and_passes_with_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    mod = _load_runner()
    out_dir = tmp_path / "out_taxids"
    monkeypatch.setattr(mod, "OUT_DIR", out_dir)
    monkeypatch.setenv(BENCH_ROOT_ENV, str(tmp_path))

    # bubble_strain_3_n50 lacks ground_truth/read_to_genome.tsv -> must exit 2 with no metrics.json
    code = mod.run(["--namespace", "composition", "--require-read-taxids"])
    assert code == 2
    assert not (out_dir / "metrics.json").exists()

    # Providing a read-level bench table succeeds without leaking taxon into input colours
    reads_bench = ensure_bench("bubble_reads_2", root=tmp_path)
    orig = mod.greedy_search
    monkeypatch.setattr(mod, "greedy_search", lambda graph, **kw: orig(graph, **{**kw, "max_iterations": 1}))
    code_ok = mod.run(["--namespace", "composition", "--read-taxids-from", str(reads_bench)])
    assert code_ok in (0, 1)
    metrics = json.loads((out_dir / "metrics.json").read_text(encoding="utf-8"))
    assert metrics["read_taxids"]["n_reads"] == 40
    assert metrics["read_taxids"]["n_genomes"] >= 2
