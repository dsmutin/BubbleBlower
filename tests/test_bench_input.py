"""``ensure_bench`` and ``load_bench_graph`` honour a bench root (#1165) and reject a missing namespace (#1169); an empty tuple drops every colour (#1172); gold ``taxon`` is refused even when the build has it (#1200)."""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.mandatory

import metametro.bench.build  # noqa: F401

from metametro.errors import ContractError  # noqa: E402

from bubbleblower.bench_input import BENCH_ROOT_ENV, ensure_bench, load_bench_graph  # noqa: E402

BENCH = "mock_bubble"


def test_root_argument_builds_under_root(tmp_path, monkeypatch):
    monkeypatch.delenv(BENCH_ROOT_ENV, raising=False)
    root, graph = load_bench_graph(BENCH, root=tmp_path)
    assert root.is_relative_to(tmp_path / "data" / "bench" / BENCH)
    assert (root / "cfa" / "metadata.yaml").is_file()
    assert graph.cdbg.unitigs
    assert ensure_bench(BENCH, root=tmp_path) == root


def test_env_root_is_used_without_argument(tmp_path, monkeypatch):
    monkeypatch.setenv(BENCH_ROOT_ENV, str(tmp_path))
    root = ensure_bench(BENCH)
    assert root.is_relative_to(tmp_path / "data" / "bench" / BENCH)


def test_argument_wins_over_env(tmp_path, monkeypatch):
    monkeypatch.setenv(BENCH_ROOT_ENV, str(tmp_path / "env"))
    root = ensure_bench(BENCH, root=tmp_path / "arg")
    assert root.is_relative_to(tmp_path / "arg")
    assert not (tmp_path / "env").exists()


def test_missing_namespace_raises(tmp_path, monkeypatch):
    monkeypatch.delenv(BENCH_ROOT_ENV, raising=False)
    with pytest.raises(ContractError, match="load_bench_gold"):
        load_bench_graph(BENCH, namespaces=("taxon",), root=tmp_path)


def test_empty_namespaces_drop_every_colour(tmp_path, monkeypatch):
    monkeypatch.delenv(BENCH_ROOT_ENV, raising=False)
    _root, coloured = load_bench_graph(BENCH, root=tmp_path)
    _root, colourless = load_bench_graph(BENCH, namespaces=(), root=tmp_path)
    assert coloured.cdbg.colors
    assert not colourless.cdbg.colors
    assert all(not unitig.color_ids for unitig in colourless.cdbg.unitigs)
    assert all(not any(edge) for unitig in colourless.cdbg.unitigs for edge in unitig.internal_edge_colors)
    assert any(link.color_ids for link in coloured.cdbg.links)
    assert colourless.cdbg.links and all(not link.color_ids for link in colourless.cdbg.links)
    assert any(row.color_ids for row in coloured.cdbg.mapping)
    assert colourless.cdbg.mapping and all(not row.color_ids for row in colourless.cdbg.mapping)
    assert len(colourless.cdbg.unitigs) == len(coloured.cdbg.unitigs)
    assert len(colourless.cdbg.links) == len(coloured.cdbg.links)


def _build_with_taxon_layer(root):
    """Build ``mock_bubble`` under ``root`` and relabel its ``sample`` layer as ``taxon``.

    The relabelled layer exists only in this test. It stands in for an old
    build that still carries gold ``taxon`` as a colour namespace.
    """
    from metametro.formats.cdbg.io import dump_cdbg, load_cdbg
    from metametro.formats.cfa.io import dump_cfa, load_cfa

    bench = ensure_bench(BENCH, root=root)
    cfa = load_cfa(bench / "cfa")
    cdbg = load_cdbg(bench / "cdbg")
    for rows in (cfa.colors, cdbg.colors):
        for row in rows:
            if row["namespace"] == "sample":
                row["namespace"] = "taxon"
    dump_cfa(cfa, bench / "cfa")
    dump_cdbg(cdbg, bench / "cdbg")
    return bench


def test_taxon_is_refused_even_when_the_build_has_it(tmp_path, monkeypatch):
    monkeypatch.delenv(BENCH_ROOT_ENV, raising=False)
    _build_with_taxon_layer(tmp_path)
    _root, graph = load_bench_graph(BENCH, root=tmp_path)
    assert "taxon" in {row["namespace"] for row in graph.cdbg.colors}
    for namespaces in (("taxon",), ("composition", "taxon")):
        with pytest.raises(ContractError, match="gold ground truth.*load_bench_gold"):
            load_bench_graph(BENCH, namespaces=namespaces, root=tmp_path)
    _root, composition = load_bench_graph(BENCH, namespaces=("composition",), root=tmp_path)
    assert {row["namespace"] for row in composition.cdbg.colors} == {"composition"}
def _load_benchmark_runner():
    import importlib.util
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "examples" / "benchmark" / "run.py"
    spec = importlib.util.spec_from_file_location("bb_benchmark_run", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_benchmark_runner_contract_error_exits_2_and_clears_stale_metrics(
    tmp_path, monkeypatch, capsys
):
    """#1200: ContractError exits 2, prints to stderr, and removes stale metrics.json."""
    mod = _load_benchmark_runner()
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    stale = out_dir / "metrics.json"
    stale.write_text('{"stale": true}\n', encoding="utf-8")
    monkeypatch.setattr(mod, "OUT_DIR", out_dir)
    monkeypatch.setenv(BENCH_ROOT_ENV, str(tmp_path / "bench"))

    code = mod.run(["--namespace", "taxon"])
    captured = capsys.readouterr()
    assert code == 2
    assert "error:" in captured.err
    assert not stale.exists()

    # Unknown namespace also exits 2 and leaves no metrics.json.
    stale.write_text('{"stale": true}\n', encoding="utf-8")
    code2 = mod.run(["--namespace", "no_such_layer"])
    captured2 = capsys.readouterr()
    assert code2 == 2
    assert "error:" in captured2.err
    assert not stale.exists()
