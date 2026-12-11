"""Mandatory tests for ``examples/benchmark/run.py --namespace`` (#1199, #1200)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory

import metametro.bench.build  # noqa: F401

from bubbleblower.bench_input import BENCH_ROOT_ENV  # noqa: E402


def _load_runner():
    path = Path(__file__).resolve().parents[1] / "examples" / "benchmark" / "run.py"
    spec = importlib.util.spec_from_file_location("bb_benchmark_runner", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def shared_bench_root(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return tmp_path_factory.mktemp("bench_n50")


def _cap_search(monkeypatch: pytest.MonkeyPatch, mod, max_iterations: int = 1) -> None:
    orig = mod.greedy_search

    def _fast(graph, **kwargs):
        kwargs["max_iterations"] = min(kwargs.get("max_iterations", max_iterations), max_iterations)
        return orig(graph, **kwargs)

    monkeypatch.setattr(mod, "greedy_search", _fast)


def test_benchmark_runner_namespace_composition_and_gate_exit_1(
    tmp_path: Path, shared_bench_root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--namespace composition writes metrics.json and exits 1 when a gate fails."""
    mod = _load_runner()
    out_dir = tmp_path / "out_comp"
    monkeypatch.setattr(mod, "OUT_DIR", out_dir)
    monkeypatch.setenv(BENCH_ROOT_ENV, str(shared_bench_root))
    _cap_search(monkeypatch, mod, max_iterations=1)

    seen: list[tuple[str, ...] | None] = []
    orig_load = mod.load_bench_graph

    def _spy(name, *, namespaces=None, root=None):
        seen.append(namespaces)
        return orig_load(name, namespaces=namespaces, root=root)

    monkeypatch.setattr(mod, "load_bench_graph", _spy)
    monkeypatch.setattr(mod, "AMBER_F1_MIN", 1.1)
    code = mod.run(["--namespace", "composition"])
    assert seen == [("composition",)]
    assert code == 1
    metrics_path = out_dir / "metrics.json"
    assert metrics_path.is_file()
    metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
    assert metrics["namespace"] == "composition"
    assert "amber_f1" in metrics and "classification" in metrics and "resolution" in metrics


def test_benchmark_runner_namespace_none_passes_empty_namespaces(
    tmp_path: Path, shared_bench_root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--namespace none loads the colourless baseline (namespaces=()) and records 'none'."""
    mod = _load_runner()
    out_dir = tmp_path / "out_none"
    monkeypatch.setattr(mod, "OUT_DIR", out_dir)
    monkeypatch.setenv(BENCH_ROOT_ENV, str(shared_bench_root))
    _cap_search(monkeypatch, mod, max_iterations=1)

    seen: list[tuple[str, ...] | None] = []
    orig_load = mod.load_bench_graph

    def _spy(name, *, namespaces=None, root=None):
        seen.append(namespaces)
        return orig_load(name, namespaces=namespaces, root=root)

    monkeypatch.setattr(mod, "load_bench_graph", _spy)
    code = mod.run(["--namespace", "none"])
    assert seen == [()]
    assert code in (0, 1)
    metrics = json.loads((out_dir / "metrics.json").read_text(encoding="utf-8"))
    assert metrics["namespace"] == "none"
