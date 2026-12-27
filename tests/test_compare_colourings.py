"""Mandatory tests for the #1172 input colouring comparison runner."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT_PATH = REPO_ROOT / "examples" / "benchmark" / "compare_colourings.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("compare_colourings", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("bad_ns", ["taxon", "Taxon", "TAXON", " taxon "])
def test_compare_colourings_rejects_gold_taxon(bad_ns: str) -> None:
    from metametro.errors import ContractError

    mod = _load_module()
    with pytest.raises(ContractError, match="gold ground truth"):
        mod.compare_colourings("bubble_strain_3_n50", (bad_ns,))


@pytest.mark.parametrize("bad_ns", ["taxon", "Taxon", "TAXON", " taxon"])
def test_compare_colourings_cli_exits_2_on_gold_taxon(bad_ns: str) -> None:
    mod = _load_module()
    assert mod.main(["--namespaces", bad_ns]) == 2


def test_compare_colourings_does_not_mask_non_namespace_contract_error(monkeypatch) -> None:
    from metametro.errors import ContractError

    mod = _load_module()

    def _stale_build(*_args, **_kwargs):
        raise ContractError(["bench bubble_strain_3_n50 has no gold_namespaces in manifest.yaml (stale build)"])

    monkeypatch.setattr(mod, "load_bench_graph", _stale_build)
    with pytest.raises(ContractError, match="stale build"):
        mod.compare_colourings("bubble_strain_3_n50", ("composition",))


def test_compare_colourings_reports_real_metrics_and_unavailable_kraken2() -> None:
    mod = _load_module()
    report = mod.compare_colourings(
        "bubble_strain_3_n50",
        ("none", "composition", "decaying", "kraken2"),
    )
    assert report["bench"] == "bubble_strain_3_n50"
    assert report["recommended_default"] == "composition"

    for ns in ("none", "composition", "decaying"):
        entry = report["namespaces"][ns]
        assert entry["status"] == "ok"
        assert entry["classification"]["amber_f1"] >= 0.85
        assert entry["classification"]["auroc_error"] >= 0.90
        assert entry["resolution"]["amber_f1"] >= 0.85
        assert entry["resolution"]["delta_score"] >= 0.0
        assert entry["resolution"]["false_pops"] >= 0.0
        assert "kmer_divergence" in entry["debubblers"]
        assert "colour_topology" in entry["debubblers"]

    kraken = report["namespaces"]["kraken2"]
    assert kraken["status"] == "unavailable"
    assert "classification" not in kraken
    assert "resolution" not in kraken

    table = mod.format_markdown_table(report)
    assert "| `composition` | ok |" in table
    assert "| `kraken2` | unavailable |" in table
