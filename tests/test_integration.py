"""Mandatory: integrative path (CLI → built-in strain bubble)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from bubbleblower.cli import main

pytestmark = pytest.mark.mandatory


def test_cli_writes_output_file(tmp_path: Path) -> None:
    """CLI can write the result JSON to a file."""
    out = tmp_path / "result.json"
    assert main(["-o", str(out)]) == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["ok"] is True
    assert payload["status"] == "resolved"
    assert payload["decision"] == "strain"


def test_cli_cdbg_on_bench_directory_writes_tables_and_resolved(tmp_path: Path) -> None:
    """CLI --cdbg on a MetaMetro benchbuild cdbg/ directory reads CFA coverage and writes outputs (#237)."""
    from bubbleblower.bench_input import ensure_bench

    bench_dir = ensure_bench("bubble_error_1")
    out_dir = tmp_path / "out_cdbg"
    assert main(["--cdbg", str(bench_dir / "cdbg"), "--out-dir", str(out_dir)]) == 0
    assert (out_dir / "bubble_results.tsv").is_file()
    assert (out_dir / "edit_history.tsv").is_file()
    assert (out_dir / "state_scores.tsv").is_file()
    assert (out_dir / "resolved" / "metadata.yaml").is_file()

    out_bench = tmp_path / "out_bench"
    assert main(["--cdbg", str(bench_dir), "--out-dir", str(out_bench)]) == 0
    assert (out_bench / "bubble_results.tsv").is_file()
    assert (out_bench / "resolved" / "metadata.yaml").is_file()
