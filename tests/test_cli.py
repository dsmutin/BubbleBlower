"""Mandatory: CLI entry works."""

from __future__ import annotations

import json

import pytest

from bubbleblower.cli import main

pytestmark = pytest.mark.mandatory


def test_cli_version(capsys: pytest.CaptureFixture[str]) -> None:
    """--version prints the package version."""
    assert main(["--version"]) == 0
    out = capsys.readouterr().out.strip()
    assert out


def test_cli_baseline_stdout(capsys: pytest.CaptureFixture[str]) -> None:
    """Default CLI run prints JSON for the built-in strain bubble."""
    assert main([]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["status"] == "resolved"
    assert payload["ok"] is True
    assert payload["decision"] == "strain"


def test_cli_search_defaults_to_greedy(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    """Without --search the CLI runs and reports greedy search."""
    assert main(["--out-dir", str(tmp_path / "out")]) == 0
    assert json.loads(capsys.readouterr().out)["search"] == "greedy"


def test_cli_search_none_is_greedy_alias(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    """The deprecated value none still runs greedy search."""
    assert main(["--out-dir", str(tmp_path / "out"), "--search", "none"]) == 0
    assert json.loads(capsys.readouterr().out)["search"] == "greedy"


def test_cli_missing_link_coverage_raises_value_error(tmp_path) -> None:
    """CLI --cdbg without link_coverage.tsv raises ValueError instead of KeyError (#1214)."""
    from metametro.formats.cdbg.io import dump_cdbg
    from bubbleblower.fixtures import strain_bubble

    graph = strain_bubble()
    cdbg_dir = tmp_path / "cdbg"
    dump_cdbg(graph.cdbg, cdbg_dir)
    rows = ["unitig_id\tcoverage"] + [f"{uid}\t{cov}" for uid, cov in graph.node_coverage.items()]
    (cdbg_dir / "node_coverage.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="link_coverage.tsv"):
        main(["--cdbg", str(cdbg_dir)])
