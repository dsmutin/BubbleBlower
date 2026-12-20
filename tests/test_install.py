"""Mandatory: a non-editable install imports and reports VERSION (#1273 D1)."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory


def test_non_editable_install_reports_version(repo_root: Path, tmp_path: Path) -> None:
    """``pip install .`` outside the checkout must import without the source VERSION file."""
    target = tmp_path / "site"
    build = subprocess.run(
        [sys.executable, "-m", "pip", "install", "-q", "--no-deps", "--no-build-isolation",
         "--target", str(target), str(repo_root)],
        capture_output=True, text=True, cwd=tmp_path,
    )
    assert build.returncode == 0, build.stderr
    assert not (target / "VERSION").exists()
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PYTHONPATH"] = str(target)
    run = subprocess.run(
        [sys.executable, "-c", "from bubbleblower.cli import main; main([\"--version\"])"],
        capture_output=True, text=True, cwd=tmp_path, env=env,
    )
    assert run.returncode == 0, run.stderr
    expected = (repo_root / "VERSION").read_text(encoding="utf-8").strip()
    assert run.stdout.strip() == expected


def test_version_does_not_import_metametro(repo_root: Path) -> None:
    """``bubbleblower --version`` must work before MetaMetro is installed."""
    script = """
import sys

class BlockMetaMetro:
    def find_spec(self, name, path, target=None):
        if name == "metametro" or name.startswith("metametro."):
            raise ModuleNotFoundError(name)
        return None

sys.meta_path.insert(0, BlockMetaMetro())
from bubbleblower.cli import main
raise SystemExit(main(["--version"]))
"""
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PYTHONPATH"] = str(repo_root / "src")
    run = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        text=True,
        env=env,
    )
    assert run.returncode == 0, run.stderr
    expected = (repo_root / "VERSION").read_text(encoding="utf-8").strip()
    assert run.stdout.strip() == expected
