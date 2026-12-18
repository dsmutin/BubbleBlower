"""Mandatory: examples/half/run.py rejects non-executable MINIMAP2 with exit 2 (#1281 N4)."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory


def _run_half(repo_root: Path, minimap2_value: str) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["MINIMAP2"] = minimap2_value
    env["PATH"] = "/usr/bin:/bin"
    return subprocess.run(
        [sys.executable, str(repo_root / "examples" / "half" / "run.py")],
        capture_output=True,
        text=True,
        cwd=repo_root,
        env=env,
    )


def test_half_runner_rejects_directory_minimap2(repo_root: Path, tmp_path: Path) -> None:
    """A directory in MINIMAP2 must be reported as missing (exit 2)."""
    res = _run_half(repo_root, str(tmp_path))
    assert res.returncode == 2, res.stderr
    assert "minimap2" in res.stderr


def test_half_runner_rejects_non_executable_minimap2(repo_root: Path, tmp_path: Path) -> None:
    """A non-executable file in MINIMAP2 must be reported as missing (exit 2)."""
    dummy = tmp_path / "minimap2"
    dummy.write_text("#!/bin/sh\n", encoding="utf-8")
    dummy.chmod(0o644)
    res = _run_half(repo_root, str(dummy))
    assert res.returncode == 2, res.stderr
    assert "minimap2" in res.stderr
