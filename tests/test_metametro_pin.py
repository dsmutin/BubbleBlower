"""Tests that MetaMetro version and commit pin stay consistent across repo files."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory

REPO_ROOT = Path(__file__).resolve().parent.parent


def _read_env_pin() -> tuple[str, str, str]:
    text = (REPO_ROOT / "environment.yml").read_text(encoding="utf-8")
    url_match = re.search(
        r"git\+https://github\.com/dsmutin/metaMetro\.git@([0-9a-f]{40})#egg=metametro",
        text,
    )
    assert url_match is not None, "environment.yml must pin a 40-char MetaMetro commit SHA"
    full_sha = url_match.group(1)

    comment_match = re.search(r"#\s*MetaMetro\s+(\d+\.\d+\.\d+)\s+\(([0-9a-f]{7,40})\)", text)
    assert comment_match is not None, "environment.yml must document MetaMetro version and short SHA"
    version, short_sha = comment_match.group(1), comment_match.group(2)
    assert full_sha.startswith(short_sha), (
        f"environment.yml short SHA {short_sha} does not prefix full SHA {full_sha}"
    )
    return version, short_sha, full_sha


def test_metametro_pin_consistent_across_repo() -> None:
    version, short_sha, full_sha = _read_env_pin()

    full_tests = (REPO_ROOT / ".github" / "workflows" / "full-tests.yml").read_text(encoding="utf-8")
    ref_match = re.search(r"^\s*ref:\s*([0-9a-f]{40})\s*$", full_tests, re.MULTILINE)
    assert ref_match is not None, "full-tests.yml must pin a 40-char MetaMetro ref"
    assert ref_match.group(1) == full_sha
    assert version in full_tests

    pyproject = (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert f"({short_sha}, v{version})" in pyproject

    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    assert f"`{short_sha}` (v{version})" in readme

    contributing = (REPO_ROOT / "CONTRIBUTING.md").read_text(encoding="utf-8")
    assert f"MetaMetro {version}" in contributing

    agent_rule = (REPO_ROOT / "agents" / "rules" / "examples.mdc").read_text(encoding="utf-8")
    cursor_rule = (REPO_ROOT / ".cursor" / "rules" / "examples.mdc").read_text(encoding="utf-8")
    assert agent_rule == cursor_rule, "agents/rules/examples.mdc and .cursor/rules/examples.mdc diverged"
    assert f"**MetaMetro {version}** (`{full_sha}`" in agent_rule
