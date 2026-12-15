"""bubbleblower: Iterative debubbling of totally coloured assembly graphs"""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version
from pathlib import Path


def _version() -> str:
    """Return the package version.

    A source checkout (``src/bubbleblower`` beside ``pyproject.toml``) reads the
    repository ``VERSION`` file. An installed wheel or conda package has no
    ``VERSION`` beside it and reads the installed distribution metadata, which
    setuptools filled from that same file at build time.
    """
    package = Path(__file__).resolve().parent
    repo = package.parents[1]
    source_version = repo / "VERSION"
    if package.parent.name == "src" and (repo / "pyproject.toml").is_file() and source_version.is_file():
        return source_version.read_text(encoding="utf-8").strip()
    try:
        return version("bubbleblower")
    except PackageNotFoundError as exc:
        raise RuntimeError(
            "bubbleblower version is unknown: no source VERSION file and no installed distribution metadata"
        ) from exc


__version__ = _version()
