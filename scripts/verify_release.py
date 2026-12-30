"""Verify already built distributions from a clean working directory. Never upload."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import zipfile


CHECK = """
from importlib.metadata import distribution, version
from pathlib import Path
import sys

import bubbleblower
import torch
import torch_geometric
from packaging.requirements import Requirement
from torch_geometric.nn import GCNConv
from bubbleblower.ml_launch import load_default_launch_gcn

target, expected = sys.argv[1:]
if not Path(bubbleblower.__file__).resolve().is_relative_to(Path(target).resolve()):
    raise RuntimeError("an existing installation shadowed the wheel")
dist = distribution("bubbleblower")
if dist.version != expected or bubbleblower.__version__ != expected:
    raise RuntimeError("version mismatch")
requirements = {req.name: req for req in map(Requirement, dist.requires or [])}
for name in ("torch", "torch-geometric", "metametro"):
    req = requirements[name]
    if req.marker or version(name) not in req.specifier:
        raise RuntimeError(f"unmet unconditional requirement {req}")
if load_default_launch_gcn().backend != "numpy":
    raise RuntimeError("wrong default checkpoint")
out = GCNConv(2, 1)(torch.ones((2, 2)), torch.tensor([[0, 1], [1, 0]]))
if out.shape != (2, 1) or not torch.isfinite(out).all():
    raise RuntimeError("GCNConv failed")
print("GCNConv OK", torch.__version__, torch_geometric.__version__)
"""


def verify(folder: Path, expected: str) -> None:
    """Check archive contents, wheel metadata, graph inference and console scripts."""
    wheel, = folder.glob("bubbleblower-*.whl")
    source, = folder.glob("bubbleblower-*.tar.gz")
    with tarfile.open(source, "r:gz") as archive:
        root = f"bubbleblower-{expected}/"
        for name in ("VERSION", "CITATION.cff", "LICENSE", "environment.yml",
                     "docs/package.md", "docs/modes.md", "docs/publication.md"):
            archive.getmember(root + name)
        if archive.extractfile(root + "VERSION").read().decode().strip() != expected:
            raise RuntimeError("source version mismatch")
    with zipfile.ZipFile(wheel) as archive:
        if archive.testzip() is not None:
            raise RuntimeError("corrupt wheel")
        for path in archive.namelist():
            if not path.startswith(("bubbleblower/", f"bubbleblower-{expected}.dist-info/")):
                raise RuntimeError(f"unexpected wheel content {path}")
        for suffix in (".json", "_metrics.json"):
            archive.getinfo("bubbleblower/data/launch_gcn_v1" + suffix)
    with tempfile.TemporaryDirectory() as work:
        target = Path(work) / "site"
        subprocess.run([sys.executable, "-m", "pip", "install", "--no-index", "--no-deps",
                        "--target", str(target), str(wheel)], cwd=work, check=True)
        env = dict(os.environ, PYTHONPATH=str(target), PYTHONNOUSERSITE="1")
        subprocess.run([sys.executable, "-c", CHECK, str(target), expected],
                       cwd=work, env=env, check=True)
        command = target / ("Scripts/bubbleblower.exe" if os.name == "nt" else "bin/bubbleblower")
        for mode in ("greedy", "component", "balanced", "continuity", "beam", "mcmc"):
            raw = subprocess.check_output([str(command), "--out-dir", mode, "--search", mode],
                                          cwd=work, env=env, text=True)
            data = json.loads(raw)
            if data["search"] != mode or not (Path(work) / mode / "structure.json").is_file():
                raise RuntimeError(f"failed CLI mode {mode}")
            print(mode, data["status"], data["n_edits"])
    with (folder / "SHA256SUMS").open("w", encoding="utf-8", newline="\n") as out:
        for path in (source, wheel):
            out.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dist", type=Path)
    verify(parser.parse_args().dist.resolve(),
           (Path(__file__).resolve().parents[1] / "VERSION").read_text().strip())
