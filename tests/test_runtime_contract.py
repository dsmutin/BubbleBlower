"""Check that the supported environment and distribution require the same graph stack."""

from importlib.metadata import version
import tomllib

from packaging.requirements import Requirement
import pytest
import yaml

pytestmark = pytest.mark.mandatory


def test_required_runtime_contract(repo_root):
    spec = tomllib.loads((repo_root / "pyproject.toml").read_text(encoding="utf-8"))
    deps = [Requirement(line) for line in spec["project"]["dependencies"]]
    dist = {dep.name: dep for dep in deps}
    env = yaml.safe_load((repo_root / "environment.yml").read_text(encoding="utf-8"))
    pins = dict(s.split("=", 1) for s in env["dependencies"] if isinstance(s, str) and "=" in s)
    recipe = (repo_root / "recipe/meta.yaml").read_text(encoding="utf-8").split("  run:", 1)[1].split("test:", 1)[0]
    for name, conda, run in [("torch", "pytorch-cpu", "pytorch"),
                             ("torch-geometric", "pytorch_geometric", "pytorch_geometric")]:
        req = dist[name]
        assert req.marker is None and pins[conda] in req.specifier
        assert version(name) in req.specifier
        assert any(line.strip().startswith("- " + run + " ") for line in recipe.splitlines())
    assert version("metametro") in dist["metametro"].specifier
