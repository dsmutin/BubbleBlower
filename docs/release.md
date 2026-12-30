# Preparing a release

Use a clean checkout of the intended revision. `VERSION` is the only version source. Prepare an immutable source snapshot, wheel, source distribution, checksums, test output and a record of package versions. The commands below perform local preparation only.

## 1. Verify the supported installation

```sh
conda env create -f environment.yml
conda activate bubbleblower
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m pip check
bubbleblower --version
bubbleblower
pytest -m mandatory --tb=short
pytest -rs --tb=short
```

Use the repository root as the working directory. The environment installs this checkout and the exact editable MetaMetro source. The CPU PyG test must run, including training, JSON round-trip and held-out evaluation. A missing PyG stack is a test failure. Report skipped tests and their reasons. The local held-out graph integration test requires `BUBBLEBLOWER_TOCUMG`. For full example coverage see the [full workflow](../.github/workflows/full-tests.yml).

## 2. Build from the same commit

Run the following on Linux with a fresh output directory. Keeping packaging utilities separate prevents changes to the tested runtime.

```sh
set -eu
OUT=$(mktemp -d)
export OUT
git rev-parse HEAD > "$OUT/COMMIT"
git archive --format=tar.gz --prefix=BubbleBlower/ HEAD > "$OUT/source.tar.gz"
conda list --explicit > "$OUT/conda-linux-64.txt"
conda create -y -n bubbleblower-build --override-channels -c conda-forge python=3.12.14 setuptools=81.0.0 pip wheel
conda run -n bubbleblower-build python -m pip install build==1.6.1 twine==7.0.0
conda run -n bubbleblower-build python -m build --no-isolation --outdir "$OUT/dist"
conda run -n bubbleblower-build python -m twine check --strict "$OUT"/dist/*.whl "$OUT"/dist/*.tar.gz
python scripts/verify_release.py "$OUT/dist"
(cd "$OUT/dist" && sha256sum -c SHA256SUMS)
```

The build frontend builds the wheel from the source distribution. The verifier installs that wheel into a temporary directory with package indexes disabled, checks its metadata and bundled weights, executes a CPU `GCNConv` operation and runs the six CLI searches on the built-in graph. It expects the supported runtime environment to supply the dependencies. Use the full Git archive for tests and repository examples. The smaller Python sdist contains runtime sources, documentation and research scripts.

## 3. Decide what can be published

* **Source and release assets.** Review [release notes](../CHANGELOG.md), [citation metadata](../CITATION.cff), [mode documentation](modes.md) and [scientific limitations](publication.md). Verify checksums and test summaries against the chosen commit. Confirm that the release archive excludes private data, workspace paths, credentials and unrelated files.
* **Package indexes.** The current MetaMetro dependency is supplied by an editable checkout at the pinned SHA. Before describing a standalone index installation, provide a compatible installable MetaMetro distribution with version metadata and retest dependency resolution without an existing checkout. The Conda recipe also assumes MetaMetro is provisioned separately. A verified wheel does not establish standalone installation.
* **Research supplement.** Record the model and its training command, original cohort, paired denominators and missing reference observations. Keep generated checkpoints outside the source tree. Cite the stable release identifier once assigned. Confirm authorship and archive permissions before submission.

Creating a public tag, publishing a GitHub Release, uploading a package and submitting a manuscript are separate publication actions.
