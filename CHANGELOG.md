# Release notes

## Unreleased

* Add [repeat-aware splitting](docs/repeat-aware.md) to trajectory beam and MCTS, explicit refusals, selective link copies and a one-step comparison. Existing calls keep their behaviour.
* Compare planned routes with and without sharing and replay accepted edits separately from reference scoring.

## 0.32.0

* Add optional frozen GCN move ordering to trajectory beam and MCTS, with inference and reordering counts. The default search remains unchanged.
* Add a [reference replay](docs/reference-replay.md) with separate prediction and scoring commands, matched search budgets and a check of repeated seeds.

## 0.31.0

* PyTorch and PyTorch Geometric are required for every installation. The tested CPU environment uses Python 3.12.14, PyTorch 2.13.0, PyG 2.8.0.post1 and setuptools 81.0.0. Recreate an older environment from `environment.yml`.
* The Conda environment installs the BubbleBlower CLI and a pinned editable MetaMetro checkout. Both distribution names for the graph-learning stack and the MetaMetro version are declared in Python metadata.
* The required suite now trains a PyG model, saves and reloads its JSON checkpoint and runs held-out inference. Failure to load the graph backend fails verification.
* The [mode guide](docs/modes.md) distinguishes graph search from launch classifiers, local probes and bootstrap analysis. Existing search defaults and the bundled NumPy checkpoint are unchanged.
* The [publication notes](docs/publication.md) describe evaluation scope, known limitations and the evidence required before making assembly-accuracy claims.

## Earlier research milestones

* 0.30 added length accounting and optional completion checks for partial solutions.
* 0.29 introduced private sequences of reversible edits with UCT and beam controls.
* 0.28 introduced selective sharing of links and comparisons across graph views.
* 0.25–0.27 introduced component scoring, structural checks and targeted junction probes.
