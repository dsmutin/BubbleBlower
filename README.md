# BubbleBlower🫧 <img src="BubbleBlower.png" align="right" width="150" alt="BubbleBlower logo">

[![version](https://img.shields.io/badge/dynamic/yaml?url=https%3A%2F%2Fraw.githubusercontent.com%2Fdsmutin%2FBubbleBlower%2Fmaster%2FVERSION&query=%24&label=version&color=blue)](VERSION)
[![required tests](https://img.shields.io/github/actions/workflow/status/dsmutin/BubbleBlower/required-tests.yml?branch=master&label=required%20tests)](https://github.com/dsmutin/BubbleBlower/actions/workflows/required-tests.yml)
[![full tests](https://img.shields.io/github/actions/workflow/status/dsmutin/BubbleBlower/full-tests.yml?branch=master&label=full%20tests)](https://github.com/dsmutin/BubbleBlower/actions/workflows/full-tests.yml)
[![license](https://img.shields.io/github/license/dsmutin/BubbleBlower)](LICENSE)

Iterative debubbling of a MetaMetro ToCUMG (totally coloured universal metagenomic graph).

[Reference validation](docs/reference-replay.md) compares 35 configurations against the genomes used to simulate the reads. Targeted splits frequently remove reference-supported alternatives, especially at high-degree junctions. Keep the unedited graph as a control.

[Repeat-aware splitting](docs/repeat-aware.md) can preserve several routes through one junction, copy a link to selected instances or leave the junction intact. This opt-in Python interface accepts spanning read counts. It records why it abstained.

The graph is an input. BubbleBlower adopts a ToCUMG from `cfa_to_cdbg` or `load_cdbg`, or binds a coloured graph tensor to the ToCUMG it was built from. It does not assemble unitigs, and a tensor is not turned into another graph. GFA and MEGAHIT FASTG are loaded with MetaMetro's `gfa_to_cfa` and `fastg_to_cfa`.

Strain variation and sequencing error both appear as bubbles: two or more paths between the same source and sink. Greedy and beam search keep an edit only when the colour-aware score rises. MCMC may accept a downhill move and returns the best state it visited.

[Choose a mode](docs/modes.md) · [Publication notes](docs/publication.md) · [Verify a release](docs/release.md) · [Design and contracts](MANIFEST.md) · [Wiki](https://github.com/dsmutin/BubbleBlower/wiki) · [Version](VERSION)

## How it works

1. **Load** a ToCUMG directory (`--cdbg`), or the built-in strain bubble when no graph is given. That bubble is a CFA compacted by MetaMetro.
2. **Detect** bubbles between a shared source and sink.
3. **Classify** each bubble. Two Bayesian posteriors exist: `coverage` (Poisson coverage, model `coverage-poisson-1`) and `multimodal` (coverage plus colour equality, long-read linkage, and k-mer support). They return probabilities and do not edit the graph. `choose_launch_action` turns a posterior into `merge`, `split`, or `none`.
4. **Search** reversible edits. A `merge` decision proposes a pop of the minor branch and a colour-union merge. An adjacent colour-union merge joins two unitigs and keeps both colour sets. Two bubble unitigs merge only when their sequences match. A `split` decision tries each shared end in [order of simplicity](MANIFEST.md#the-simplest-split). Each layer follows its [MetaMetro colour contract](MANIFEST.md#colour-contracts). A `none` decision proposes no edit. Search can also cut one link with `cut_link` when the link colour is unsupported in the `sample` or `accession` namespace and its coverage is below 0.05 of the lower endpoint coverage. A cut leaves both unitig colour sets unchanged. Greedy and beam search keep an edit only when the global score rises. MCMC may accept a downhill move and returns the best state. Same-colour unitig merging lives separately in `debubblers.compact_same_colour` via `edits.merge_adjacent`.
5. **Write** the resolved ToCUMG, `bubble_results.tsv`, `edit_history.tsv` and `state_scores.tsv`. See `structure.json` for whole components and `contig_paths.tsv` for oriented walks, circles and singletons.

Graph-only modes `kmer_divergence` and `colour_topology` are fixed thresholds on sequence and colour. They label a simple bubble as error, variation, or multi, then pop, retain, or split. They are not a trained model.

[Component search](docs/component-search.md) ranks moves locally and checks them globally. The experimental `balanced` mode screens for fragmentation. [`continuity`](docs/continuity.md) ranks surviving edits by unresolved paths and can accept a split and an adjacent merge together. The [edit-order audit](docs/edit-order.md) replays alternative first moves and explains when a split stops improving the global score. Start with `python -m bubbleblower.order_audit bubble_strain_3_n50 --layer composition --trace-splits`.

[Junction search](docs/junction-search.md) compares several ways to route links through a high-degree node. The research scripts include a two-step search, a check against another k from the same assembly run and an exploratory one-step policy. Run `python scripts/compare_junction_search.py --help` for the separate GFA probe.

[Selective copying and MCTS](docs/multik-search.md) compares coverage-only routing with guidance from two additional k values. It includes a reversible graph replay, the cost of copying links and results for five archived MetaMetro communities.

[Search over edit sequences](docs/sequence-search.md) compares beam and Monte Carlo tree search on the same local moves. A private sequence can pass through a lower score before a later split, pop or adjacent merge makes the whole path acceptable.

[Length-aware rewards](docs/trajectory-reward.md) track how much original sequence reaches complete lines and circles, disappears or survives in extra copies. The opt-in search can also use soft observations from an earlier graph.

## What the implementation is expected to do

The implemented launch criterion is `choose_launch_action`. A `merge` decision can pop a branch or merge two unitigs and union their colours. Two bubble unitigs merge only when their sequences match. Automatic splits copy categorical and discrete labels and apportion proportional weights by link coverage. The low-level API also accepts explicit masks or weights in `[0, 1]`. An ML launch criterion (`bubbleblower.ml_launch.classify_bubbles_gcn`, `mode='gcn'` / `'gcn_numpy'` / `'gcn_pyg'` in `search`) applies a trained GCN with frozen weights to a target-leak-free CGT (`X_node`, `X_edge`, and colour channels exclude the ground-truth namespaces `taxon`, `truth`, `gold`, `target`, `expected_action`, `ground_truth`, `reference`, `genome_label`, `species`, `taxid`, and any caller `gold_namespaces`). The NumPy model is one sparse graph aggregation (self, outgoing and incoming neighbours, and incident `X_edge`) plus a linear softmax head over `none`, `merge`, and `split`; a PyG model uses two `GCNConv` layers and needs `torch` and `torch_geometric`. Inference never trains and never reads `cgt.node_labels`. The pretrained checkpoint is `src/bubbleblower/data/launch_gcn_v1.json`. `python -m bubbleblower.train_ml_launch` (or `python scripts/train_launch_gcn.py`) retrains it on seeded synthetic bubble graphs (`generate_bubble_benchmark`, train seeds 100-111, held-out seeds 900-905, split by graph) with offline labels from the generator ground truth, and writes the checkpoint and `src/bubbleblower/data/launch_gcn_v1_metrics.json`; the same seed reproduces both files byte for byte.

Debubbling with those edits is to be compared with the assembler's own bubble removal on AMBER F1, contig F1, misassemblies, mismatches, N50, and runtime, from pinned inputs. That comparison is not in the tree. The synthetic benchmark (`examples/benchmark/run.py`, seed 42) scores AMBER F1 on 50 fixture bubbles. Its colours are labels on the CFA, not taxids assigned before read simulation. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Install

Run these commands from the repository root. The supported Conda environment includes the CLI, CPU PyTorch and PyTorch Geometric. Recreate an older environment to pick up the required packages.

```bash
conda env create -f environment.yml
conda activate bubbleblower
python -m pip check
bubbleblower --version
```

`environment.yml` installs BubbleBlower in editable mode and installs MetaMetro (required at runtime, not on PyPI) from the pinned commit `6eebd9a` (v0.42.0). `bubbleblower --version` works without MetaMetro. Resolving a graph, the default demo, and bootstrap need MetaMetro installed.

Optional external tools live in [`environment-optional.yml`](environment-optional.yml) (`conda env update -n bubbleblower -f environment-optional.yml`): `minimap2` is needed for `examples/half` (from `PATH` or `MINIMAP2`) and `bubbleblower.assembly_metrics` (from `PATH` or its `minimap2` argument), and `ffmpeg` is needed for MP4 resolution videos (`animate_states` still writes GIF without it).

## Usage

```bash
bubbleblower --version
bubbleblower
bubbleblower --cdbg path/to/cdbg --out-dir out --search greedy
bubbleblower --cdbg path/to/cdbg --out-dir out --bootstrap 20 --bootstrap-axes reads --bootstrap-seed 42
bubbleblower -o result.json
```

With no graph, `bubbleblower` classifies the built-in strain bubble and prints JSON (`status`, `ok`, `decision`). `--search` is `greedy` (default), `component`, `balanced`, `continuity`, `beam`, or `mcmc`; `none` is a deprecated alias for `greedy`. With `--cdbg`, pass either a CDBG directory holding `node_coverage.tsv` (`unitig_id`, `coverage`) and `link_coverage.tsv` (`link_id`, `coverage`), or a MetaMetro bench directory (or its `cdbg/` beside a sibling `../cfa/`) so coverage is adopted from the CFA. Otherwise the CLI stops with a `ValueError` naming the missing table.

### Bootstrap confidence (`--bootstrap B`)

Pass `--bootstrap B` to run `B` independent debubbling replicates with resampling along `--bootstrap-axes` (`seed` for `--search mcmc`, `namespaces`, `reads`, or comma-separated combinations), `--bootstrap-seed`, and `--bootstrap-workers`. Outputs land in `<out-dir>/bootstrap/`:

- `edit_confidence.tsv` (`bubble_id`, `edit_type`, `target_signature`, `count`, `replicates`, `confidence`). A debranch row stores the sequence-derived junction key in both `bubble_id` and `target_signature`.
- `link_confidence.tsv` (`link_key`, `count`, `replicates`, `confidence`)
- `contig_confidence.tsv` (`contig_hash`, `length`, `count`, `replicates`, `confidence`)
- `manifest.yaml` (replicates, axes, seeds, `colourings_used` referencing `CAM1-110`, and package versions)

All keys are derived from sequences (bubble signatures, canonical junction `(k+1)`-mers, and canonical contig SHA-256 hashes), never per-run unitig or link ids. A retained link uses the endpoint-hash pair when its stored overlap, or the overlap inferred from graph `k`, does not match its endpoint sequences. Keys from earlier runs can differ for those links.

```bash
python examples/toy/run.py
python examples/benchmark/run.py
python examples/error/run.py
python examples/reads/run.py
python examples/half/run.py
```

`examples/half/run.py` is not run in CI. It needs local `half_strains` reads, graph, contigs and references under `examples/half/work/close/`, plus minimap2 from `MINIMAP2` or `PATH`; without them it lists what is missing and exits 2.

`examples/benchmark/run.py --namespace <name>` picks the MetaMetro colouring namespace (default `composition`; `none` drops every colour layer). The name is written to `metrics.json`. A namespace missing from the build, and gold `taxon`, raise `ContractError`; the runner prints one line to stderr, writes no `metrics.json`, and exits 2. A failed quality gate exits 1.

## Tests

Required tests run on every push and every pull request.

```bash
pytest -m mandatory    # every commit
pytest                 # mandatory and optional
```

Optional tests and the examples run in `full-tests.yml` on a published release or a manual dispatch.

## License

MIT. See [CONTRIBUTING.md](CONTRIBUTING.md).
