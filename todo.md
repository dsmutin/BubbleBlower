# bubbleblower features

Check a box only after mandatory tests pass. This is the implementation contract.

## Installation and release verification

- [x] Protect observed and low-depth crossings, route selected link copies, allow abstention and compare the resulting plans with reference paths (VERSION 0.33.0)

- [x] Compare fixed, global and targeted searches with simulator references, frozen PyG ordering, seed repeats and per-site budget matching (VERSION 0.32.0)

- [x] Require PyTorch and PyG on CPU, test the PyG checkpoint round trip, document task-specific modes and verify release distributions (VERSION 0.31.0)

## Graph source

- [x] Edit a MetaMetro ToCUMG (`cfa_to_cdbg` / `load_cdbg`). Do not assemble unitigs in BubbleBlower (VERSION 0.9.0)
- [x] A CGT is a view of that ToCUMG (`from_cgt`, `as_cgt`). It is not a second graph
- [x] GFA and MEGAHIT FASTG enter through MetaMetro `gfa_to_cfa` and `fastg_to_cfa`
- [x] Read colouring is MetaMetro `colour_by_read_accessions`; examples select ToCUMG namespaces

## Edits and launch criteria

- [x] Animate each resolution state on a pinned Fruchterman–Reingold layout (VERSION 0.10.2)
- [x] On each iteration, either merge two nodes that sit in one bubble or next to each other, unioning their colours, or split one node. Adjacent merges use `merge_adjacent(..., union_colours=True)`. Two bubble unitigs merge with `merge_instances` when their sequences match. (VERSION 0.17.8)
- [x] Cut one unsupported low-coverage link with `cut_link` (`edit_type` `debranch`). Search proposes the cut even when no bubble is present. The cut penalty and the per-run limit are recorded with the result. (VERSION 0.17.14)
- [x] Apply MetaMetro namespace policies to automatic splits and merges. Preserve CFA observations, runtime weights and inverse data. Keep explicit masks and gradual assignments in `split_instance` (VERSION 0.23.0)
- [x] Rank split ends by copied links, group count, ambiguous endpoint labels and flow mismatch. Record the priority and test alternative edit orders (VERSION 0.23.0)
- [x] Replay eligible and blocked first moves separately, trace split gains and compare anchored topology and evidence. See [edit order](docs/edit-order.md) for the 50-bubble and nested examples (VERSION 0.24.0)
- [x] Add component ranking with a global acceptance check and compare 32 registered settings plus an archived graph (VERSION 0.25.0)
- [x] Count physical branches, open ends, isolates and complete lines and circles. Export oriented walks and consume circular closure once (VERSION 0.25.0)
- [x] Add opt-in fragmentation checks and match both ends of a repeat by a selected colour namespace (VERSION 0.25.0)
- [x] Rank by unresolved walks and physical branching with local and global score checks. Preview reversible split and adjacent merge transactions in [continuity search](docs/continuity.md) (VERSION 0.26.0)
- [x] Compare bounded two-sided route assignments with exhaustive search and check candidate paths across two assembly stages. Probe two edits at a named junction and evaluate a one-step ranking policy offline (VERSION 0.27.0)
- [x] Route selected links to subsets of split copies and compare beam and UCT with multi-k witnesses and reversible component replay (VERSION 0.28.0)
- [x] Compare multi-edit UCT with matched beam and monotone controls at high-degree junctions. Preserve ordered ancestry for crossing checks after adjacent merges (VERSION 0.29.0)
- [x] Account for original length in completed components, deletion, excess copies and optional multi-k losses. Test a separate completion rule on four- and six-step trajectories (VERSION 0.30.0)
- [ ] Evaluate selective link sharing and abstention on junctions with independent positive and negative evidence.
- [ ] Evaluate paired routing and competing merge proposals with independent junction truth. Separate copied labels from independent support.
- [ ] Bin contigs and isolated sequences by selected observed layers with pre-split ancestry, an unassigned state and held-out evaluation.
- [ ] Measure how often alternate first moves change the selected result in held-out communities with overlapping bubbles and adjacent merges.
- [x] A launch criterion chooses merge versus split. `choose_launch_action` returns `merge`, `split`, or `none` for one bubble. A `merge` launch proposes a pop and colour-union merges. A `split` launch proposes splits and, in `continuity` only, their newly enabled adjacent joins. A `none` launch proposes no edit. Automatic splits follow the per-layer policy. Bayesian posteriors `coverage` and `multimodal` feed that decision. They are not a trained model
- [x] An ML launch criterion on a CGT (NumPy GCN or PyG GCN from MetaMetro): a trained GCN with saved weights (`src/bubbleblower/data/launch_gcn_v1.json`) is called from `search` (`mode='gcn'` / `'gcn_numpy'` / `'gcn_pyg'`) as a frozen forward pass, without target-taxon leakage into `X_node`/`X_edge`/colour channels. `python -m bubbleblower.train_ml_launch` reproduces the checkpoint and the train/held-out metrics in `launch_gcn_v1_metrics.json` (#287, VERSION 0.18.0, 0.18.1)
- [ ] Train debubblers on MetaMetro benches and check them on initial MEGAHIT graphs (k21 FASTG plus bubble_seq.fa) from half_strains, low75, low75half, high100, heldout_genera. Uses the ML launch criterion above
- [ ] Cap debubbler edits at the first-pass decision count in the library. Today the cap lives only in `examples/half/score_*`; the library default is `max(8, 3 × bubbles)` (`debubblers.py`)

## Environment and CLI

- [x] Install MetaMetro 0.17.1 in the GitHub conda env (VERSION 0.10.3)
- [x] Score toy, error, and benchmark benches on the taxon layer (VERSION 0.10.4)
- [x] CLI `--search` defaults to `greedy`; `none` is a deprecated alias (VERSION 0.10.5)
- [x] Restore the MEGAHIT training and edit-cap items, and move environment items out of edits (VERSION 0.10.6)
- [x] Remove the `baseline` module; the no-graph CLI path is `pipeline.run_demo` (VERSION 0.10.7)
- [x] `state_scores.tsv` reports `n_forks`, detected `n_bubbles`, and `colour_score` separately (VERSION 0.11.0)
- [x] Example outputs under `examples/{toy,error,reads,benchmark}/data` are untracked and ignored; `examples/half/data` metrics JSONs stay until the #231 manifest (VERSION 0.11.1)
- [x] `ensure_bench` and `load_bench_graph` take `root=` or `$BUBBLEBLOWER_BENCH_ROOT` for the bench directory (#1165, VERSION 0.12.0)
- [x] Pin MetaMetro 0.20.1 (19a3edb) in environment.yml, CI, and the examples rule (#1169, VERSION 0.12.1)
- [x] Pin MetaMetro 0.20.2 (97fd453) (#1169, VERSION 0.12.2)
- [x] Examples read the `composition` colouring, never gold `taxon`; `load_bench_graph` raises on a missing namespace; benchmark gates AMBER F1, AUROC, and delta_score, not false_pops (#1169, VERSION 0.13.0)
- [x] Pin MetaMetro 0.21.0 (4ed0762) (VERSION 0.13.1)
- [x] `examples/benchmark/run.py --namespace` (#1179, VERSION 0.14.0)
- [x] Examples rule loads `composition`, not gold `taxon` (#1182, VERSION 0.14.1)
- [x] Pin MetaMetro 0.22.1 (fdd0519) (VERSION 0.14.2)
- [x] Strand-aware `detect_bubbles`: oriented unitigs, one bubble per strand pair; phage_10 ids match gold 94/94 (#1190, VERSION 0.15.0)
- [x] Colourless baseline: `--namespace none` / `namespaces=()` drops every colour layer (#1172 stage 1, VERSION 0.15.1)
- [x] `.cursor/rules/` mirrors `agents/rules/` byte for byte; mandatory test `test_rules_mirror.py` (#1191, VERSION 0.15.2)
- [x] Pin MetaMetro 0.24.0 (f268a53); the #1190 parity test runs on the pin (#1206, VERSION 0.15.3)
- [x] Links without coverage (MEGAHIT builds) get the `split` share of source coverage in `load_bench_graph`; a fork sums to the source (#1202, VERSION 0.15.4)
- [x] `pop_branch` removes each branch link with its reverse-complement twin; no dangling link on double-stranded graphs (#1203, VERSION 0.15.5)
- [x] Strand fixture with source and sink on different strands; parity test checks ids and both ends against MetaMetro `strand_bubbles` (#1190 review, VERSION 0.15.6)
- [x] `tests/test_bench_input.py` is mandatory; the colourless test also checks link, internal-edge, and mapping colours (#1172 stage 1 review, VERSION 0.15.7)
- [x] `ensure_bench` rejects a reused build without `gold_namespaces`, or a default build whose identity differs from `canonical_identity` (#1209, VERSION 0.15.8)
- [x] `render_roxel.py` colours edges by gold road `type` from `load_bench_gold` through `animate_states(edge_labels=...)`, display only (#1210, VERSION 0.15.9)
- [x] `split_link_coverage` gives a link and its reverse-complement twin the same share (#1213, VERSION 0.15.10)
- [x] Score, features, and search are strand-aware (#1205, VERSION 0.16.0)
- [x] `adopt_cfa` uses one link-coverage policy; the CLI reports missing coverage as an error (#1214, VERSION 0.16.1)
- [x] Orientation validation, tests, and the `render_roxel` legend hardened (#1215, VERSION 0.16.2)
- [x] Pin MetaMetro 0.25.20 (d880e87) (VERSION 0.16.3)
- [x] `load_bench_graph` guards gold `taxon`; runners exit 2 on `ContractError` and 1 on a failed gate (#1200, VERSION 0.16.4)
- [x] Mandatory tests for `examples/benchmark/run.py --namespace` (#1199, VERSION 0.16.5)
- [x] Synthetic colour namespace renamed `taxon` to `sample` (#1192, VERSION 0.16.6)
- [x] `full-tests.yml` and CONTRIBUTING.md pin MetaMetro 0.25.20 (VERSION 0.16.7)
- [x] A non-editable install reports its version from package metadata; runtime dependencies are declared in `pyproject.toml` and the conda recipe; mandatory test `test_install.py` (#1273, VERSION 0.16.8)
- [x] Toy README describes the actual output (`status=resolved`, `decision=strain`) (#1273, VERSION 0.16.9)
- [x] `examples/half` has no machine paths; minimap2 comes from `MINIMAP2` or `PATH` (#1273, VERSION 0.16.10)
- [x] todo.md, README, and wiki brought up to date with 0.16.x (#1273, VERSION 0.16.11)

## Benchmarks

- [ ] Debubbling with those two edits is compared with the assembler's own bubble removal
- [ ] The comparison reports AMBER F1, contig F1, misassemblies, mismatches, N50, and runtime against `metaSPAdes`, `MEGAHIT k21`, and `metaFlye` on a shared bench (metric helpers and runner in `assembly_metrics.py` and `examples/half/compare_assemblers.py`; #230 remains open until `spades.py`/`megahit`/`flye`/`minimap2` and `examples/half/work/close` are available)
- [x] That comparison is reproducible from pinned inputs, a seed, and recorded commands (`examples/half/manifest.yaml`, `examples/half/compare_assemblers.py`; #231, VERSION 0.22.0)
- [ ] Benchmark colours use the taxid assigned to each read before the metagenome was generated (strict reader and `--require-read-taxids` guard implemented in `bench_input.py`, `examples/reads/run.py`, and `examples/benchmark/run.py`; #277/#226 remain open until a MetaMetro bubble bench ships `ground_truth/read_to_genome.tsv`). See CONTRIBUTING.md

## Already checked, and still true

- [x] CLI resolves the strain bubble (`status=resolved`)
- [x] Detect, classify, reversible edits, greedy search
- [x] Beam search and MCMC
- [x] Read-level example adopts the MetaMetro ToCUMG (`examples/reads/run.py`). That graph has no simple bubble
- [x] Contract tables: `bubble_results.tsv`, `edit_history.tsv`, `state_scores.tsv`
- [x] Colour-aware score
- [x] AMBER F1 on the synthetic 50-bubble graph (seed 42). Those colours are fixture labels, not pre-generation taxids
- [x] Graph-only debubblers `kmer_divergence` and `colour_topology`
- [x] Adjacent same-colour merge (equal colours; not a union of different colours)
- [x] In-place adjacent merge
- [x] Orientation-aware contig walk
- [x] Reverting a duplication restores the CFA mapping colours saved before the edit (VERSION 0.17.19)
- [ ] Beat metaSPAdes, MEGAHIT k21 bubble removal, and metaFlye on the majority of main scores

## Not in the code

These are absent. Do not treat the lines above as done.

- `merge_adjacent` still requires equal colours unless `union_colours=True`. `compact_same_colour` keeps the equal-colour rule.
- Two bubble unitigs merge only when their sequences match. Different branch sequences are not concatenated.
- CDBG export does not persist runtime policy overrides or per-unitig weights. Reapply overrides in `graph.colour_policies` on reload.
- The launch action `merge` proposes a pop and a colour-union merge. `kmer_divergence` and `colour_topology` are fixed thresholds.
- No comparison of those two edits with assembler bubble removal on AMBER F1, contig F1, misassemblies, mismatches, N50, and runtime, and no pinned reproducible run of that comparison.
- `examples/reads/run.py` adopts the MetaMetro ToCUMG. That graph has no simple bubble.
- [x] Pin MetaMetro 0.30.8 (1c78ec9) (VERSION 0.16.24)
- [x] Route accepted edits (`pop_branch`, `cut_link`, `merge_adjacent`, `merge_instances`, `split_unitig_boundary`, `split_instance`) through MetaMetro `EditProposal` (#299) (VERSION 0.20.0). Note: MetaMetro 0.37.0 has no `duplicate_unitig` operation, so `duplicate_instance` and repeat-copy allocation inside `split_instance` still allocate cloned unitig records before `apply_edit_proposal`, and `split_instance` restores original `link_id`s after `apply_edit_proposal` to preserve `read_support` and carried CFA edge annotations (so `metametro.validate_edit_application` holds on the raw `apply_edit_proposal` output before `link_id` restoration).
- [x] Update MetaMetro pin to v0.39.0 (c88384e), align rules/docs, and add pin consistency test (#1378) (VERSION 0.20.1)
- [x] Update MetaMetro pin to v0.42.0 (6eebd9a) (VERSION 0.20.2)
- [x] Analytical comparison of input colourings (`none`, `composition`, `decaying`, `kraken2`) for debubblers in `examples/benchmark/compare_colourings.py` and `docs/colouring-comparison.md` (#1172, VERSION 0.21.0)
