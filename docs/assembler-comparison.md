# Assembler Bubble Removal vs BubbleBlower Comparison (`#230`, `#231`)

Reproducibility manifest and comparison runner for BubbleBlower merge/split debubbling and built-in assembler bubble removal (`metaSPAdes`, `MEGAHIT k21`, `metaFlye`) using [`examples/half/manifest.yaml`](../examples/half/manifest.yaml).

- **`#231` (reproducibility manifest & runner):** complete — pinned MetaMetro commit, explicit `seed: 42` applied to Python and NumPy RNGs, recorded external assembler commands (executable via `--run-external` once binaries and inputs are present), and bit-for-bit identical quality metrics across repeat runs (excluding wall-clock `runtime_s`).
- **`#230` (like-for-like comparison table against external assemblers):** remains **open** in this environment because `megahit`, `flye`, `minimap2`, and local `examples/half/work/close` reads/assemblies are absent (`spades.py` lives in a separate conda env, not on `PATH`). Missing baselines are reported honestly as `unavailable` and are never mocked.

## Reproducible Command

```bash
PYTHONPATH=<METAMETRO_ROOT>/src:src \
BUBBLEBLOWER_BENCH_ROOT=<METAMETRO_ROOT> \
python examples/half/compare_assemblers.py --markdown
```

Add `--run-external` in an environment where `spades.py`, `megahit`, `flye`, `minimap2`, and `examples/half/work/close` are present to execute the manifest commands and score them with `quast_like`.

Pinned inputs in `examples/half/manifest.yaml`:
- **MetaMetro**: `v0.42.0` (`6eebd9a946c0eb9ceee84a628a07f607782ba09d`)
- **Seed**: `42` (applied before each runner invocation)
- **Offline bench**: `bubble_strain_3_n50` (`composition` namespace)
- **External assembler commands**: recorded in `examples/half/manifest.yaml` for `metaSPAdes` (`--meta` vs `--disable-bulge-remover`), `MEGAHIT k21` (`--k-list 21 --keep-tmp-files` + `contig2fastg 21`), and `metaFlye` (`--meta --nano-raw`).

## Results on MetaMetro `v0.42.0` (`6eebd9a`)

Quality metrics (`AMBER F1`, `contig F1`, `misassemblies`, `mismatches / 100 kbp`, `N50`) are computed from the emitted sequences against the bench references and are deterministic across repeat runs; `runtime (s)` is wall-clock time and varies slightly between runs.

| method | bench | status | AMBER F1 | contig F1 | misassemblies | mismatches / 100 kbp | N50 | runtime (s) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BubbleBlower greedy_search | `bubble_strain_3_n50` | ok | 0.9583 | 0.9945 | 0 | 0.0 | 14 | 6.076 |
| BubbleBlower kmer_divergence | `bubble_strain_3_n50` | ok | 0.7500 | 0.9756 | 0 | 0.0 | 14 | 0.379 |
| BubbleBlower colour_topology | `bubble_strain_3_n50` | ok | 0.9362 | 0.9937 | 0 | 0.0 | 14 | 1.163 |
| metaSPAdes | `3domain_genus_75_half` | unavailable (binary:spades.py, binary:minimap2, inputs:examples/half/work/close) | — | — | — | — | — | — |
| MEGAHIT k21 | `3domain_genus_75_half` | unavailable (binary:megahit, binary:minimap2, inputs:examples/half/work/close) | — | — | — | — | — | — |
| metaFlye | `3domain_genus_75_half` | unavailable (binary:flye, binary:minimap2, inputs:examples/half/work/close) | — | — | — | — | — | — |

Historical close-strain `metaSPAdes` / `MEGAHIT` / `metaFlye` snapshots from an earlier local run remain recorded in `examples/half/RESULTS.md` and `examples/half/data/*.json`.
