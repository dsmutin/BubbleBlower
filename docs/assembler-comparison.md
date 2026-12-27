# Assembler Bubble Removal vs BubbleBlower Comparison (`#230`, `#231`)

Unified comparison of BubbleBlower merge/split debubbling against built-in assembler bubble removal (`metaSPAdes`, `MEGAHIT k21`, `metaFlye`) using the pinned reproducibility manifest [`examples/half/manifest.yaml`](../examples/half/manifest.yaml).

## Reproducible Command

```bash
PYTHONPATH=/workspace/bb/mm-6eebd9a/src:src \
BUBBLEBLOWER_BENCH_ROOT=/workspace/bb/mm-6eebd9a \
python examples/half/compare_assemblers.py --markdown
```

Pinned inputs in `examples/half/manifest.yaml`:
- **MetaMetro**: `v0.42.0` (`6eebd9a946c0eb9ceee84a628a07f607782ba09d`)
- **Seed**: `42`
- **Offline bench**: `bubble_strain_3_n50` (`composition` namespace)
- **External assembler commands**: recorded in `examples/half/manifest.yaml` for `metaSPAdes` (`--meta` vs `--disable-bulge-remover`), `MEGAHIT k21` (`--k-list 21 --keep-tmp-files` + `contig2fastg 21`), and `metaFlye` (`--meta --nano-raw`).

## Results on MetaMetro `v0.42.0` (`6eebd9a`)

| method | status | AMBER F1 | contig F1 | misassemblies | mismatches / 100 kbp | N50 | runtime (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BubbleBlower greedy_search | ok | 0.9583 | 0.9945 | 0 | 0.0 | 14 | 5.977 |
| BubbleBlower kmer_divergence | ok | 0.7500 | 0.9756 | 0 | 0.0 | 14 | 0.378 |
| BubbleBlower colour_topology | ok | 0.9362 | 0.9937 | 0 | 0.0 | 14 | 1.110 |
| metaSPAdes | unavailable (binary:spades.py, binary:minimap2, inputs:examples/half/work/close) | — | — | — | — | — | — |
| MEGAHIT k21 | unavailable (binary:megahit, binary:minimap2, inputs:examples/half/work/close) | — | — | — | — | — | — |
| metaFlye | unavailable (binary:flye, binary:minimap2, inputs:examples/half/work/close) | — | — | — | — | — | — |

Environment note: `minimap2`, `megahit`, `flye`, and local `examples/half/work/close` assemblies are not installed/checked into this environment (`spades.py` lives in a separate conda env, not on `PATH`). Missing baselines are reported as `unavailable` and are never mocked. Historical close-strain `metaSPAdes` / `MEGAHIT` / `metaFlye` snapshots from an earlier local run remain recorded in `examples/half/RESULTS.md` and `examples/half/data/*.json`.
