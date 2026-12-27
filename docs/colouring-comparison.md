# Input Colouring Comparison for Debubblers (`#1172`)

Analytical comparison of non-gold MetaMetro input colourings (`none`, `composition`, `decaying`, and `kraken2`) for BubbleBlower's classifier, `greedy_search` resolver, and graph debubblers (`kmer_divergence`, `colour_topology`).

Gold `taxon` is never passed as an input colouring (`load_bench_graph` raises `ContractError`).

## Reproducible Command

```bash
PYTHONPATH=/workspace/bb/mm-6eebd9a/src:src \
BUBBLEBLOWER_BENCH_ROOT=/workspace/bb/mm-6eebd9a \
python examples/benchmark/compare_colourings.py --bench bubble_strain_3_n50 --markdown
```

## Results on MetaMetro `v0.42.0` (`6eebd9a`, `bubble_strain_3_n50`)

| namespace | status | cls AMBER F1 | AUROC | res AMBER F1 | delta_score | false_pops | kmer_divergence F1 | colour_topology F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `none` | ok | 0.9583 | 0.9952 | 0.9583 | 34.01 | 0 | 0.7500 | 0.9362 |
| `composition` | ok | 0.9583 | 0.9952 | 0.9583 | 117.90 | 0 | 0.7500 | 0.9362 |
| `decaying` | ok | 0.9583 | 0.9952 | 0.9583 | 163.84 | 0 | 0.7500 | 0.9362 |
| `kraken2` | unavailable | — | — | — | — | — | — | — |

Notes on `kraken2`: `bubble_strain_3_n50` is an in-process synthetic bench whose default MetaMetro `v0.42.0` build writes `composition` and `decaying` layers, not `kraken2` (which requires a Kraken 2 database and classified read/unitig output). Missing layers are reported as `unavailable` and are never mocked.

## Default Colouring Recommendation

Default input colouring for BubbleBlower debubblers remains **`composition`**:

1. It matches the colourless baseline (`none`) on `bubble_strain_3_n50` (`AMBER F1 = 0.9583`, `AUROC = 0.9952`, `false_pops = 0`, `colour_topology F1 = 0.9362`) while providing a strong non-gold colour consistency signal (`delta_score = 117.90` vs `34.01` for `none`).
2. Unlike `decaying`, `composition` does not smear k-mer cluster colours across bubble boundaries on multi-strain graphs (earlier pre-strand-aware runs also showed `decaying` increased false pops when colours leaked across forks).
3. Unlike `kraken2`, `composition` is always built offline by `metametro benchbuild` with no external database dependency, while `kraken2` remains directly selectable via `--namespace kraken2` whenever a MetaMetro build includes that layer.
