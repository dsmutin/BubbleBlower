# metaFlye

Flye 2.9.6-b1802 assembled the `badread` 0.4.2 8× ONT reads of the ten `half_strains` genomes (`--seed 1`). `read_colour_break` (k=21, min_run=40, min_piece=80) wins misassemblies, mismatches, and duplication against those contigs. Genome fraction falls, and N50 collapses, because 4% read error splits long contigs into short pieces. Junk reads without an accession are ignored. Numbers are in `examples/half/data/flye_colour_break_metrics.json`.

| assembly | N50 | genome fraction | misassemblies | mismatches / 100 kbp | duplication |
| --- | ---: | ---: | ---: | ---: | ---: |
| metaFlye | 618961 | 0.8473 | 51 | 606.0 | 0.8599 |
| colour break | 250 | 0.5277 | 1 | 133.0 | 0.5491 |

The Flye assembly graph has 468 unitigs, 418 links, and 11 simple bubbles. `kmer_divergence` retains all 11. `colour_topology` splits 3 and retains 8. Against the polished contigs both win mismatches and duplication only. Misassemblies stay at 52 and 54 versus 51, and genome fraction is lower. That is two of the four main scores. The read-colour break is the mode that cuts the misassemblies. Numbers are in `examples/half/data/flye_debubble_metrics.json`.
