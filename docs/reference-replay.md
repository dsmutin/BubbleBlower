# Which edits preserve reference paths?

We froze graph predictions before looking up sequence matches in the genomes supplied to the simulator. The strongest result is a failure of the current objective. On 50 archived sites, trajectory MCTS with PyG reduced branch excess by 266 across restarts but discarded 163 of 298 supported input contexts. It removed only 70 of 126 unsupported contexts. This experiment provides no reason to replace the default search.

## Inputs and split

* **Community archives.** Reuse the [five archived MEGAHIT runs and aliases](junction-search.md#five-paired-megahit-inputs) and [the site selection](sequence-search.md#paired-replay). The k=21 FASTG files match the stored SHA-256 digests. The five abundance tables match the corresponding MetaMetro tables byte for byte. The simulator commands point to the five reference directories. Their inventories match the 10, 20, 75, 38 and 100 positive-abundance inputs in half_strains, heldout_genera, low75, low75half and high100. These are counts per mixture and include shared genomes. No reference taxonomy, read of origin, predicted route at a later k or alignment enters the search. Only IDs and degrees from the archived profiles select sites.
* **Phage panel.** Use the separate archived MetaMetro phage_x10 coloured CFA. The only namespace is observed sample. Reference records come from the five original T-phage FASTA files. The largest connected component has 394 unitigs and 92 detected bubbles. Take all eligible sites of degree at least five and the first four degree-four IDs in lexical order per eligible component. This gives 11 sites in six components. Other components are outside this panel.
* **Selection limits.** The five archives supply 20 degree-five sites and all 30 degree-six to degree-eight sites in eligible components at most 500 nodes. Eighty larger high-degree cases are excluded. The 50 restarts involve 41 distinct components. These archives were previously studied. The source of labels is independent of the search, while the inputs are familiar. All data come from simulated reads.

## Endpoints

At every focus take its original sequence and one additional base on each side. Enumerate all 16 possible pairs of flanking bases. Collapse reverse complements and compare exact strings against the original FASTA records, keeping records separate. Score all reference contexts, including those absent from the parent graph. For every endpoint, find the centre on either strand, including inside merged unitigs. At a boundary, orient the adjacent unitig, verify the overlap and take its first base beyond that overlap. Count each distinct spelling once per focus. The same spelling can occur at multiple loci. This measures local compatibility with the source genomes. It cannot certify which copy or genome supplied a path.

Micro-F1 is twice the number of matched contexts divided by the combined numbers of predicted and reference contexts across sites. The initial archive graphs offer 424 contexts. Of these, 298 match references and 126 have no exact match. An additional 93 reference contexts are missing initially. At 49 of 50 sites the centre occurs more than once. At 15 sites every input option matches. This includes 13 of 30 high-degree sites. Unresolved alternatives can be biologically justified.

As a second outcome, spell the unambiguous walks and compare **sets of canonical 51-mers** with the corresponding parent. Count gained and lost words with and without exact reference matches. The metric excludes words spanning the closure of a linearised circle. It misses multiplicity and long-range phasing. Report these deltas once per whole-component run, or once per individual restart for targeted methods. Summing restarts never gives an assembled genome. The two kinds of totals have different denominators.

## Search controls

Use MetaMetro 0.42.0 and the frozen PyG checkpoint described in [the training notes](publication.md), SHA-256 `84c1dbf6dd40190b8aa57bd61b9f6783be35b7c204eb99f60c94e96e4354ed09`. Fit no weights on these data. Compare 35 configurations per focus.

1. Retain the graph or run colour_pop, colour_topology and kmer_divergence with their own stopping rules.
2. Run greedy, component, balanced, continuity, beam and MCMC once per component with each of coverage, multimodal, NumPy GCN and PyG GCN. Limit these to three outer iterations or proposals, disable debranching and wall-time stops, use beam width four and take the returned best graph. This is a short comparison. Global and component scores see one component.
3. At each focus separately, compare exclusive, shared and MCTS routing in the two-step junction probe. Routing MCTS assigns links inside the first split.
4. Compare trajectory beam and MCTS on the same split, pop and adjacent join proposals, both with and without PyG. Use the [length objective with the completion exception](trajectory-reward.md), no crossing guides, width four, depth six, at most 48 attempts including invalid moves and an instance cap of 524. Allow uncoloured joins on uncoloured inputs only. Temporary losses are legal. The launch model can reorder moves using the split probability minus the merge probability, averaged over bubbles sharing an end. A pop uses the opposite margin for its bubble, following the collapse convention of the main search. Adjacent joins are neutral. There is no learned score for individual link assignments. The list is stably sorted, with identical moves and endpoint gates. The primary seed is 42.

## Results for the five archives

| Policy | TP | FP | FN | Precision | Recall | Micro-F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Retain, three fixed heuristics | 298 | 126 | 93 | .703 | .762 | .731 |
| All six global searches, coverage or PyG | 298 | 126 | 93 | .703 | .762 | .731 |
| Greedy, component, balanced, continuity, global beam with multimodal or NumPy | 298 | 124 | 93 | .706 | .762 | .733 |
| MCMC with multimodal or NumPy | 297 | 123 | 94 | .707 | .760 | .732 |
| Exclusive or MCTS routing | 138 | 65 | 253 | .680 | .353 | .465 |
| Shared routing | 137 | 66 | 254 | .675 | .350 | .461 |
| Trajectory beam with or without PyG | 132 | 57 | 259 | .698 | .338 | .455 |
| Trajectory MCTS | 134 | 57 | 257 | .702 | .343 | .460 |
| Trajectory MCTS with PyG | 135 | 56 | 256 | .707 | .345 | .464 |

The initial launch audit found 24 bubbles in 14 of 41 components. Both coverage and PyG selected none for all 24. Multimodal selected 22 collapses and NumPy selected 24. The five deterministic searches with those last two classifiers changed four components. Despite their small F1 gain they lost 53 reference-matching 51-mers and gained 37. The uncoloured archive offers little evidence about colour-driven rules.

Trajectory beam and MCTS each changed 46 of 50 sites. PyG inference ran at 10 beam sites and 11 MCTS sites. It reordered proposals at 10 sites for each algorithm. The chosen graph changed at zero beam sites and six MCTS sites. Of those six, one improved site-level F1 and one worsened it. Compared with retaining the graph, MCTS with PyG improved seven sites, tied four and worsened 39.

| Archive run | Attempts per policy | F1 without PyG | F1 with PyG | Supported / absent new 51-mers without PyG | With PyG |
| --- | ---: | ---: | ---: | ---: | ---: |
| Beam | 1,769 | .4552 | .4552 | 718 / 597 | 718 / 597 |
| MCTS seed 42 | 1,907 | .4605 | .4639 | 1,170 / 719 | 1,213 / 668 |
| MCTS seed 17 | 1,907 | .4682 | .4674 | 1,161 / 745 | 1,185 / 792 |
| MCTS seed 89 | 1,907 | .4785 | .4759 | 1,164 / 737 | 1,152 / 814 |
| MCTS seed 42 capped per site at actual beam attempts | 1,769 | .4639 | .4674 | 1,207 / 682 | 1,215 / 596 |

The additional seeds and matched caps are sensitivity checks. The sign of the PyG difference changes across seeds. New supported words indicate that some joins agree with local reference sequence. New unmatched words can reflect sequence errors or incorrect joins. The observed gains do not justify a general accuracy claim.

### Degree six to eight

The 30 hard sites had 308 reference contexts. The starting graphs represented 239. Beam kept 98 with or without PyG, MCTS kept 97 and MCTS with PyG kept 99. Corresponding F1 values were .781 for retain, .452 for beam, .446 for MCTS and .455 for MCTS with PyG. The matched caps left these counts unchanged. At heldout_genera n102429 all eight starting contexts matched. Each trajectory method kept four of eight. Precision alone would report a perfect result there.

### Phages

The untouched graph had 24 supported and 26 unsupported contexts, giving F1 .649. Global methods did not change these focal counts in three iterations. Some made changes elsewhere. For example, global beam with multimodal evidence gained 98 reference-matching 51-mers and zero unmatched words. The PyG classifier abstained on all 92 initial bubbles in the largest component.

Trajectory beam scored .560 with or without PyG. At seed 42 MCTS scored .440 in both conditions even under the matched limit of 356 attempts. At seed 17 MCTS scored .520 without PyG and .440 with PyG. At seed 89 the values were .440 and .560. Six of eleven sites belong to one component. These are descriptive results from one mixture.

## Reproduce the comparison

Use the [supported environment](../README.md#install). Install the scoring dependency `python -m pip install pyahocorasick==2.2.0` in the analysis environment. Use the same frozen JSON checkpoint in every run. Set `OUT` to an existing private output directory and `NAME` to the archive alias. Use the k=21 FASTG and the [frozen profile](multik-search.md) for that community. Keep raw JSONL predictions private because they contain sequences.

```bash
export PYTHONHASHSEED=0 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
predict=(python -m scripts.reference_replay "$K21" "$MODEL" --profile "$PROFILE")
score=(python -m scripts.reference_score "$SIM_FASTA_DIR" --abundance "$ABUNDANCE")
base="$OUT/$NAME"
"${predict[@]}" --panel launches > "$base.launches.jsonl"
"${predict[@]}" > "$base.jsonl"
"${predict[@]}" --panel repeat --match "$base.jsonl" > "${base}_matched.jsonl"
for seed in 17 89; do
  "${predict[@]}" --panel repeat --seed "$seed" > "${base}_s$seed.jsonl"
done
for suffix in '' _matched _s17 _s89; do
  "${score[@]}" "$base$suffix.tsv" "$base$suffix.jsonl"
done
```

For `NAME=phage` use `predict=(python -m scripts.reference_replay "$COLOURED_CFA" "$MODEL")` and `score=(python -m scripts.reference_score "$PHAGE_FASTA_DIR")`. Supply the original T1, T3, T4, T5 and T7 files. For the other inputs, supply the per-genome simulator FASTA files with separate chromosome records. The scorer checks their stems against the positive-abundance accessions. Verify source hashes and reference provenance before interpreting results.

```bash
summary=(python -m scripts.reference_summary "$OUT" half_strains heldout_genera low75 low75half high100 phage)
"${summary[@]}" --out "$OUT/primary.tsv"
"${summary[@]}" --matched --out "$OUT/matched.tsv"
for seed in 17 89; do
  "${summary[@]}" --seed "$seed" --out "$OUT/seed$seed.tsv"
done
```

The reference lookup was cross-checked independently by scanning each centre and its reverse complement in the original records and extracting the flanking bases. Counts of available and total supported contexts agreed for all 61 sites. No checkpoint or search parameter was fitted against the reference results. For a future confirmatory test, hold out new communities and require independent long-range evidence for selecting among repeat copies.
