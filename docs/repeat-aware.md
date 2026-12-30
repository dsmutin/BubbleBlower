# When should a repeat stay connected?

A two-sided junction with four incident links at each end permits 16 crossings. A tidy matching of four pairs can erase twelve real paths. Keep the unchanged parent as an explicit control. The experimental Python API accepts evidence for each crossing separately.

## Contract

```python
from bubbleblower.repeat_routes import crossing_words, spanning_counts
from bubbleblower.sequence_search import sequence_search

words = crossing_words(graph, focus)
counts = spanning_counts(words, read_sequences)
result = sequence_search(
    graph, focus, spanning=counts, min_depth=3, policy="beam",
    objective="length", allow_completed_components=True,
    max_extra=12, depth=6, width=4, budget=48, seed=42,
    max_instances=len(graph.cdbg.unitigs) + 24,
)
print(result.abstention, result.repeat.protected, result.edits)
```

Use a compacted unitig ID for `focus`. Each end needs at least two distinct neighbours. Loops and repeated neighbours are outside this model. Counts map a `frozenset` of two opposite original neighbour IDs to a nonnegative integer. Passing `None` preserves the old search. Passing an empty mapping requests a decision with no evidence and leaves the parent intact.

1. Spell the centre plus one base on each side using the oriented overlaps. Inconsistent overlaps fail early. If a pair cannot be distinguished after reverse-complement canonicalisation, the word extractor returns no evidence for the entire focus. Count a matching word once per read in either orientation. Read names, pairing metadata and reference identities are ignored. These short words need not be unique in the genome.
2. Sum counts incident to each neighbour. Keep every observed cell, every hard guide and every cell touching an arm with fewer than three observations by default. A zero cell becomes eligible for removal only when both margins have enough evidence. This heuristic can still miss a rare real route.
3. Partition one end and attach the union of each block's protected opposite neighbours. Try both orientations. Enumerate all partitions through five arms per end. For larger ends use identical neighbour profiles and one-versus-rest partitions. Even exhaustive one-sided partitions cover only a subset of possible two-sided decompositions.
4. Discard unchanged plans and plans over the physical copy or instance limit. Order by fewest remaining pairs, fewest extra physical links, fewest instances and then IDs. Keep at most `width` plans. The Python default allows two extra links. The replay allows twelve for repeat-aware candidates. An edge sent to two of three copies costs one extra link. Its reverse twin follows automatically. The existing `split_instance` contract apportions coverage and proportional weights among recipients and copies categorical labels.
5. The first move is a proposed split. Beam and MCTS can continue through temporary losses with the existing moves, without blindly rerouting another two-sided junction. A later repeat needs fresh evidence. PyG can reorder subsequent moves where applicable. It does not score the initial assignments. A final state must pass the usual [trajectory checks](trajectory-reward.md), retain every protected crossing and strictly reduce the original set of pairs. A rejected path cannot mutate the parent.

The reason is `no_spans`, `all_protected`, `copy_limit`, `instance_limit` or `no_eligible_endpoint` on refusal and `None` after acceptance. The independent `repeat_split(graph, focus, counts, max_extra=12)` control applies the first feasible plan directly. It skips the score and branching checks and can introduce extra branches. Every accepted replay is checked for protection and exact rollback.

## Reproduction

Use the [reference replay environment and frozen checkpoint](reference-replay.md). Install `pyahocorasick==2.2.0` for the bulk read scan and independent reference lookup. Use a fresh output directory per input. The following example accepts a sample-only CFA. For an archived FASTG add `--profile "$PROFILE"` to the graph arguments and use the original simulator reads. Supply an abundance file matching the FASTA stems except for the original five-phage case.

```bash
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
graph=("$CFA")
reads=("$FASTQ")
refs=("$GENOMES" --abundance "$COUNTS")
opts=(--limit 500)
for mode in paths aware direct; do
    python -m scripts.reference_replay "${graph[0]}" "$MODEL" "${graph[@]:1}" "${opts[@]}" \
        --panel "$mode" --reads "${reads[@]}" > "$OUT/$mode.jsonl"
done
python -m scripts.reference_score "${refs[@]}" "$OUT/edits.tsv" \
    "$OUT/paths.jsonl" "$OUT/aware.jsonl" "$OUT/direct.jsonl"
python -m scripts.repeat_screen plan "${graph[@]}" "${opts[@]}" --reads "${reads[@]}" > "$OUT/plans.jsonl"
python -m scripts.repeat_screen score "${refs[@]}" "$OUT/plans.jsonl" "$OUT/screen.tsv"
```

Keep JSONL predictions private. They contain sequences. The screen compares the first candidate with 0 and 12 extra links at identical evidence, falling back to the original crossings if no candidate exists. It scores the predicted crossing sets only. It cannot measure fragmentation or contig quality. The screen TSV reports counts and bit masks in row-major order by sorted neighbour IDs. The replay TSV measures the actual edited graph. Each focus starts again from the intact parent. The micro-F1 denominator includes reference contexts missing from the parent. Neither measurement establishes long-range phasing.

## Design

Reuse the [archived inputs, controls and sampling](reference-replay.md) of version 0.32.0. These data motivated the change. Compare the archived trajectory runs against the same starting signatures and reference hashes, seed 42, depth six, width four, up to 48 attempts, the length objective and completion exception. The original search keeps its two-link budget. The comparison with a zero-copy plan separately controls for the extra read evidence.

For an exploratory additional input, take JQ740787.1 through JQ740811.1 from the [936-like dairy phage collection](https://pmc.ncbi.nlm.nih.gov/articles/PMC3318435/). This is a related group of 25 isolates. Species identity across the panel was not required. Run MetaMetro 0.42.0 `scripts/phage_baseline.py` with these genomes, `--total-reads 20000 --k 21 --epochs 1` through the sample-coloured CFA stage. Verify the actual read manifest before scoring. The two samples yielded 80,000 reads in total, 3,200 per accession. No downstream MetaMetro classifier is used.

Set `--limit 1500` for this panel only. The largest intact component contains 1,208 unitigs and 114 detected bubbles. Replay every eligible site of degree five or more and the first four lexical degree-four IDs per component. Use `--all-sites` for the separate plan screen and the extra direct replay. No new dataset is bundled.

## What changed on the archived sites?

Here micro-F1 measures local crossings against the simulator references. Degree 6–8 is a subset of the 50 archived sites. The previous graph-size limit still excludes large components. Sites in the same component are correlated.

| Focus | Sites | Retain | Prior beam | Prior MCTS | Prior MCTS + PyG | Direct split | New beam and MCTS, with or without PyG |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Five archives | 50 | .7313 | .4552 | .4605 | .4639 | .7103 | .7313 |
| Degree 6–8 | 30 | .7810 | .4516 | .4460 | .4552 | .7568 | .7810 |
| Degree 8 | 3 | .9333 | .3704 | .3704 | .3704 | .8837 | .9333 |

The new trajectory policies left **all 50 sites intact**. Two sites lacked spanning observations, 37 protected every cell and 11 produced candidates without an eligible endpoint. There was no improvement over retaining the graph. The original PyG MCTS preserved 99 of 239 supported input crossings on the high-degree subset. Abstention preserved all 239.

Direct splitting changed ten high-degree sites using 26 extra physical links across independent replays. It removed five unsupported and fifteen supported crossings. Two sites improved and eight deteriorated. At high100/n119985, reads covered 12 of 16 possible pairs. All 16 occurred in the references. Direct routing kept twelve, the original trajectory searches kept four and abstention kept all sixteen. At low75/n027221, direct routing correctly removed two false pairs but increased branch excess by two. Branch reduction alone cannot separate these cases.

## How much does allowing copies contribute?

Compare first plans at the same minimum depth of three, with no trajectory checks. The zero-copy version can split a junction into disjoint parts. Shared arms require the larger budget.

| Cohort | Sites | Retain | No copies | Up to 12 extra links | Better / worse with copies |
| --- | ---: | ---: | ---: | ---: | ---: |
| Archived degree 6–8 | 30 | .7810 | .7810 | .7568 | 2 / 8 |
| Original T-phages | 11 | .6486 | .7059 | .7742 | 3 / 0 |
| Related dairy phages | 277 | .6493 | .7518 | .7888 | 67 / 0 |

At T-phage n000085 the input permits eight pairs. One shared link allows all five reference pairs and removes the three others. For the 25-isolate mixture, 276 sites have degree four and one has degree five. None tests high-degree resolution. Of 1,110 input crossings, 536 match the references. Without copies the first plans keep 349 unsupported crossings. Allowing copies reduces this to 282 while preserving all 536 supported crossings. Five additional reference contexts are missing from the input. There are also 44 observed cells without a reference match and 50 reference-supported input cells without a spanning observation. Treat observed support as fallible.

Independent scans of the 25 FASTA records in both orientations reproduced the reference counts for all 831 site and policy combinations. Direct graph replay at all 277 sites matched the planned local counts. It accepted 179 splits, including 67 with copied links. The other 98 sites had no spanning evidence (39) or protected all crossings (59). The one-step policy exactly matched 145 local reference sets.

All 67 shared edits kept branch excess unchanged while improving local F1. Their contigs gained 1,280 reference-supported 51-mers across resets, with no new unmatched words. For all 277 independent direct trials the corresponding counts are 8,013 and zero. These sums count distinct canonical words within each trial and can repeat words across trials. No trial lost a contig 51-mer or produced an additional isolate. The branch metric alone would miss the contribution of the shared edits.

These are exploratory results on simulated reads. Coverage, community composition, site degree and graph structure differ between panels. Do not infer a universal depth threshold, claim a benefit from PyG ordering at the root or apply these edits indiscriminately to an entire assembly.
