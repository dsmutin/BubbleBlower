# Does the first edit matter?

Changing just the first accepted move on MetaMetro's `bubble_strain_3_n50` gave two outcomes. All 23 choices of a first pop converged. The one eligible first split left a different topology after the same 23 pops.

## What changed

```mermaid
flowchart TD
    G["205 unitigs · 50 bubbles"] --> P["23 choices of first pop"]
    G --> S["Split B025S into three copies"]
    P --> A["22 more pops"]
    S --> B["23 pops"]
    A --> C["182 unitigs · 27 bubbles"]
    B --> D["184 unitigs · 26 bubbles"]
```

Every run stopped before its budget. The topology and observation fingerprints were identical within the pop-first group. Splitting first cost 0.111788 points relative to the ordinary greedy result despite leaving one fewer bubble. The score difference measures the search objective only.

After fixing the trajectories, map each popped unitig to its original CFA member through `cdbg/mapping.tsv`. Join those members to `branch_ids` in MetaMetro's `ground_truth/bubbles.tsv`. All 24 trajectories removed exactly the members B026B through B048B. The corresponding 23 bubbles were labelled errors. No branch from a strain-labelled bubble was popped. B049 and B050 were the two remaining errors. A split of the strain-labelled B025 keeps all three branch sequences but changes the shared source.

### Why the split disappears

The split of B025S (unitig `u000104`) remains a launch candidate throughout greedy search. Its local priority is always `(0, 3, 3, 0)`. The two endpoints tie on all four criteria. The initial raw gain for splitting the sink is negative. The source initially clears the 0.001 threshold, but higher-ranked pops go first.

| Pops already taken | Coverage term after scaling | Other terms combined | Raw gain from splitting B025S |
| ---: | ---: | ---: | ---: |
| 0 | −0.236479 | +0.250000 | +0.013521 |
| 18 | −0.223069 | +0.250000 | +0.026931 |
| 19 | −0.325740 | +0.250000 | −0.075740 |
| 23 | −0.361788 | +0.250000 | −0.111788 |

Pop 19 removes B034B in another component. The gain from the local split changes sign because [coverage fit](../src/bubbleblower/score.py) is recalculated across all remaining unitigs. The other contributions stay constant at +0.50 for flow, +0.05 for topology, −0.30 for size and zero for colours and read support. A launch bonus cannot rescue a proposal that fails the raw gain test.

B049 and B050 fail earlier. The coverage classifier calls both strain, with probabilities rounded to 1.000 and 0.734. Their branches share composition ID 7, so the launch rule returns `none`. Reordering accepted moves never corrected these two decisions.

## Do extra layers help?

For this comparison only, take the ordinary greedy baseline in each configuration. Count a pop in an error-labelled bubble separately from a pop in a strain-labelled bubble. Use the same input, search budget and post-search mapping as above. These counts describe the 25 bubbles of each type in this build.

| Classifier | Input layers | Error bubbles popped | Strain bubbles popped | Missed errors |
| --- | --- | ---: | ---: | --- |
| coverage | composition | 23 | 0 | B049, B050 |
| coverage | composition and decaying | 23 | 0 | B049, B050 |
| multimodal | composition | 24 | 1 | B049 |
| multimodal | composition and decaying | 24 | 3 | B049 |

The single strain branch lost in the third run was B024C. The fourth run also lost B012B and B013A. With both layers, the shared colour 9 on B025 prevents the split launch. The same number of successful error removals can hide different losses of supported alternatives. These observations are insufficient to select a new default.

## A connected example

On `bubble_nested_2` with `composition`, the ordinary launch rule returns `none` twice. The six other first moves below bypass this gate for diagnosis only. Ordinary greedy search resumes immediately afterward and makes no further change.

| First edit | Raw gain | Remaining bubbles |
| --- | ---: | ---: |
| Leave the graph intact | 0 | 2 |
| Pop the first branch between U and V | −0.7007 | 1 |
| Split U | +0.2723 | 2 |
| Split V | +0.2723 | 2 |
| Pop the first branch between S and T | +39.7993 | 1 |
| Split S | +0.0923 | 1 |
| Split T | −0.2977 | 1 |

U and V lead to different oriented graphs at the same score. For the other pair, S requires no extra link copies and T requires two. The simpler end also scores better in that pair. These examples do not establish that the tie-breaker predicts correctness on overlapping bubbles.

## Reproduce the comparison

Use the [pinned environment](../README.md#install) and MetaMetro 0.42.0 at `6eebd9a`. The 50-bubble graph is the seed-42 build with identity `d9a1db5c2ad772545b39c120cb5906623d2bf5e532d1df1885ae03c3e58c835f`. The search is deterministic. The seed belongs to graph generation.

```bash
python -m bubbleblower.order_audit bubble_strain_3_n50 --layer composition > first.jsonl
python -m bubbleblower.order_audit bubble_strain_3_n50 --layer composition --trace-splits > trace.jsonl
python -m bubbleblower.order_audit bubble_nested_2 --layer composition --include-blocked > nested.jsonl
```

To reproduce only the four ordinary paths without enumerating alternatives, use the same activated environment. Read the mapping and ground truth for evaluation only after fixing each path.

```python
from bubbleblower.bench_input import load_bench_graph
from bubbleblower.order_audit import audit_order
from metametro.tables import read_tsv

for mode in ("coverage", "multimodal"):
    for layers in [("composition",), ("composition", "decaying")]:
        root, graph = load_bench_graph("bubble_strain_3_n50", namespaces=layers)
        path = next(audit_order(graph, mode=mode))
        rows = read_tsv(root / "ground_truth" / "bubbles.tsv")[1]
        popped = {graph.unitig(uid).members[0] for edit in path["trajectory"]
                  if edit["operation"] == "pop" for uid in edit["sources"]}
        hits = [r for r in rows if popped.intersection(r["branch_ids"].split(","))]
        print(mode, layers, sum(r["type"] == "error" for r in hits),
              [r["bubble_id"] for r in hits if r["type"] == "strain"])
```

This mapping assumes the single-member branch unitigs of this build. A graph with prior merges needs ancestry tracking.

The [audit](../src/bubbleblower/order_audit.py) uses the coverage classifier by default. Repeat `--layer` for multiple namespaces. Use `--mode multimodal` to change classifier. Each run has 60 edits including the first, at most 500 unitigs per candidate, no wall-clock cutoff and no weak-link cuts. This isolates pop, split and merge. The ordinary search defaults are unchanged. Run cost grows with the number of first moves. Trace mode keeps one graph per accepted step.

* **Default.** The first JSON line is the ordinary greedy path. Each subsequent line starts with a different eligible move. The baseline first edit is counted once. `budget` means the edit allowance was used up. `exhausted` means the configured search found no further acceptable edit within the size limit.
* **Blocked moves.** `--include-blocked` additionally forces one valid first proposal rejected by the launch rule, the raw gain threshold or the adjusted threshold. The `gate` field identifies the first rejection. Invalid and oversized graphs stay excluded. There is no override in later rounds.
* **Trace.** `--trace-splits` reports each greedy state, the chosen edit and each proposed split's change in score components. Multiply the coverage change by 0.05. The reported total already includes this factor.
* **Comparisons.** Compare runs on the same input and layers. Topology includes original unitig ancestry, sequence content, oriented neighbours and overlaps. Evidence also covers coverage, colour IDs, weights, internal members, split families and link support. Generated instance IDs are ignored. If an anchor describes several copies, `ambiguous` is true and matching hashes are inconclusive. These checks do not prove general graph isomorphism or equivalence of arbitrary annotations.

The disjoint 50-bubble example isolates coupling through the global objective. The connected example tests a launch veto. Neither is a held-out evaluation of complex communities. Keep the current priority as a tie-breaker until such an evaluation is available.
