# Continuity and split followed by merge

Use `--search continuity` to compare edits by how much connected structure they resolve. Global greedy remains the default. On the registered inputs below, changing the order left the final graphs unchanged. The mode cannot verify the biological identity of a path.

## What counts as progress?

Within the affected parent component and all its descendants, count the maximal walks whose ends are unambiguous along the walk. Subtract one for each complete line, circle and isolated unitig. The remainder `U` counts walks still inside branched components. A single unitig between junctions counts as one such walk. Contracting an already unambiguous join along a path leaves `U` unchanged.

Keep the [balanced checks](component-search.md), including the score thresholds. Reject increases in `U`. Rank the surviving edits by decreasing values of the following keys, in order.

1. Decrease in `U`.
2. Decrease in excess connections on physical ends, with reciprocal records counted once.
3. Adjusted local score gain.

This order avoids choosing a conversion factor between path counts and likelihoods. It can still reward deletion of a genuine alternative. Assess false pops separately. The global score in `state_scores.tsv` retains its original units. The reason in `edit_history.tsv` includes `walk_gain` and `branch_gain`.

## One decision, two reversible edits

```mermaid
flowchart LR
  P[Parent] --> S[Private split]
  S --> A[Standalone candidate]
  S --> J{New unique join?}
  J -->|Known valid overlap| M[Private adjacent merge]
  A --> G{Compare with parent}
  M --> G
  G -->|Pass local and structural checks| H{Global gain?}
  H -->|Yes| R[Rank complete candidates]
  R --> W[Commit one winner]
```

The [preview](../src/bubbleblower/continuity.py) considers one forward join per trial, incident on a new copy at a previously branched physical end. It checks every such link within the deadline. The other unitig must lie outside the new family. A missing overlap blocks that join. A recorded zero is valid. The usual strand, overlap, colour and MetaMetro validation still apply. The split must fit the unitig budget even when the subsequent join would bring the count back down.

A losing intermediate split may start a winning pair. Apply the launch adjustment once and check both raw and adjusted gains against the unsplit parent, locally and globally. A rejected pair cannot commit half an edit. A split can still win independently. For a winning pair, `split_local_gain` records the intermediate change and `component_gain` and `global_gain` describe the entire pair. History and frames have one transition. The two primitive proposals stay in `edit.payload["parts"]`, and reversal restores the merge first. The comparison script reports both transactions and primitive counts.

In the [regression test](../tests/test_continuity.py), an isolated test case with known zero overlaps has a local split gain of −3.67746. The winning pair gains 7.54646 over the original graph. The test checks the inverse, provenance, both gates, the intermediate size limit and invalid joins. These numbers test control flow only.

## Matched MetaMetro runs

Use the [pinned environment](../README.md#install) with MetaMetro 0.42.0 and the builds from the [component comparison](component-search.md). Keep the same layers and budget for both rankings. Each JSON line records the input identity, candidates, trajectory, structure and two final fingerprints. Use `--ranking` to run one variant at a time.

```bash
for b in bubble_error_1 bubble_strain_2 bubble_nested_2 bubble_shared_2 bubble_reads_2 bubble_strain_3_n50 mock_bubble mock_chain; do
  for m in coverage multimodal; do
    for extra in "" "--layer decaying"; do
      for r in balanced continuity; do
        python scripts/compare_component_search.py --bench "$b" --mode "$m" \
          --layer composition $extra --ranking "$r"
      done
    done
  done
done > registered.jsonl
```

Each search had 60 rounds, at most 500 unitigs, no deadline and no weak-link cuts. All 32 pairs agreed on final topology and evidence. No fingerprint had ambiguous anchors. Only two pairs differed in accepted order. Across the 32 continuity runs, the trace contained 1,311 pop and 104 split candidates, including repeated evaluations. No valid split and merge pair reached scoring. Five of eight inputs had no known overlaps. The other three had no split launches yielding a legal join.

### What changed on the 50-bubble graph?

Read `ground_truth/bubbles.tsv` only after search. Map popped source IDs through the input unitigs' CFA members to `branch_ids` as in the [edit-order audit](edit-order.md). Steps below start at one. Both methods removed the same set of branches in each setting. There were 25 error and 25 strain bubbles.

| Classifier | Observed layers | Errors removed | Strain losses | Loss steps in balanced | Loss steps in continuity |
| --- | --- | ---: | ---: | --- | --- |
| Coverage | composition | 23 | 0 | – | – |
| Coverage | composition and decaying | 23 | 0 | – | – |
| Multimodal | composition | 24 | 1 | 1 | 25 |
| Multimodal | composition and decaying | 24 | 3 | 1, 2, 5 | 1, 4, 27 |

With composition alone, continuity removed the error branch B050B first and postponed loss of B024C until step 25. With two layers it removed B013A first, B012B fourth and B024C last. Early stopping would change the comparison. A better prefix in one setting gives no assurance of better final recovery.

### Archived graph with 983 unitigs

```bash
python scripts/compare_component_search.py --archive "$ARCHIVE" --iterations 5 \
  --max-instances 1200 --ranking continuity --route-by sample
```

Omit `--route-by sample` for the unpaired control, which accepted no change in 126 trials. On the [same archived input](component-search.md#larger-archived-graph), pairing by `sample` yielded the same five splits as balanced search. Excess connections fell from 370 to 360, unresolved walks from 477 to 462, and simple bubbles from 94 to 89. All 506 existing isolates and 54 open ends remained. No complete line or circle emerged. All 1,270 link records lacked overlaps. This comparison tests routing and ranking only.
