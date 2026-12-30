# Which links should stay together at a junction?

A high degree signals ambiguity. It says little about which links share a path. Version 0.27 adds two research tools for this question. The first ranks several partitions and tries actual graph edits. The second measures the limits of ranking by coverage and compares two existing views of the same assembly run. Neither changes the default search.

## What happens today?

In the [automatic search](../src/bubbleblower/search.py), a simple bubble with `b` branches proposes `b` copies at the selected end. Each copy receives one branch link and its reciprocal record, if present. The unassigned links go to **every** copy. For `d` distinct physical connections, no loops and no special routing, the new total is `b + b(d − b)`. With ten connections and two branches that is 18. [Coverage](../src/bubbleblower/edits.py) follows grouped flow. Layers follow their [split contracts](../MANIFEST.md#colour-contracts). A `pop` removes a branch between the two shared ends. It does not delete the high-degree junction. A high degree alone does not trigger a launch.

Suppose five links enter and five leave. Pairing one with one gives 5! = 120 permutations, even before considering shared links. The original `beam` rejects a losing step immediately. [Continuity](continuity.md) can preview a single split followed by a join. Use the separate [junction probe](../src/bubbleblower/junction.py) to compare other partitions at an explicit unitig, including one outside a launched bubble.

```mermaid
flowchart LR
  A[Unchanged graph] --> B[Two physical ends]
  B --> C[Extend partial assignments]
  C --> D[Keep up to W alternatives]
  D -->|More links| C
  D -->|Complete| E[Private splits]
  E --> F[One newly exposed join or one neighbour split]
  E --> G[Check against initial graph]
  F --> G
  G --> H[Best eligible endpoint]
  A -->|No eligible endpoint| I[Keep original]
```

* **Assign.** Use one anchor per connection on the smaller side. Assign each connection on the larger side exactly once, with at least one per anchor. Skip self-loops and repeated neighbours. A stored reverse twin moves with its mate. Two or more neighbours per end are required. The search covers a restricted family of partitions.
* **Rank.** Normalise neighbouring unitig coverage separately on each side. In order of decreasing share on the larger side, extend each prefix and retain up to `width` by the sum of squared differences between anchor shares and assigned shares. Prune impossible empty groups. IDs break ties. Equal coverages can leave several indistinguishable routes. The proxy uses node coverage because the archived link coverage can itself be derived from neighbours.
* **Look ahead.** Keep up to `width` first splits even if their scores fall. Take turns expanding them with a new adjacent merge or a two-sided split at an original neighbour. A second split has its own shortlist. The branches are separate states evaluated sequentially on one CPU. Only the original state and complete one- or two-edit paths compete. The width limits alternatives per junction and `max_trials` limits the total number of graph evaluations, including the copy control.
* **Decide.** Compare all descendants in the original component and independently score the entire graph against the same parent. Require both gains above `min_gain` and the structural checks from continuity. Prefer fewer unresolved walks, then less branching, then larger local and global gains. Report the first tied winner. The special copy control anchors the whole smaller side and replicates the opposite side. It never wins by construction. A probe bypasses the classifier and never edits the input in place. The returned graph is a candidate for inspection. No network is trained or invoked by this search.

## Five paired MEGAHIT inputs

The inputs are archived community runs associated with the MetaMetro pins. The abundance files matched the registered tables byte for byte. For each of ten FASTG imports, the multiset of forward sequences matched the corresponding intermediate contig FASTA from its run. MetaMetro 0.42.0 imported both graphs. These are legacy runs, with no claim of fresh canonical builds. All counts below use CFA nodes before compaction.

Inspect every node with at least five distinct non-self neighbours at k=21. The maximum was eight. Exclude 135 with fewer than two anchors and six with a loop or repeated neighbour. For each of the remaining 841 nodes, enumerate the full restricted assignment space and compare widths 1 and 4. A match means the first route attained the minimum squared error within 1e−12, including ties.

| MetaMetro community | k=21 nodes | k=141 nodes | Eligible | Width 1 optimal | Width 4 optimal | With later evidence |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| bacteria_strain_10 | 93,070 | 10,072 | 150 | 132 | 150 | 91 |
| 3domain_genus_75 | 122,002 | 2,685 | 65 | 52 | 63 | 22 |
| 3domain_genus_75_half | 108,039 | 4,119 | 225 | 201 | 225 | 123 |
| 4domain_family_100 | 149,792 | 989 | 75 | 70 | 75 | 20 |
| bacteria_species_20_heldout | 140,306 | 6,439 | 326 | 289 | 326 | 141 |
| **Total** | **613,209** | **24,304** | **841** | **744** | **839** | **397** |

Of the 841 sites, 731 had two links on one end and three on the other. Only three had four on both ends. At 253 sites multiple routes shared the minimum. The ten-link example above is a unit test.

### Does the later graph support those choices?

For each centre, look for its complete sequence inside a k=141 segment on either strand. Require one extra observed base on both sides, each identifying a unique neighbour at that end beyond the k=21 overlap. Pool distinct pairs per centre. This is a weak consistency check on shared data. Short repeated contexts can match elsewhere. Absence of a match provides no negative label.

* Width 1 retained **356 of 606** observed crossings. The first choice at width 4 retained **358**. Selecting the best of four after seeing the later graph could retain **542**. That is an upper bound for these shortlists and cannot be reported as predictive performance.
* Of 397 sites with support, just 46 had a unique compatible assignment, 310 had several and 41 had none. Another 444 had no usable support. In 141 compatible cases even the best coverage fit contradicted at least one observed crossing, including all tied minima.
* For the 41 incompatible sites, the minimum additional placements needed to cover the observations was **56**, compared with **154** for copying all opposite links. In 33 cases one extra placement sufficed. Count each witnessed pair once, then add the larger of the two counts of unused links. Each added pairing covers at most one unused link per side, and unused links can be paired until one side runs out. Subtract the size of the larger side. This is a lower bound under the stated observations. No link sharing was applied to the assemblies.

### A one-step policy experiment

The [pilot](../scripts/route_policy.py) uses a contextual bandit with four actions per junction and a linear softmax policy. Each action is a route. Features are squared, maximum absolute and summed absolute flow-share error, summed pairwise minimum share and summed anchor-by-assigned share products. The reward is the fraction of later crossings retained. With all four rewards available, use the exact expected policy gradient with the mean reward under the current policy as baseline. Start at zero, take 200 full-batch steps of size one, and freeze. No sequence, target, ID or second-view feature enters `choose`.

Train on 256 supported junctions from the first four communities. Evaluate on 141 supported junctions in `bacteria_species_20_heldout`. The policy changed four choices, gaining once and losing once. Width 1, the first route at width 4 and the learned choice all retained **106 of 183** observed crossings. The best available route per site in hindsight retained 169. The pilot gives no reason to deploy the policy. The cohort was inspected during exploratory analysis. This is neither a blind biological validation nor a multi-turn reinforcement learning result. A reward for retaining observed crossings alone would trivially favour keeping every possible connection if the action set allowed it.

## Full graph checks on archived metaSPAdes inputs

Use the bulge-off GFA exports after simplification from the k=21,33 runs. They carry coverage and no colour layers. These probes are separate from the cross-k census. Select the highest eligible physical degree on each graph, breaking ties by unitig ID. Also probe the first junction with an eligible neighbouring junction in the same order. Only two graphs had such a site. Each row starts from the original full GFA independently. Allow 20,000 unitigs, 64 graph trials and two plies. No run exhausted the trial budget. Reversing the selected primitive edits restored the input semantic signature. This check covers sequence, member lineage, colours, orientation and rounded coverage.

| Graph and explicit unitig | Physical ends | Global gain, width 1 | Global gain, width 4 | Fewer unresolved walks, widths 1 / 4 | Excess connections before → after, width 4 |
| --- | --- | ---: | ---: | --- | --- |
| high100 · u001731 | 3 + 3 | 0 | 0 | 0 / 0 | 75 → 75 |
| low75 · u005384 | 3 + 3 | 5.271 | 5.273 | 4 / 4 | 217 → 213 |
| low75half · u000335 | 4 + 2 | 0.349 | 0.349 | 2 / 2 | 1,649 → 1,647 |
| low75 · u010613 | 2 + 2 | 6.258 | 6.317 | 3 / 3 | 217 → 213 |
| low75half · u015725 | 2 + 3 | 5.789 | 5.011 | 1 / 2 | 1,649 → 1,645 |

Two alternatives at u001731 gained about 0.4 globally, but both lost locally. The probe kept the parent. At u015725 the wider beam preferred two fewer unresolved walks even though it also considered the higher-scoring narrow path. Both neighbouring examples ended in two splits. No winner on these inputs needed a negative first step. A separate [unit test](../tests/test_continuity.py) exercises recovery through a losing split and a subsequent merge. The GFA imports lacked the colours required by adjacent colour union.

All selected endpoints preserved the starting numbers of isolates, open ends, complete lines and circles. Four of the five copy controls gained global score despite increasing branching. These observations motivate checking path support and retaining the unchanged state. They do not measure assembly accuracy.

## Reproduce

Use the [pinned environment](../README.md#install). Set `INITIAL` and `LATER` to the two pre-existing FASTG files from one run. Repeat with each archived input pair. Save outputs under the five aliases used below. The first command performs a read-only CFA analysis. The second runs the learning pilot. The last two import a pre-existing GFA through MetaMetro and run full graph probes. Pass `--uid` for a specific junction, or omit it to choose the highest eligible degree.

```bash
python scripts/audit_junctions.py "$INITIAL" "$LATER" --k 21 --later-k 141 > "$ALIAS.json"
python scripts/route_policy.py --train low75.json low75half.json half_strains.json high100.json \
  --test heldout_genera.json
python scripts/compare_junction_search.py "$GFA" --max-instances 20000 --width 1
python scripts/compare_junction_search.py "$GFA" --max-instances 20000 --width 4
```

The aliases in order of the community table are `half_strains`, `low75`, `low75half`, `high100` and `heldout_genera`. Provide the original files separately. The scripts record input hashes. Matching names or abundance tables alone cannot establish that two assemblies used identical reads.

The next comparison should permit a small number of shared links and explicit abstention, with held-out evidence for both missing and spurious joins. A one-step policy cannot assess the long-term cost of deleting a branch. Keep these probes separate from the production launch rule until the quality of the resulting paths can be measured independently.
