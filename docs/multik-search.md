# How many copies does one junction need?

At a two-sided junction, two observed crossings may need the same physical link. A disjoint assignment must lose one of them. Copying every link to every branch keeps all crossings, including combinations for which we have no evidence. Version 0.28.0 adds selective sharing and a Monte Carlo tree search (MCTS) to the [junction probe](junction-search.md). Both are opt-in. The automatic bubble search is unchanged.

## One move in the routing tree

Each link on the smaller side anchors a group. Process the opposite links by decreasing neighbour coverage, breaking ties by ID. Assign one link to one or more groups per move. Every anchor must receive a link. The default budget allows **two extra placements in total**. A link going to three groups uses both. This search is asymmetric. It never shares anchors, and excludes loops and repeated neighbours.

```text
Anchors       Incoming       Selected crossings
A             x              A — x
B             y              A — y   B — y
C             z                      B — z   C — z
```

Here the exclusive groups are `[[A, x], [B], [C]]`. The extra argument to [split_instance](../src/bubbleblower/edits.py) is `share_to={y: (0, 1), z: (1, 2)}` with link IDs as keys. Every remaining physical link needs exactly one declaration. Its reverse twin follows automatically. An empty map requires a complete exclusive assignment. Omitting the argument retains the usual copy-to-all behaviour.

The node's coverage follows the sums of grouped link coverage. A shared link divides its own coverage among the named recipients in proportion to these same group weights, equally if all recipient weights vanish. Each layer keeps its [colour contract](../MANIFEST.md#colour-contracts). Proportional edge weights use only the recipient weights. Categorical labels can recur without multiplying read evidence. The first recipient retains the link ID. The edit records recipients, copy IDs and inverse data. Origins are also recorded in graph provenance.

## Search and acceptance

```python
from bubbleblower.junction import junction_beam

result = junction_beam(graph, uid, routing="mcts", support=link_pairs,
                       seed=42, simulations=32, max_extra=2, width=4, depth=1)
```

Supply observed crossings as pairs of opposite physical link IDs at `uid`. Duplicate observations count once. `routing="shared"` uses beam search with the same moves and ranking. `routing="exclusive"` is the original coverage-only probe. The multi-k scripts below translate observed neighbouring nodes into link IDs for replay.

1. [RouteTree](../src/bubbleblower/route_mcts.py) ranks assignments by missed distinct guide pairs, then extra placements, then squared mismatch of normalised flow. The proxy splits an incoming flow according to the recipients' anchor shares. Actual graph editing uses grouped link weights. The two quantities can differ.
2. UCT selects by mean reward plus `sqrt(2 log(parent visits) / visits)`. Each simulation expands one prefix, completes it greedily with 25% random moves and backs up the terminal reward. For budget `B`, guide count `G`, misses `M`, copies `C` and mismatch `L`, reward is `1 − ((B + 1)M + C + L/3) / ((G + 1)(B + 1))`. The squared distance of two probability vectors is at most two. The search ranks distinct sampled endpoints by the original objective.
3. [junction_beam](../src/bubbleblower/junction.py) tries up to four ranked splits by default. Keep the parent if none passes. Require all guide crossings on the initial partition, lower branch excess, the existing fragmentation checks, no increase in unresolved walks and sufficient score gain both locally and over the supplied graph. The copy-all control cannot win. At depth two the existing adjacent join and neighbour split previews remain available. UCT operates within the first split only. Guide checks concern its partition. They do not certify longer paths after a second edit.

## Comparison on five archived MetaMetro communities

Use the [previously audited MEGAHIT runs and aliases](junction-search.md#five-paired-megahit-inputs) and MetaMetro 0.42.0. Freeze 841 sites of degree 5–8 on the initial k=21 CFA before compaction. Read k=39 and k=79 from the same runs. A guide requires the complete centre on either strand inside a later segment and one uniquely identifying flanking base per side beyond the initial overlap. The evaluation view k=141 is absent from prediction. Its aggregate behaviour was already studied in version 0.27.0.

**All four views share reads.** Of 606 distinct evaluation pairs at 397 sites, 573 also occur at k=79, 493 at k=39 and 580 in their union. Repeated short contexts can yield false matches. Missing observations provide no negative labels. The following tables measure agreement with later views. They cannot establish assembly accuracy.

### First-ranked assignment before graph checks

Use width four, 32 simulations and seed 42. A placement counts once per physical link beyond the exclusive assignment. The unseen column counts retained pairs among the 26 absent from **both** guide views, regardless of the guides used by a method.

| Search | Guides | Sharing | Retained / 606 | Extra placements | Unseen / 26 |
| --- | --- | --- | ---: | ---: | ---: |
| Original beam | None | Off | 358 | 0 | 12 |
| UCT | None | Off | 358 | 0 | 12 |
| Beam or UCT | Both | Off | 508 | 0 | 9 |
| Beam | 39 | On | 547 | 144 | 9 |
| UCT | 39 | On | 544 | 145 | 9 |
| Beam | 79 | On | 580 | 64 | 7 |
| UCT | 79 | On | 580 | 63 | 7 |
| Beam | Both | On | 576 | 164 | 8 |
| UCT | Both | On | 573 | 165 | 8 |
| All combinations by construction | None | Unlimited | 606 | 2,791 | 26 |

The exclusive routes contain 2,598 crossings. Full replication allows 5,389. With both guides the two bounded searches each omit 18 of 1,504 guide pairs before checks. UCT retains 577, 573 and 575 evaluation pairs with 8, 32 and 128 simulations, using 243, 165 and 165 extra placements respectively. At 32 simulations, seeds 17 and 89 both retain 575 with 165 and 176 extra placements. Width and simulations measure different work. These are quality comparisons without a matched time budget.

| Community | Sites | Evaluation pairs | Original beam | Beam, both | UCT, both |
| --- | ---: | ---: | ---: | ---: | ---: |
| bacteria_strain_10 | 150 | 163 | 90 | 156 | 155 |
| 3domain_genus_75 | 65 | 33 | 26 | 33 | 33 |
| 3domain_genus_75_half | 225 | 203 | 118 | 185 | 183 |
| 4domain_family_100 | 75 | 24 | 18 | 23 | 23 |
| bacteria_species_20_heldout | 326 | 183 | 106 | 179 | 179 |

At degree five (731 sites) both guided sharing searches retain 482 of 502 pairs. At degree six (91 sites) beam retains 79 of 86 and UCT 77. At degree seven (16 sites) the counts are 15 and 14 of 18, versus 5 for the original beam. None of the three degree-eight sites has an evaluation pair. The benefit in this cohort comes from the evidence and available moves. There is no demonstrated UCT advantage.

### Reversible graph edits

At 149 sites the union of guides requires sharing to retain all its crossings. For each, count guide pairs plus the larger count of unused links on either side. Sharing is necessary when this exceeds the larger side's size. Replay the 34 sites whose intact weak component has at most 500 initial nodes. Skip 115 larger cases. Compact through MetaMetro, require unambiguous arm mapping and start each probe from its original component. Local and global scoring see the same component here. Use depth one. Reconstruct crossings from the output topology, validate the graph and reverse each winner. All five modes passed those checks.

| Mode | Splits / 34 | Extra placements | Branch excess removed | Remaining possible pairs / 239 | Guide union lost / 108 | Evaluation lost / 29 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 28 | 0 | 72 | 124 | 48 | 10 |
| Beam, both | 4 | 4 | 10 | 211 | 0 | 0 |
| UCT, both | 3 | 4 | 6 | 219 | 0 | 0 |
| Beam, 79 | 24 | 0 | 64 | 136 | 37 | 0 |
| UCT, 79 | 24 | 0 | 64 | 136 | 37 | 0 |

No selected edit added free ends or isolates. Abstaining preserves all pairs. The two-guide UCT changed sites containing just **two** evaluation pairs. In 112 of 136 proposed routes it failed to reduce branching. Sharing can remove a fork at the centre while creating one at a neighbour. With k=79 alone the selected splits contained 13 evaluation pairs, required no sharing and sacrificed 37 pairs observed only in the earlier guide. Choosing that view after comparing outcomes is exploratory. Keep the default until independent evidence can distinguish missing connections from spurious ones.

## Reproduce

From the repository root with BubbleBlower and the pinned MetaMetro installed, supply the four corresponding archived FASTG views for each run. Keep outputs outside the repository. The profile stores file hashes, IDs, flows and pair sets.

```sh
python -m scripts.multik_inputs --k21 "$K21" --k39 "$K39" --k79 "$K79" --k141 "$K141" > "$OUT/profile.json"
python -m scripts.compare_multik "$OUT/profile.json" --seed 42 --simulations 32 > "$OUT/routes.json"
python -m scripts.replay_multik "$K21" "$OUT/profile.json" --limit 500 > "$OUT/replay.json"
pytest -m mandatory tests/test_route_mcts.py
```

In the comparison output `guide_lost` always uses the union, even for single-view controls. In replay `possible` counts remaining through-pairs after acceptance or abstention. Each row represents a separate trial. Summed branch reductions do not describe a single edited assembly.
