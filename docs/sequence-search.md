# Can a losing edit unlock a better path?

Version 0.29.0 adds a private [search over edit sequences](../src/bubbleblower/sequence_search.py) at a named physical junction. It compares Monte Carlo tree search (UCT) with a beam over the same moves. The [previous UCT](multik-search.md) assigns links within one split. Here a tree edge applies a whole reversible edit. The automatic launch policy remains unchanged.

```python
from bubbleblower.sequence_search import sequence_search

result = sequence_search(graph, uid, support=neighbour_pairs,
                         policy="mcts", depth=4, budget=48, width=4, seed=42)
```

Use pairs of **original neighbour unitig IDs** on opposite sides of the focus. The older junction probe accepts link IDs. Use `policy="beam"` to compare the same actions, or `monotone=True` to disallow steps whose global score gain over the immediate parent is at most 0.001 by default. `result.selected` indexes the trace. Follow `parent` back to the start. Only `result.edits` belong to the selected graph.

## Search contract

* Start at a loop-free junction with at least two distinct neighbours on each side. After an edit, keep live active units, their replacements and the immediate neighbours of removed units active. A pop also activates both bubble ends.
* Try a split from the bounded [routing beam](multik-search.md) at a two-sided junction, or a branch split at another active simple bubble end. The first routing shortlist uses the supplied crossings. Later shortlists use flow. Also consider popping the lowest-coverage branch of a touching simple bubble and joining an adjacent unambiguous `++` pair with a checked overlap. Interleave action families. This generator is deliberately incomplete.
* For coloured inputs, joins use the existing colour-union contract. For uncoloured FASTG replay, `allow_uncoloured=True` permits joins with no colour dictionary and no endpoint labels. The default still refuses those joins. No synthetic evidence is attached.
* Preserve ordered ancestry. Copies inherit their parent's ordered path. Adjacent joins concatenate paths. A pop removes deleted units. Recompute the initial focus crossings using internal predecessor/successor positions and the oriented external ends. A required pair must still be present at the chosen endpoint. Other junctions have no such guarantee.
* Every evaluated prefix is a possible stopping point. Require score gains above the threshold in both the original component and supplied graph, reduced branch excess, no new isolates, no additional unresolved walks and the existing fragmentation checks. These gates compare with the initial state. Intermediate failures remain private. Rank eligible endpoints by fewer unresolved walks, lower branch excess, higher local and global gains and finally fewer edits. If none qualifies, return the original graph content.
* The attempt cap includes invalid proposals and rollout edits. Beam expands parents round-robin within each layer, retaining up to four prefixes by guide loss then endpoint rank, including temporary losses. UCT selects by mean backed-up value plus `sqrt(2 log(parent visits) / visits)`. After expansion a rollout takes the first pending move with probability 0.65 and a uniformly random pending move otherwise. Store rollout nodes for reuse. Back up the best stopping value at or below each node on the sampled path.
* For reductions `W` in unresolved walks and `B` in branch excess, missing guide count `M` and minimum score gain `G`, a prefix earns `0.45 tanh((2W + B − 3M + tanh(G)) / 5)` plus 0.5 when eligible. This reward allocates exploration. Final selection always uses the endpoint ranking.

## Paired replay

The five [archived MetaMetro communities](multik-search.md#comparison-on-five-archived-metametro-communities) use MetaMetro 0.42.0 and the frozen profiles from version 0.28.0. Select all 30 degree 6–8 sites whose original weak component has at most 500 nodes. The remaining 80 of 110 degree 6–8 sites exceed this size bound. Add the first four eligible degree-five IDs per community in lexical order. There are 20, 19, 8 and 3 trials at degrees 5, 6, 7 and 8. The 50 trials start separately from 41 intact components with up to 433 nodes. They are correlated. Never sum their gains as one assembled graph.

Use k=21 for edits and k=79 for guidance. Local and global scores see the same component in this replay. Reserve k=141 for evaluation only. All 16 evaluation pairs are already present among the 18 guide pairs. At degrees 7–8 neither view provides any crossings. All modes preserve the 16 pairs, so this check cannot establish which search is more accurate. All graphs derive from the same reads.

The ordinary coverage beam runs on the whole supplied component for four iterations with cuts disabled and no time cutoff. The previous junction probe tries up to two edits with shared routing. Both retain their original colour rules. The three sequence variants share the same generator, depth four, width four, 48 attempts, seed 42 and instance limit 516. Extra headroom allows split copies. The table shows sums of changes over **all 50 trials**. Positive reductions are improvements.

| Method | Changed sites | Fewer unresolved walks | Less branch excess | Score gain | Seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary beam | 0 | 0 | 0 | 0 | 67.1 |
| Previous junction beam | 44 | 102 | 152 | 402.8 | 23.4 |
| Sequence beam | 45 | 163 | 216 | 490.0 | 69.2 |
| Monotone UCT | 45 | 135 | 200 | 588.1 | 57.2 |
| Sequence UCT | 46 | 179 | 242 | 536.4 | 88.6 |

Times cover search calls on CTLab, excluding input, evaluation and undo. Host load varied. The ordinary beam did not accept an edit under its launch and colour rules. The matched sequence beam isolates the search strategy. Monotone UCT earns more raw score while leaving more unresolved walks. Across the 46 UCT winners, 36 use multiple edits. The 134 edits comprise 99 splits, 29 joins and 6 pops. In 23 trials a winning step lowered the score relative to its immediate parent. In eight the score fell below the start. No winner added isolates or free ends. Only one UCT trial yielded more complete line or circle components, adding two. Simpler branching alone does not demonstrate finished contigs.

### Comparing equal amounts of work

Some searches finish early or prune more prefixes. Compare only the first `min(beam attempts, UCT attempts)` proposals per site. All attempts produced valid graphs, so an equal prefix of each trace gives the same number of scored proposals. Re-select the best eligible endpoint within each prefix. Ties use score gains rounded to six decimal places and then edit count.

| Degree | Sites | Attempts each | Walk reduction beam / UCT | Branch reduction beam / UCT | UCT wins / ties / losses |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5–8 | 50 | 1,729 | 163 / 179 | 216 / 242 | 20 / 21 / 9 |
| 6–8 | 30 | 1,097 | 104 / 118 | 152 / 172 | 12 / 12 / 6 |
| 7–8 | 11 | 432 | 41 / 43 | 70 / 72 | 4 / 5 / 2 |

Taking only the first sampled site per component leaves 41 comparisons, with walk reductions of 147 and 160. On the 11 highest-degree sites, UCT seeds 17, 42 and 89 reduce walks by 43, 43 and 48 and branch excess by 64, 72 and 76. Raising the beam cap to 256 takes 688 actual attempts and yields reductions of 43 and 86. No clear dominance follows at these degrees.

### One held-out community example

At `bacteria_species_20_heldout` site `n102429` (degree six), the UCT winner uses all three operations. This site has no evaluation crossing.

| Prefix | Score relative to start | Fewer unresolved walks | Less branch excess |
| --- | ---: | ---: | ---: |
| Pop | −8.12 | 2 | 2 |
| Split | −4.55 | 4 | 4 |
| Adjacent merge | −6.39 | 4 | 4 |
| Split | +3.08 | 7 | 6 |

The monotone winner reaches +18.22 but removes only four unresolved walks. The choice depends on the specified priorities. Independent path truth and larger components remain open evaluation tasks.

## Reproduce

Use the original k=21 FASTG and the [matching profile](multik-search.md#reproduce) for each community. The runner checks the source hash, validates the selected graph, undoes each edit in reverse order and compares semantic signatures. For the second command only the three communities with eligible degree 7–8 sites contribute rows.

```sh
python -m scripts.compare_sequences "$K21" "$PROFILE" > "$OUT/main.jsonl"
python -m scripts.compare_sequences "$K21" "$PROFILE" --min-degree 7 --methods beam_long mcts_17 mcts_89 > "$OUT/check.jsonl"
pytest -m mandatory tests/test_sequence_search.py
```

The [runner](../scripts/compare_sequences.py) reports individual attempts for sequence searches and the selected history for each trial. The two older modes use their own search limits. A trace contains scores and ancestry references. Full inverse payloads stay in memory.
