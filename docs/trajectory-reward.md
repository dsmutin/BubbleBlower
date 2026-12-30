# Which sequence survives an edit trajectory?

The experiment adds a length-based objective to [sequence search](sequence-search.md). It affects the UCT backup, beam pruning and the final stopping decision. All defaults retain the 0.29 policy. The weights below are design choices. No model was trained.

```python
from bubbleblower.sequence_search import sequence_search

result = sequence_search(graph, uid, objective="length", support=required,
                         hints=optional, allow_completed_components=True,
                         depth=4, budget=48, seed=42)
```

Both sets contain **opposite original neighbour unitig IDs**. A lost required pair vetoes the endpoint. Missing optional observations cost utility without an automatic veto. A crossing observed more than once counts once in the union. Unobserved crossings carry no negative label. As before, only required pairs guide the first route shortlist. Replay uses `allow_uncoloured=True` for the uncoloured archive.

## Accounting and reward

[Length accounting](../src/bubbleblower/trajectory_reward.py) follows the original unitig IDs through copies, deletions and ordered joins. Use the original weak component as the denominator, even after it fragments. A unitig contributes its original sequence length, before trimming overlaps between unitigs. Sums therefore measure representation of input sequence, not distinct genomic coordinates or output contig lengths.

* Count an origin once as resolved only when it survives and **every** live occurrence belongs to a complete line or circle. A complete component has a link and no physical end of degree greater than one. Isolates receive no credit. A join keeps the ancestry of both partners.
* Charge the original length as deleted only when the last occurrence disappears. An edge-only pop has no deleted length. Every live occurrence beyond the first costs another original length as excess. A merge cannot hide the extra copy by changing its identifier.
* Measure all quantities relative to the original state. Let `T` be original length, `R` the increase in resolved length, `D` the deleted length and `X` the excess. Let `W` and `B` denote reductions in unresolved walks and branch excess from initial counts `W0` and `B0`. Of `P` observed pairs, `M` are missing.

```text
U = (4 R − 6 D − 0.5 X) / T
    + W / max(1, W0) + B / max(1, B0) − M / max(1, P)
```

Require positive U and retain the original graph score, guide and structural checks. Rank eligible endpoints by U then the old ordering. Temporary losses remain searchable. The UCT stopping reward is `0.45 tanh(U)` plus 0.5 for an eligible endpoint. A legacy search with `audit_lengths=True` reports U for inspection while keeping its original ranking and reward.

## When can a completed line separate from a fork?

Under the earlier gate, opening a second component while the remainder branches triggers `unresolved_fragmentation`. This can prevent a complete line from ever receiving credit. The separate `allow_completed_components=True` option relaxes only that veto. Require more components, more complete lines or circles, higher resolved length, lower branch excess, zero deleted length and no increase in branched components, isolates or free ends. All other checks still apply. The trace marks attempts that passed this exception with `completion_exception`. The exception is a topology heuristic. It cannot certify the identity of a path.

## Replay design

Reuse the [same five MetaMetro archives and cohort](sequence-search.md#paired-replay), profiles and original component boundaries. The main panel contains 50 separate trials from 41 components. The 30 degree 6–8 sites also receive a six-step search. Eighty larger high-degree cases remain outside the 500-node input limit. Use width four, seed 42, up to 48 attempts per trial and the same move generator. Required pairs use k=79, soft evidence uses k=39 when enabled and k=141 stays outside the search. All views share reads. Every one of the 16 evaluation pairs occurs at k=79 and survives all four-step policies. There is no independent evidence of correctness here.

The first experiment changes only the objective. The second tests the component exception after observing vetoes in the first runs. Both are exploratory. Each trial starts from the original component. Summing trials can count the same component more than once. The figures below describe search decisions, not a simultaneous assembly.

### Four edits on all 50 sites

The audited legacy run reproduces the selected indices, histories and scored attempts of version 0.29. All MCTS rows evaluate 1,948 edits. The beam evaluates 1,695. Restricting length MCTS to the same per-site attempt counts leaves the displayed length and structural results unchanged. All outputs validated and all selected edits reversed to the original semantic signature.

| Policy | Changed sites | Complete components gained | Resolved length | Deleted | Extra | Walk reduction | Branch reduction | Lost k=39 / 75 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy MCTS | 46 | 2 | 391 | 390 | 4,918 | 179 | 242 | 28 |
| Length beam | 45 | 2 | 391 | 43 | 3,623 | 151 | 210 | 37 |
| Length MCTS | 46 | 2 | 391 | 86 | 4,752 | 172 | 234 | 29 |
| Length MCTS + soft | 36 | 2 | 391 | 86 | 3,601 | 134 | 156 | 5 |
| Length MCTS + completion | 46 | 4 | 772 | 86 | 4,752 | 176 | 236 | 30 |
| Completion + soft | 36 | 3 | 558 | 86 | 3,664 | 137 | 158 | 5 |

Original length summed across trials is 388,318. The objective alone reduces pops from six to two and deleted length by 78%. It does not increase resolved length. The completion exception raises resolved length from 0.10% to 0.20%. All four completed components come from degree-five trials. The 86 deleted bases occur in endpoints that passed ordinary gates. The exception itself requires zero deletion. Optional k=39 hints reduce losses of those observations but also increase abstention. They are inputs in these modes, so their retention is a constraint diagnostic.

### Six edits on 30 degree 6–8 sites

With four edits, no method finishes any component on these sites. At six edits each mode evaluates 1,197 proposals. The original length across trials is 255,707. Required and evaluation views each supply only six crossings here.

| MCTS | Changed sites | Complete components gained | Resolved length | Deleted | Extra | Walk reduction | Branch reduction | Lost k=39 / 42 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy | 28 | 0 | 0 | 149 | 3,457 | 125 | 190 | 20 |
| Length | 28 | 0 | 0 | 0 | 3,617 | 122 | 190 | 23 |
| Length + completion | 28 | 3 | 504 | 0 | 3,609 | 125 | 190 | 23 |
| Completion + soft | 19 | 2 | 307 | 0 | 2,245 | 89 | 102 | 3 |

The completion mode matches the legacy structural reductions while increasing excess length by 152 bases. It resolves at most a small share of the input. The three gains come from distinct components. None of their focuses has a k=141 witness.

| Community | Focus | Degree | Resolved length | Selected path |
| --- | --- | ---: | ---: | --- |
| 3domain_genus_75 | n085419 | 6 | 153 | split, merge, split, split, merge, merge |
| 3domain_genus_75 | n128339 | 7 | 154 | split, merge, merge, split, merge, split |
| 3domain_genus_75_half | n070987 | 7 | 197 | split, merge, split, split, split, split |

The last path loses its single k=39 observation. The soft mode protects that pair by foregoing this completion. No method adds isolates or free ends in this panel. Test weights and completion criteria against independent positive and negative evidence before changing defaults.

## Reproduce

From the repository root, use each archived k=21 view and the corresponding [four-view profile](multik-search.md#reproduce). Keep outputs in a separate directory per community. Commands below group the primary and follow-up comparisons.

```sh
python -m scripts.compare_sequences "$K21" "$PROFILE" --audit-lengths --methods mcts length lengthbeam soft > "$OUT/main.jsonl"
python -m scripts.compare_sequences "$K21" "$PROFILE" --audit-lengths --methods finish finishsoft > "$OUT/finish.jsonl"
python -m scripts.compare_sequences "$K21" "$PROFILE" --audit-lengths --depth 6 --min-degree 6 --methods mcts length > "$OUT/deep.jsonl"
python -m scripts.compare_sequences "$K21" "$PROFILE" --audit-lengths --depth 6 --min-degree 6 --methods finish finishsoft > "$OUT/finishdeep.jsonl"
pytest -m mandatory tests/test_trajectory_reward.py tests/test_sequence_search.py
```

`early_lost` always counts k=39 pairs, including for policies that never see those pairs. `missing` in the trace uses only observations supplied to the current policy. `resolved` in a trial summary is a gain. In the trace it is an absolute length. These coincide here because every original component branches.
