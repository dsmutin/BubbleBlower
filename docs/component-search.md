# Component search and physical continuity

On the registered MetaMetro examples, local ranking sometimes changed the order of edits but never changed the final graph in 32 paired comparisons. On a larger archived graph it changed the final graph without reducing branching. Matching links across both sides of a repeat by a selected colour gave a different trade-off.

## Modes

The default `greedy` mode is unchanged. For the Python API use `greedy_search(graph, ranking="component")` or `greedy_search(graph, ranking="balanced", route_by="sample")`. On the CLI a graph with coverage can use the following commands.

```bash
python -m bubbleblower.cli --cdbg input --out-dir local --search component
python -m bubbleblower.cli --cdbg input --out-dir protected --search balanced
python -m bubbleblower.cli --cdbg input --out-dir paired --search balanced --route-by sample
```

```mermaid
flowchart TD
    G["Current graph"] --> A["Classify and propose a legal edit"]
    A --> L["Rescore affected weak component with all its descendants"]
    L -->|Local gain passes| H{"Balanced mode?"}
    H -->|Yes| P["Check branching, breaks and isolated nodes"]
    H -->|No| V["Check global score"]
    P -->|Pass| V
    V -->|Pass| R["Rank survivors by adjusted local gain"]
    R -->|Accept best| G
```

At both gates the raw and posterior-adjusted gains must exceed `min_score_gain`, normally 0.001. The same [score terms](../src/bubbleblower/score.py) apply on each scope. Coverage fit is recalculated locally. Components use the underlying undirected connectivity. Scoring still respects orientation. The [parent scope](../src/bubbleblower/components.py) includes every child fragment even if an edit disconnects it. The next round computes a new partition. The classifier and graph-wide restrictions on free merges remain unchanged.

A caller can supply `candidate_trace=[]` and inspect the list after the run. This additionally computes global gains for local rejections. An edit's reason includes the accepted local and global gains. Reported state scores remain global.

**Balanced search.** Count connections beyond the first on each physical end, counting a matching reverse complement once. A split must reduce that sum. Reject a new isolated node or a new break or free end while the affected region still branches. Allow a fully resolved set of paths or rings. Compacting an entire line can legitimately leave one unitig. These are conservative tests. The one-ended split on `bubble_strain_2` opens another end while leaving a fork, so this mode keeps that bubble.

**Paired routing.** A named layer can match one link at one end to one at the other. The labels must form a complete bijection. Require one label per link, no repeated label on a side, consistent twins, and no self-loop. A child receives its two matched physical links. Group coverage uses both representative links, excluding their reverse records. Other layers follow the usual split policy. Missing or ambiguous assignments cannot create a pairing. The ordinary candidate remains subject to structural checks. This option is explicit and applies to direct balanced search. Bootstrap currently supports the unpaired modes only.

## Registered comparisons

Run from the [pinned environment](../README.md#install). Use the same MetaMetro 0.42.0 build in each comparison. The following commands produce 96 records, each with a trajectory, scores, structural counts, candidate checks and fingerprints.

```bash
for b in bubble_error_1 bubble_strain_2 bubble_nested_2 bubble_shared_2 bubble_reads_2 bubble_strain_3_n50 mock_bubble mock_chain; do
  for m in coverage multimodal; do
    python scripts/compare_component_search.py --bench "$b" --mode "$m" --layer composition
    python scripts/compare_component_search.py --bench "$b" --mode "$m" --layer composition --layer decaying
  done
done > comparison.jsonl
```

Use 60 edits, 500 unitigs, no time cutoff and no weak-link cuts to isolate pop, split and merge. The study compares deterministic searches. The 32 settings are repeated conditions on eight inputs. Some have no eligible edits. They are not independent samples of assembly quality.

* **Component.** All 32 final topology and evidence fingerprints matched ordinary greedy. With `composition` on `bubble_strain_3_n50` the first change in order occurred at edit 15 for coverage and 18 for multimodal. For B025S the initial local raw gain was −0.066886 while the global gain was +0.013521. Local ranking consistently declined the split that later lost global support in the [order audit](edit-order.md).
* **Balanced.** 30 of 32 matched ordinary greedy. Both differences were on `bubble_strain_2` with `composition`. No change in the 50-bubble graph corrected the classifier's previously identified false pops. A structural check alone cannot determine whether a removed branch was a real strain.
* **Coverage on 50 bubbles.** The 23 pops produced 23 complete paths containing 69 unitigs. The other 27 components still branched. Free ends stayed at 100, isolated units stayed at zero and excess connections fell from 110 to 64.
* **Connected nested example.** Both launches remain `none`. A single connected graph gives the same local and global scoring scope. Forcing a blocked edit is a separate experiment.

## Larger archived graph

Use the existing MetaMetro `phage_x10` export with its `coloured_cfa` and `cdbg` directories. The archived table `cdbg/links.tsv` has SHA-256 `27abd45e54d0fb3ea8463b8f9d3ffc88e8a5efa2b068c9c035c8c13ce57e61aa`. MetaMetro 0.42.0 loaded the export. Node coverage came from the CFA and link coverage followed the twin-symmetric split rule. This older export is a structural stress test with no independent join labels used here. It is separate from the registered comparisons.

```bash
python scripts/compare_component_search.py --archive "$ARCHIVE" --iterations 5 --max-instances 1200 --route-by sample > archive.jsonl
```

The input has 983 unitigs, 1,270 link records, 521 components, 506 isolated unitigs and 54 open ends on non-isolated units. The largest component contains 394 units. Raise the candidate ceiling to 1,200 in every arm so the 500-unitig default cannot suppress the comparison. Use the same coverage classifier and five-edit budget. No arm changed the isolate, open-end or component counts.

| Search | Edits | Simple bubbles | Superbubbles | Excess connections | Units in unambiguous walks of length ≥2 | Global score |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Input | 0 | 94 | 20 | 370 | 0 | −403.293 |
| Greedy | 5 | 85 | 28 | 380 | 20 | −332.259 |
| Component | 5 | 85 | 28 | 380 | 20 | −332.276 |
| Balanced | 0 | 94 | 20 | 370 | 0 | −403.293 |
| Balanced with sample pairing | 5 | 89 | 20 | 360 | 30 | −344.948 |

The first four moves agreed between global and local ranking. At step five both chose `u000446` but on different sides of two neighbouring bubbles. As a source its local and global raw gains were 12.53160 and 12.45949. As a sink they were 12.54288 and 12.44326. Both passed both gates. Global ranking chose the source and local ranking chose the sink. Both runs copied unassigned links and added two excess connections per split. At the initial state, unpaired balanced search rejected 3 of 126 proposals locally, 122 for lack of branch reduction and one for an extra break or open end. Pairing allowed five splits while reducing branching by two per step. No complete new line or circle emerged in five steps. The longest unambiguous stretch grew from one unitig to three with pairing, and to two without it.

The trace for paired routing contained 602 candidate evaluations. These are repeated observations across five rounds. 55 failed both score gates, 15 more failed the structural checks, and 532 passed all gates. No local winner needed the global veto in this sample. The [remote-isolates regression test](../tests/test_component_search.py) exercises that veto directly.

**Interpretation.** The global objective preferred a graph with more excess connections. Pairing improved local continuity but resolved fewer detected bubbles. The sample label does not prove common genome origin. Five steps do not establish convergence or biological accuracy. Most input nodes were already isolated, and the coverage launch offered splits and skips on the initial archive. These data do not establish an optimal mixture of operations. Keep both new modes opt-in.

## Reading the outputs

`structure.json` counts whole components, isolated units, physical free ends excluding isolates, branch excess, lines and circles. `contig_paths.tsv` describes maximal unambiguous stretches even inside branched components. A one-unitig stretch can have neighbours. Rows include traversal order, orientation and overlap to the next unitig. The last row of a circle points to the first. Sequence export consumes the closing overlap once. Missing overlaps permit topology inspection but block spelling that join.

The [manifest](../MANIFEST.md#from-contigs-to-bins) describes a later binning stage. These outputs do not assign bins or infer that a graph cycle represents a complete genome.
