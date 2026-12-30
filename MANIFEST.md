# What BubbleBlower should preserve

Two paths through an assembly graph can differ because of a sequencing error or because two strains share the surrounding sequence. A rule that always removes the less abundant path will sometimes erase a real strain.

**BubbleBlower should remove errors while preserving supported alternatives.** It tries reversible changes, evaluates their effect on the whole graph and keeps a record of the decision. Leaving a bubble in place is a valid outcome.

## What a resolved graph should look like

A linear or circular molecule provides a useful ideal for each sufficiently supported path. A genome can span several molecules. An assembly can also stop at a repeat, at a break in coverage or at a genuine alternative. Keep a supported fork when no proposed route is justified.

```mermaid
flowchart LR
    subgraph A["Resolved paths"]
      L1((1)) --> L2((2)) --> L3((3))
      C1((4)) --> C2((5)) --> C3((6)) --> C1
      P((7))
    end
    L3 -. selected evidence .-> B["Candidate genome bin"]
    C3 -. selected evidence .-> B
    P -. insufficient evidence .-> U["Unassigned"]
```

Count physical ends after pairing reverse-complement records. A complete line has two open ends and no branch. A circle has none open and has one neighbour at each end. Report an isolated unitig separately. A long isolated sequence may itself be a complete contig. Track newly isolated sequences and breaks separately from those already present on input.

**Prefer continuity with evidence.** A pop must justify the loss of a branch. A split must explain which connections travel together. A merge must preserve sequence, orientation, overlap and the evidence carried by its members. A graph can lose simple bubbles while gaining forks or superbubbles. Inspect all three, together with free ends, isolates and the fraction of units on complete lines and circles. No prescribed ratio of pops, splits and merges applies to every input.

The [walk extractor](src/bubbleblower/structure.py) follows an adjacency only when it is unique on both physical ends. It records each unambiguous stretch, ring or single unitig in `contig_paths.tsv`. A single-unitig stretch bounded by forks still has neighbours. It is different from an isolated component. A circle is a candidate circular contig, subject to closure evidence. Sequence export requires known overlaps, including the closing join.

### From contigs to bins

This is a downstream design goal. BubbleBlower currently writes paths and topology summaries. It does not assign genome bins.

* Keep one candidate contig per line or circle. Retain unresolved stretches and isolated sequences with their own identifiers. A bin can contain several contigs and points without adding any assembly edge between them.
* Select evidence by **namespace and purpose**. An observed taxonomic profile, for example `kraken2`, `kaiju` or `metax`, may support common origin when the label resolution and confidence warrant it. A common higher taxon alone cannot distinguish genomes. Keep weak, conflicting or missing evidence unassigned.
* Aggregate profiles by covered sequence length and the layer's measurement policy. Preserve the source graph and the graph immediately before each split as possible sources of guidance. Attribute shared sequence to its original members so copying a label cannot manufacture independent votes.
* Nodes of one genome may have different degrees, lie in different components and occupy different positions. Use connectivity and read support as corroboration. Do not require positional similarity. A layer useful for routing paths may be unsuitable for binning. Evaluate bins against withheld MetaMetro truth only after assignments are fixed.

## One graph, two responsibilities

[MetaMetro](https://github.com/dsmutin/metaMetro) owns assembly import, graph representations, mappings, colour definitions, benchmark builds, reference labels and benchmark evaluation. BubbleBlower owns the search over possible edits. The same search should work wherever MetaMetro can supply the required topology, sequences, colours and evidence. Each assembly backend still needs its own validation.

```mermaid
flowchart LR
    A["MetaMetro build"] --> B["Compacted graph, coverage and input colours"]
    B --> C["BubbleBlower search"]
    C --> D["Selected graph and history"]
    D --> E["Benchmark evaluation"]
    A -. "Independent labels" .-> E
    D --> F["Downstream analysis"]
```

The CFA records the original graph. The compacted graph (CDBG or ToCUMG) retains its mapping to that source. A coloured graph tensor (CGT) is a view for a model. Apply topology changes to the graph and rebuild the view when needed.

Reference labels enter evaluation only after the result is fixed. Withholding or permuting them must leave inference unchanged. This includes node and edge features, colour channels, weights and edit selection. Use the original read assignment table for read-level evaluation. Missing assignments must remain visible.

## How a decision is made

```mermaid
flowchart TD
    G["Current graph"] --> D["Detect bubbles and collect evidence"]
    D --> H["Estimate error, strain or other"]
    H --> L{"Launch rule"}
    L -->|merge| P["Pop or merge"]
    L -->|split| S["Separate copies"]
    L -->|none| N["Skip this bubble"]
    G --> X["Other eligible merges and link cuts"]
    P --> V["Validate edits and score the whole graph"]
    S --> V
    X --> V
    V --> Q{"Search decision"}
    N --> Q
    Q -->|Continue| G
    Q -->|Stop| R["Return the selected state and history"]
```

The classifier estimates what produced a bubble. The launch rule restricts the edits to consider. The search decides whether to take a step. An independent evaluator measures whether the result improved.

The [default rule](src/bubbleblower/classify.py) tries `merge` when the error probability reaches 0.6. For a strain call at or above 0.6, it tries `split` if every branch has colours and no colour is common to all branches. Otherwise it returns `none`. A separate [link-cut rule](src/bubbleblower/search.py) can propose removing a weak connection even when no bubble is present.

**Example.** Run the default coverage classifier on MetaMetro's `bubble_strain_2`. With `composition` alone, the branches have disjoint colour sets. Greedy search splits the shared source. With `composition` and `decaying` together, a shared colour prevents that split. The classifier calls the bubble `strain` in both runs. Both results retain the two branch sequences.

```mermaid
flowchart LR
    subgraph Before["Shared source"]
        direction LR
        S((S)) --> A((A)) --> T((T))
        S --> B((B)) --> T
    end
    subgraph After["Two instances of S"]
        direction LR
        S1((S1)) --> A1((A)) --> U((T))
        S2((S2)) --> B1((B)) --> U
    end
    Before -->|split| After
```

S1 and S2 carry the same sequence but connect to different paths. A sequence hash identifies sequence content. An instance ID identifies a particular occurrence. Its lineage explains how it got there.

<details>
<summary>Reproduce the two decisions and an error control</summary>

Run from the [activated checkout](README.md#install) with MetaMetro 0.42.0. The loader uses MetaMetro to prepare missing builds.

```python
from bubbleblower.bench_input import load_bench_graph
from bubbleblower.search import greedy_search

for bench, layers in [
    ("bubble_strain_2", ("composition",)),
    ("bubble_strain_2", ("composition", "decaying")),
    ("bubble_error_1", ("composition",)),
]:
    _, graph = load_bench_graph(bench, namespaces=layers)
    run = greedy_search(graph, mode="coverage", max_iterations=5)
    print(bench, layers, [d.action for d in run.launch_decisions],
          [edit.edit_type for edit in run.edits])
```

In the error control, `merge` opens a family of candidates and the accepted edit is a `pop`. Compare the edits within each run. Changing the colour layers changes the scale of the score.

</details>

## Which edit goes first?

In [search](src/bubbleblower/search.py), a step starts from the current graph. Detect the bubbles again after accepting a change. Scores from two different parent graphs do not rank local candidates by themselves. Compare each child with its own parent.

| Candidate | How BubbleBlower chooses the target |
| --- | --- |
| Pop | Take the branch with the lowest arithmetic mean coverage over its internal unitigs. For a direct branch use link coverage. The first minimum in branch order wins. A nonpositive minimum prevents the proposal. |
| Split | Try both shared ends separately. Group the first link of each branch at the source, or the last at the sink. Move a stored reverse twin with its link. Copy each remaining incident link to every child. |
| Parallel merge | Compare single-unitig branches with equal strand, identical oriented sequence and equal overlap profiles. Require compatible incident links and matching member boundaries. Keep the first instance in the pair. |
| Adjacent merge | Try a forward link with known overlap, a unique exit and a unique entrance. Validate the matching sequence and the reverse strand. Search also tries adjacent merges outside bubbles if every launch is `merge` or there are no bubbles. |

### Junctions with many neighbours

A high degree signals uncertainty. For `b` branches at a junction with `d` distinct physical connections, ordinary copying creates `b + b(d − b)` contacts in the absence of self-loops and repeated neighbours. A ten-link junction participating in a two-branch bubble can therefore end up with 18 contacts across two copies.

The separate [junction probe](docs/junction-search.md) can test several two-sided distributions at an explicitly selected node, including nodes outside launched bubbles. It keeps temporary losses private, compares a new join or a second nearby split against the original parent, and retains the parent when no complete endpoint qualifies. It preserves the current layer contracts. Never count copied observations as independent evidence. A second k from the same run can reveal a contradiction or leave several alternatives plausible. Lack of a later match is insufficient grounds for deleting a branch. Neither the probe nor its experimental learned ranking changes the automatic launch rule.

The [multi-k search](docs/multik-search.md) can assign an ungrouped physical link to selected copies. An explicit `share_to` map must cover every leftover link exactly once, with its reverse twin implicit. The receiving copies divide the link's coverage and proportional layer weights among themselves. A copied categorical observation still has one origin. Keep the parent if a proposed partition drops a required guide crossing or fails the graph checks. Treat observations across k from the same reads as correlated. Report the cost in extra links and the frequency of declining an edit alongside retained crossings.

The [sequence probe](docs/sequence-search.md) can retain a temporarily worse split, pop or adjacent merge in a private trajectory. Count the moves and every attempt, including rollout moves. Apply the structural and score checks to any candidate stopping point relative to the original graph. Follow the initial neighbours through copies and ordered joins before checking required crossings. Keep all inverse edits together. With no acceptable endpoint return the parent. Topology-only joins on graphs without a colour dictionary require explicit opt-in and must never manufacture colours.

The optional [length objective](docs/trajectory-reward.md) measures original unitig length in complete lines and circles. Credit an origin only once, and only if all its live occurrences are in complete components. Track lost origins and excess copies separately across joins. Required guide crossings remain mandatory. A soft hint is a positive observation, with no penalty for a pair that was never observed. The opt-in completion rule can admit a new complete component beside a remaining fork only under the documented fragmentation and conservation checks.

### The simplest split

Read `split_priority` in the reason column of `edit_history.tsv` from left to right. Smaller wins at the first difference.

1. **Extra links.** Each unassigned incident link creates one extra link per additional child. Count stored links, including reverse records. A twin moved with a branch costs no extra copy.
2. **Copies.** Count the branch groups.
3. **Ambiguous branches.** Count groups whose endpoint link carries no colour of the parent exclusive to that group. A missing label gives no evidence for separation. This looks only at the endpoint. The launch rule uses whole paths.
4. **Flow mismatch.** Divide the absolute difference between parent coverage and summed group coverage by the larger of the two. Two zeros give zero.

The priority orders the ends before scoring and breaks exact ties between split proposals in greedy and beam search. In the default greedy search a better adjusted score still wins. Equal keys retain enumeration order, usually source first within one bubble. A deadline can truncate enumeration.

| Strategy | Selection in one round |
| --- | --- |
| Greedy | Require raw gain above `min_score_gain` (default 0.001), then maximise adjusted gain above that threshold. Default limits include 20 rounds, 500 unitigs per candidate and 90 seconds. |
| Beam | Keep parents in the pool. Admit children that exceed the raw gain threshold and rank by child score plus adjustment. Keep up to the beam width. |
| MCMC | Sample uniformly from the enumerated proposals with a seeded generator. Accept nonnegative raw gain, otherwise compare a uniform draw with `exp(max(adjusted_gain, -700))`. Return the best state visited. Simplicity does not change sampling probabilities. |

Under the default launch rule the adjustment is `6 × (p_error − p_strain)` for a pop, `2 × p_strain` for a split and zero for either merge. A weak-link cut has its own cost. Exact ties between other candidates depend on enumeration order. The [graph-only debubblers](src/bubbleblower/debubblers.py) have a separate loop. They act on the first eligible bubble and can split both ends in one pass.

### Local ranking with a global check

The default remains global greedy search. Three experimental [search modes](src/bubbleblower/search.py) recompute weak components after each accepted change. Direction matters for the score even though a link connects its endpoints for component membership.

1. Score the parent component, then all its surviving and newly created unitigs together. If the edit separates the component, every fragment stays in this comparison. Refit the coverage model on that scope.
2. In `component` mode require raw and adjusted local gain to exceed the minimum. Apply the same two gates to the entire graph. Rank survivors by adjusted local gain and retain the whole-graph score in history. If the local favourite fails globally, the next eligible move can win.
3. In `balanced` mode also reject a new isolate, a split that fails to reduce physical branching, or a new break or open end while the affected region still branches. Compacting a complete line into one unitig is allowed. Branching is the sum of connections beyond the first on each physical end.
4. With `--route-by sample` in `balanced` or `continuity`, try pairing incoming and outgoing links instead of copying the opposite side. Require the same distinct set of single labels on the two sides, one physical connection per label per side, consistent reverse twins and a complete assignment. Otherwise the ordinary proposal still faces the structural checks. This option routes links only. It never infers a bin or turns an input label into ground truth.

5. In [`continuity` mode](docs/continuity.md), count maximal unambiguous walks that still belong to branched components. Reject increases. Among eligible candidates prefer the greatest decrease, then the largest reduction in physical branch excess, then the highest adjusted local gain. Keep the `balanced` checks and the original local and global score thresholds.

### One split and one adjacent merge

Only `continuity` previews this pair. A split launch may expose a forward join on a previously branched physical end. Try contracting that join on a private copy even when the split alone loses score. Require one new copy, one external neighbour, unique physical ends, a recorded overlap and all ordinary adjacent merge checks. Respect the instance limit at the intermediate state. A blocked launch stays blocked.

Compare the finished pair with the original parent in both scoring scopes. Charge the split adjustment once. Require a strict reduction in physical branch excess. Apply each layer's split policy first and its adjacent merge policy second. Routing never changes the layer policies. Keep both primitive proposals, in order, and invert them in reverse order. A `split_merge` counts as one accepted state transition and two primitive operations. The standalone split competes separately under all its usual checks.

See the [component comparison](docs/component-search.md) and [continuity comparison](docs/continuity.md) for controlled runs and limitations.

## Colour contracts

MetaMetro supplies the palette and the [namespace policies](https://github.com/dsmutin/metaMetro/blob/6eebd9a/src/metametro/contracts/colouring.py). A colour ID identifies a particular label in that palette. Equal text in two namespaces does not make the labels interchangeable. A branch collects the union of IDs on its internal unitigs and links. The strain gate checks that every set is nonempty and their **total** intersection is empty. With three paths, two may still share a colour.

| Observation | Pop | Split into copies | Parallel merge | Adjacent merge |
| --- | --- | --- | --- | --- |
| Categorical labels such as `sample`, `accession`, `kraken2`, `kaiju`, `metax` and `decaying` | Remove deleted targets only | Copy the set | Union | Union |
| Discrete bins such as `composition`, `coverage` and `entropy` | Same | Copy the bin IDs | Union | Union |
| Confidence attached to a label with the union policy | Same | Copy the observed value | Maximum per ID | Maximum per ID at unitig level |
| Numeric weight with `WEIGHTED_POLICY` | Same | Multiply by each group's coverage share | Sum per ID, capped at 1 | Average per ID weighted by input sequence lengths |

**Resolving a layer.** [ColourTransfer](src/bubbleblower/colour_policy.py) looks up a graph-specific override, then calls MetaMetro's `namespace_policy`. An unfamiliar namespace defaults to categorical. A number in a label, a bin named `coverage` or a weight file alone does not opt a layer into proportional splitting. Callers can supply a MetaMetro policy for a particular input before search.

```python
from metametro.contracts.colouring import WEIGHTED_POLICY

# Use the actual namespace of the numeric layer declared by the producer.
graph.colour_policies[namespace] = WEIGHTED_POLICY
```

**What survives.** A pop removes the path, incident links and reverse twins. It leaves the surviving endpoints and their measurements intact. A split keeps the parent IDs on each copy. A named link takes its weights with it. For copied links and members, group coverages 30 and 90 turn a proportional weight of 0.8 into 0.2 and 0.6. A zero group gets zero when another has support. If all groups have zero coverage the fallback is equal shares. Missing measurements stay absent. Explicit masks or per-copy weights in `split_instance` remain available to a caller that knows the partition.

**Where values live.** `graph.colour_weights` stores optional in-memory unitig observations. `color_weights.tsv` stores observations on individual CFA members and edges. Keep these channels separate. Adjacent compaction retains the constituent observations, including the link that becomes internal. Parallel merging matches member positions and collapsing links. Dividing a unitig at a member boundary is a separate operation from making copies. In-memory overrides and unitig weights must be supplied again after loading a CDBG.

**How the score uses colours.** An automatic split records its copies in `bubbleblower_split_families` in CDBG metadata. For a copied label, a sibling's surviving link can support the same oriented end. Removing that last supporting link still costs score. Explicit partitions, proportional layers and unrelated repeated sequences do not share this support. The default objective counts unsupported labels by coverage. It does not interpret numeric weights as calibrated probabilities.

## When order matters

```mermaid
flowchart LR
    G["S → A or B → T"] -->|Split S| P["S1 → A → T and S2 → B → T"]
    G -->|Split T| Q["S → A → T1 and S → B → T2"]
    P --> L["0 bubbles, 0 forks"]
    Q --> R["0 bubbles, 1 fork"]
```

In the [order tests](tests/test_edit_order.py), popping two disjoint branches in either order leaves the same paths, coverages and labels. Splitting opposite ends of one bubble instead gives the two different graphs above. On this fixture both improve the score and splitting the source improves it more.

Even the same final sequence can carry different evidence. In the [three-unitig test](tests/test_search.py), each sequence has length 8 and the weights are 0.1, 0.5 and 0.9. With zero overlap, both merge orders give 0.50. With overlap 4, the first merged sequence has length 12. Merging left first gives 0.54 and right first gives 0.46. Each pair follows the length rule. The rule does not retain the sum of original lengths across overlapping joins.

On MetaMetro's 50-bubble graph with `composition`, all 23 eligible first pops converged to one result. Taking the eligible split first left a second topology. After 19 pops the same split's raw gain changed sign because the coverage model is fitted across the entire graph. A local priority cannot predict that change. See the [edit-order audit](docs/edit-order.md) for reproduction commands, the connected example and limits.

Compare topology, lineage and observations independently of generated IDs. Keep blocked first moves separate from accepted alternatives. Treat a budget stop or ambiguous correspondence as insufficient evidence of convergence.

## Thirteen contracts

These are requirements for the design. The [implementation limits](#implementation-limits) below identify gaps in version 0.31.0.

| Contract | What a caller should be able to rely on |
| --- | --- |
| [BB-1 · Input](src/bubbleblower/graph.py) | Validate identifiers, orientations, links, mappings, selected layers and coverage before search. Keep the original graph intact. |
| [BB-2 · Detection](src/bubbleblower/detect.py) | Describe a bubble by its oriented endpoints and alternative paths. Recompute affected bubbles after an edit. Renaming links must preserve the bubble signature. |
| [BB-3 · Evidence](src/bubbleblower/features.py) | Extract coverage, sequence, topology, colours and available read evidence without changing the graph. Distinguish missing observations from zero. |
| [BB-4 · Classification](src/bubbleblower/classify.py) | Keep the model version, confidence and hypothesis separate from the proposed action. The classifier cannot delete a path. |
| [BB-5 · Edits](src/bubbleblower/edits.py) | Record sources, targets, reason and inverse data. A pop removes a branch. Duplication creates a new instance. A link cut preserves both endpoints. |
| [BB-6 · Split](src/bubbleblower/edits.py) | Partition connections and keep parentage. Follow the layer's split policy. Copy categorical or discrete labels where required and apportion weighted evidence without double counting. |
| [BB-7 · Merge](src/bubbleblower/edits.py) | Coalesce compatible copies of an identical sequence. For adjacent unitigs, respect orientation and overlap. Union categorical labels and use length weighting where the numeric policy requires it. |
| [BB-8 · State](src/bubbleblower/search.py) | Associate each state with its parent, graph, current bubbles, score components and path of edits. Keep trial changes isolated. Represent accepted graph changes through MetaMetro's `EditProposal` interface. |
| [BB-9 · Score](src/bubbleblower/score.py) | Compare evidence across the whole graph. Charge for extra instances, links, forks and link cuts. Keep the contribution of each term inspectable. |
| [BB-10 · Search](src/bubbleblower/search.py) | Allow different search strategies to share the graph and edit API. Identify the selected state separately from the last visited state. |
| [BB-11 · Stopping](src/bubbleblower/search.py) | Distinguish no valid move, insufficient improvement and a size, iteration or time limit. A limit can stop evaluation before any edit is scored. |
| [BB-12 · Output](src/bubbleblower/report.py) | Write the selected CDBG with coverage in `resolved/`. Explain decisions in `bubble_results.tsv`, transitions in `edit_history.tsv` and scores in `state_scores.tsv`. All summaries must refer to the selected state. |
| [BB-13 · Reversal](tests/test_edit_proposal.py) | Applying an edit and its inverse must restore sequences, oriented connectivity, colours, coverage and provenance. Compare graph content independently of row order. |

## Three tests of a result

**Did the search improve its objective?** The base score combines coverage fit, flow balance, colour consistency and attached read support, with penalties for forks and graph size. Search also charges for cuts. Greedy and beam search require an improving candidate relative to its parent. MCMC can accept a worse move and returns the best state visited. None of these strategies guarantees a global optimum.

**Does the decision recur?** [Bootstrap](src/bubbleblower/bootstrap.py) reports the fraction of replicates containing an edit, junction or contig. Record the axes, seeds, number of replicates, layers and available reads. The `reads` axis resamples supplied reads or perturbs coverage when FASTQ input is absent. Those experiments answer different questions.

**Was the change correct?** Use independent MetaMetro truth. On labelled bubbles, report errors removed and missed alongside genuine alternatives lost and retained. The local `amber_f1` field scores classification or resolution depending on the table. Name that task and its denominator. Check sequence lineage when a merge changes an identifier.

For assembler comparisons, pair each method with its baseline on the same reads, references and assembly stage. Separate short-read and long-read experiments. Freeze input identity, commands, versions, seeds, scoring rules and timing boundaries. Report misassemblies, mismatches per 100 kbp, contig F1, N50, runtime and eligible counts. A longer contig can still join the wrong paths. Show missing results and their causes.

## Implementation limits

* **Identity and reversal.** Reordering link IDs can change a signature. Overlapping joins can produce different numeric weights in different orders. In-memory edits carry inverse data. The exported TSV history alone cannot reconstruct every prior state.
* **Search and reporting.** The default 500-unitig candidate limit can leave a graph unchanged. MCMC's last reported score and some edit counts can describe the trajectory beyond the selected graph. The scoring of interspecies bubbles remains an open question.
* **MetaMetro integration.** Some trial edits already call MetaMetro. Some split and duplication steps still allocate copies locally. PyTorch and PyG are required runtime dependencies. The [GCN training path](src/bubbleblower/train_ml_launch.py) generates synthetic graphs and colour variants locally. Reusable training inputs, colour recipes and benchmark scoring belong upstream. The bundled checkpoint demonstrates synthetic training only.
* **Evaluation.** The [comparison runner](docs/assembler-comparison.md) mixes distinct input cohorts and scoring procedures. The offline contig scorer can credit one ambiguous fragment to several references. A matched comparison with metaSPAdes, MEGAHIT k21 and metaFlye remains open.

## Development order

1. Make graph identity, colour propagation, reversal and selected-state reporting reliable. Test invariance to ID renaming and withheld gold labels. Compare alternative first edits on overlapping bubbles and retain original length totals for order-independent numeric aggregation where the upstream contract permits it.
2. Report search limits and evaluate rare strains, similar coverage and misleading coverage on pinned builds. Test the scoring rule independently of the size limit.
3. Move remaining benchmark preparation and evaluation to MetaMetro. Compare post-search merging separately before making it part of the default search.
4. Evaluate held-out communities and matched assembler baselines. Choose defaults only after measuring the cost of lost alternatives.

[Usage](README.md) · [Implementation checklist](todo.md) · [Contribution guide](CONTRIBUTING.md) · [Run manifest](examples/half/manifest.yaml)
