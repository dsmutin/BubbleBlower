# What BubbleBlower should preserve

Two paths through an assembly graph can differ because of a sequencing error or because two strains share the surrounding sequence. A rule that always removes the less abundant path will sometimes erase a real strain.

**BubbleBlower should remove errors while preserving supported alternatives.** It tries reversible changes, evaluates their effect on the whole graph and keeps a record of the decision. Leaving a bubble in place is a valid outcome.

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

## Thirteen contracts

These are requirements for the design. The [implementation limits](#implementation-limits) below identify gaps in version 0.22.1.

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

* **Identity and reversal.** Reordering link IDs can change a signature. Numeric weights can disappear on merge. In-memory edits carry inverse data. The exported TSV history alone cannot reconstruct every prior state.
* **Search and reporting.** The default 500-unitig candidate limit can leave a graph unchanged. MCMC's last reported score and some edit counts can describe the trajectory beyond the selected graph. The scoring of interspecies bubbles remains an open question.
* **MetaMetro integration.** Some trial edits already call MetaMetro. Some split and duplication steps still allocate copies locally. The optional [GCN training path](src/bubbleblower/train_ml_launch.py) generates synthetic graphs and colour variants locally. Reusable training inputs, colour recipes and benchmark scoring belong upstream. The bundled checkpoint demonstrates synthetic training only.
* **Evaluation.** The [comparison runner](docs/assembler-comparison.md) mixes distinct input cohorts and scoring procedures. The offline contig scorer can credit one ambiguous fragment to several references. A matched comparison with metaSPAdes, MEGAHIT k21 and metaFlye remains open.

## Development order

1. Make graph identity, colour propagation, reversal and selected-state reporting reliable. Test invariance to ID renaming and withheld gold labels.
2. Report search limits and evaluate rare strains, similar coverage and misleading coverage on pinned builds. Test the scoring rule independently of the size limit.
3. Move remaining benchmark preparation and evaluation to MetaMetro. Compare post-search merging separately before making it part of the default search.
4. Evaluate held-out communities and matched assembler baselines. Choose defaults only after measuring the cost of lost alternatives.

[Usage](README.md) · [Implementation checklist](todo.md) · [Contribution guide](CONTRIBUTING.md) · [Run manifest](examples/half/manifest.yaml)
