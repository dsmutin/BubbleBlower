# Evidence for a BubbleBlower software paper

## Proposed scope

**BubbleBlower for reversible editing of coloured assembly graphs**

BubbleBlower evaluates alternative graph edits against a common starting graph. MetaMetro supplies the graph, observations and benchmark identities. BubbleBlower records reversible edits and compares local and global scores. Its targeted search can explore a sequence with an initially lower score, retain a better endpoint or keep the original graph. The experiments below measure launch classification, topological simplification and conservation of original sequence separately.

## Methods and reported observations

### Classifier verification

The required environment uses CPU PyTorch 2.13.0 and PyTorch Geometric 2.8.0.post1. A two-layer GCN predicts the launch action for a bubble. The [training code](../src/bubbleblower/train_ml_launch.py) constructs nine variants for each of 12 training seeds and six held-out seeds. Variants from the same seed stay in the same split. Offline labels come from the fixture generator. The classifier excludes designated ground-truth namespaces from its input channels. The [mode guide](modes.md) includes the command to reproduce the PyG run using seed 42, 200 epochs and a learning rate of 0.01.

The CPU run used 108 training graphs and 54 held-out graphs. It classified 2,687 of 2,700 held-out bubbles correctly (99.52%, macro-F1 0.9955). The rows below are offline labels. Columns are launch decisions.

| Reference | None | Merge | Split |
| --- | ---: | ---: | ---: |
| None | 1,638 | 12 | 0 |
| Merge | 0 | 750 | 0 |
| Split | 1 | 0 | 299 |

The target is the synthetic launch action. The benchmark does not test contig reconstruction or generalisation to independent communities. The 54 held-out graphs comprise variants of six source seeds. Treating every bubble as an independent replicate would understate uncertainty. The PyG run is separate from the bundled NumPy checkpoint.

### Graph editing

The [archived community study](trajectory-reward.md) used the same five MetaMetro community runs, a frozen cohort and paired searches from each original component. The earlier [assignment comparison](multik-search.md) scored candidate crossings before graph checks. The [trajectory comparison](sequence-search.md) scored selected endpoints after graph checks. These experiments answer different questions.

| Comparison | Unit | Observation |
| --- | --- | --- |
| Four edits, legacy versus length objective | 50 independent restarts in 41 distinct components | Deleted original unitig length fell from 390 to 86 bases. Resolved original length remained 391 bases. |
| Four edits, additional completion rule | Same restarts | Resolved original length rose to 772 bases. The extra completions occurred at degree five. |
| Six edits, legacy versus length plus completion | 30 restarts at degrees 6–8 | Both reduced excess branching by 190. The latter credited 504 bases to complete components and produced 152 more bases of excess copies. |

The completion exception was introduced after observing the earlier fragmentation veto. These analyses are exploratory. Each trial resets its component. Original unitig length counts input sequence before inter-unitig overlap trimming and credits an origin only once. The metric differs from the length of an output contig.

### Independent sequence evidence

The [reference replay](reference-replay.md) scores frozen outputs against the original simulator genomes. On the 50 previously studied junctions, the unchanged graph scored 0.731 micro-F1 for local sequence contexts. Under a matched budget, trajectory beam scored 0.455 and MCTS scored 0.464 without PyG or 0.467 with PyG. The classifier's synthetic launch accuracy does not transfer directly to path reconstruction. The five communities were used during development. Treat this as a separate source of labels on familiar inputs.

## Limits on interpretation

* The k=21, 39, 79 and 141 views share reads. All 16 evaluation pairs in the 50 trajectory trials also occur among the required guides. The three newly completed degree 6–8 sites have no k=141 witness.
* The component limit excludes 80 of 110 sites of degree 6–8. The 30 evaluated sites cannot represent the largest tangled components.
* Older launch modes and targeted probes have different move sets. Compare like-for-like search budgets before attributing a gain to a search algorithm.
* The available evidence does not establish improved biological assembly accuracy, general superiority over other assemblers or correct genome binning. Local sequence matches cannot determine long-range phasing. These claims require independent communities and whole-assembly evaluation.

## Reproducibility and availability

Record the code commit, MetaMetro SHA, Conda package list, model checkpoint and metrics, seeds, graph hashes, commands and all exclusions. The archives described in the linked studies require externally retained input graphs. A source checkout alone does not recreate those measurements. The synthetic training command can be run from the checked-out source and required environment.

For a submission, confirm the author list, affiliations, corresponding author, funding, contributions, data licences and permissions for any redistribution of archived inputs. Supply persistent identifiers for the archived release and data when they exist. The repository uses the MIT licence for BubbleBlower. Cite the exact software revision with [CITATION.cff](../CITATION.cff) and cite [PyTorch](https://papers.nips.cc/paper_files/paper/2019/hash/bdbca288fee7f92f2bfa9f7012727740-Abstract.html) and [PyG](https://arxiv.org/abs/1903.02428) for the corresponding implementation. [BibTeX](../cite/tools.bib) is available.
