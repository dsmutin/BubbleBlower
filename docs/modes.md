# Which mode should I use?

Choose the task first. The CLI controls how BubbleBlower searches a graph. The Python API also lets you choose a classifier, apply a fixed rule or ask about a specific junction. These controls have separate names and inputs.

## Select a task

| Goal | Start here | What to check |
| --- | --- | --- |
| Verify the installation | `bubbleblower --version`, then `bubbleblower` | The first reads the version. The second runs the bundled classification demo with MetaMetro. |
| Establish a score-driven baseline | `--search greedy` | Default search. Review accepted edits and the final graph score. |
| Find improvements within components | `--search component` | Local ranking with a global acceptance check. |
| Limit fragmentation | `--search balanced` | Compare branch excess, free ends and isolates with the original graph. |
| Favour longer unambiguous walks | `--search continuity` | Ranks by unresolved walks and branching. Can preview a split and an adjacent join together. |
| Compare competing improving edits | `--search beam` | Keeps a shortlist of states. A lower raw score blocks a step. |
| Explore a stochastic trajectory | `--search mcmc` | May accept a lower score. Inspect the returned graph separately from the last recorded state. |
| Estimate how often edits recur | `--bootstrap` with a search | Report the seed, axes, replicate count and layers. Recurrence measures stability. |
| Inspect a difficult junction | `junction_beam` or `sequence_search` in Python | Inspect the unmodified parent, selected edits and rejected alternatives. |
| Preserve alternative routes across a repeat | [`sequence_search(..., spanning=counts)`](repeat-aware.md) | Check protected neighbour pairs, the copy budget and the reason for abstention. Use `repeat_split` only for a one-step comparison without structural checks. |
| Compare launch classifiers | `mode=` in Python | Use the same input and search settings. Record the model and checkpoint. |

### CLI examples

Run from the [installed environment](../README.md#install). Set `CDBG` to a MetaMetro graph with coverage, and `OUT` to a writable results directory. Each method writes into its own directory.

```sh
bubbleblower --cdbg "$CDBG" --out-dir "$OUT/greedy" --search greedy
bubbleblower --cdbg "$CDBG" --out-dir "$OUT/continuity" --search continuity
bubbleblower --cdbg "$CDBG" --out-dir "$OUT/beam" --search beam
bubbleblower --cdbg "$CDBG" --out-dir "$OUT/stability" --search mcmc --bootstrap 20 --bootstrap-axes seed --bootstrap-seed 42
```

Pass `--cdbg` or `--out-dir` to invoke a search. With only `--search` the CLI runs the classification demo. An output directory without a graph uses the built-in strain bubble. The deprecated `--search none` maps to greedy. For an untouched control use the Python `retain` mode below.

The optional `--route-by sample` requires a matching observed namespace and either balanced or continuity search. It cannot be combined with bootstrap. Other bootstrap axes are `namespaces` and `reads`. Without input FASTQ files, the reads axis perturbs coverage. Do not describe that experiment as read resampling.

Review `structure.json` and `contig_paths.tsv` alongside `edit_history.tsv` and `state_scores.tsv`. A graph may remain unchanged when there is no eligible edit or the default 500-instance candidate limit applies. A higher internal score alone says little about correctness.

## Choose a launch classifier in Python

```python
from bubbleblower.pipeline import load_assembly
from bubbleblower.search import greedy_search

graph = load_assembly("path/to/cdbg")
baseline = greedy_search(graph, mode="coverage")
learned = greedy_search(graph, mode="gcn_numpy")
```

| Classifier | Evidence and model | Intended comparison |
| --- | --- | --- |
| `coverage` | Coverage-based posterior | Default reference when few layers are available |
| `multimodal` | Coverage plus colour, linkage and k-mer features when present | Test the contribution of additional observations |
| `gcn` or `gcn_numpy` | Bundled NumPy checkpoint | Reproduce the shipped classifier on the same features |
| `gcn_pyg` | Two PyG `GCNConv` layers with matching PyG weights | Evaluate a separately trained PyG classifier |

The classifier proposes a launch action. The search decides whether a graph edit is acceptable. PyTorch and PyG are required packages for every installation. Installing them does not change the default classifier or convert the NumPy checkpoint.

For the PyG classifier use a **separate** output directory and prefix. The training command uses the project's synthetic classification fixtures. Keep its artifacts outside the source tree.

```sh
python -m bubbleblower.train_ml_launch --backend pyg --epochs 200 --learning-rate 0.01 --seed 42 --out-dir "$OUT/pyg" --prefix launch_pyg
```

```python
import os
from pathlib import Path
from bubbleblower.ml_launch import load_launch_gcn
from bubbleblower.search import greedy_search

model = load_launch_gcn(Path(os.environ["OUT"]) / "pyg" / "launch_pyg.json")
result = greedy_search(graph, mode="gcn_pyg", ml_model=model)
```

Export `OUT` in the shell before running both examples. Never give the model gold taxonomy, reference labels or the expected action. Keep graph splits disjoint when assessing generalisation.

## Fixed controls and local probes

`bubbleblower.modes.resolve_mode(graph, mode)` returns a graph. Choose `retain` for an unchanged copy, `colour_pop` for a conservative same-colour low-coverage rule, `greedy` for the score baseline, or `kmer_divergence` and `colour_topology` for fixed graph heuristics. The separate `break_read_colour_chimeras` function operates on contig records and reads. It returns contigs.

For a **named two-sided junction**, start with an unambiguous mapping from the observed neighbours to the unitigs in this graph. All local probes are experimental Python APIs.

| Question | API | Inputs |
| --- | --- | --- |
| Which links should be assigned together? | `junction_beam(..., routing="exclusive")` | One focus ID and the original graph |
| Should one link go to several copies? | `junction_beam(..., routing="shared")` or `routing="mcts"` | Optional crossing support as **link ID pairs**. UCT acts within the initial split. |
| Can a later move recover a temporary loss? | `sequence_search(..., policy="beam")` or `policy="mcts"` | Required support as **neighbour unitig ID pairs**. Each tree edge is a whole edit. |
| Can the search preserve original length? | `sequence_search(..., objective="length")` | Optional soft `hints` use the same neighbour IDs. `allow_completed_components=True` can admit a finished line or circle beside a remaining fork under extra checks. |

```python
from bubbleblower.sequence_search import sequence_search

probe = sequence_search(graph, uid, policy="mcts", objective="length",
                        depth=6, budget=48, seed=42, support=required,
                        hints=optional, allow_completed_components=True)
```

Here `uid` names the focus, and `required` and `optional` are collections of opposite neighbour pairs. Empty collections give a topology-only comparison. Uncoloured adjacent joins require an explicit `allow_uncoloured=True`. Inspect `probe.selected` before interpreting the result. A value of `None` means that the parent was retained. A trace includes explored branches that did not win.

For a paired test, pass the frozen PyG checkpoint as `ml_model=model` to `sequence_search` and repeat with `ml_model=None`. The classifier orders moves where active bubble evidence exists. It cannot change the legal moves or the final acceptance checks. Compare `inference_states`, `reordered_states` and the selected paths. A model can change the order while leaving the endpoint unchanged.

[Reference validation](reference-replay.md) · [Search over edit sequences](sequence-search.md) · [Length accounting](trajectory-reward.md) · [Evidence and limitations](publication.md)
