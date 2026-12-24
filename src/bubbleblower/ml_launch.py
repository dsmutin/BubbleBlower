"""Trained ML launch criterion on a MetaMetro CGT (NumPy GCN / PyG GCN).

Training and inference are separate. :func:`train_launch_gcn` fits a
:class:`LaunchGcnModel` on training CGTs whose node labels are offline
training targets. The fitted weights, the training-set feature scaling, and
the training metadata are saved as JSON (:func:`save_launch_gcn`). A default
pretrained checkpoint ships in ``bubbleblower/data/launch_gcn_v1.json``.

Inference (:func:`infer_launch_gcn`, used by :func:`classify_bubbles_gcn` and
by ``search`` with ``mode='gcn'``) is a forward pass with frozen weights. It
never trains, never reads ``cgt.node_labels``, and never mutates the CGT.

The CGT is built leak-free: ground-truth colour namespaces (``taxon``,
``truth``, ``gold``, ``target``, ``expected_action``, ``ground_truth``,
``reference``, ``genome_label``, ``species``, ``taxid``, plus any caller
``gold_namespaces``) are removed before tensorisation, so they cannot reach
``X_node``, ``X_edge``, ``C_node``, or ``C_edge``. The result is checked with
``metametro.bench.leakage.assert_cgt_no_target_leak``.
"""

from __future__ import annotations

import copy
import json
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path
from typing import Any

import numpy as np

from metametro.bench.leakage import assert_cgt_no_target_leak
from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.errors import ContractError
from metametro.formats.cdbg.model import Cdbg
from metametro.formats.cgt.model import Cgt
from metametro.formats.cgt.validator import validate_cgt

from bubbleblower.classify import LaunchDecision, Posterior, choose_launch_action
from bubbleblower.detect import Bubble
from bubbleblower.features import BubbleFeatures, extract_features
from bubbleblower.graph import AssemblyGraph

ACTION_TO_LABEL: dict[str, int] = {"none": 0, "merge": 1, "split": 2}
LABEL_TO_ACTION: dict[int, str] = {0: "none", 1: "merge", 2: "split"}
CLASS_NAMES: tuple[str, ...] = ("none", "merge", "split")

FORBIDDEN_COLOUR_NAMESPACES: frozenset[str] = frozenset(
    {
        "taxon",
        "truth",
        "gold",
        "target",
        "expected_action",
        "ground_truth",
        "reference",
        "genome_label",
        "species",
        "taxid",
    }
)

NODE_FEATURE_NAMES: tuple[str, ...] = (
    "log_length",
    "gc",
    "log_coverage",
    "in_degree",
    "out_degree",
    "in_bubble",
    "branch_cov_ratio",
    "branch_colours_equal",
    "branch_colours_disjoint",
)

EDGE_FEATURE_NAMES: tuple[str, ...] = (
    "log_coverage",
    "overlap",
)

GCN_MODES: dict[str, str] = {
    "gcn": "numpy",
    "gcn_numpy": "numpy",
    "gcn_pyg": "pyg",
}

MODEL_FORMAT = "bubbleblower.launch_gcn"
MODEL_FORMAT_VERSION = 1
DEFAULT_MODEL_RESOURCE = "launch_gcn_v1.json"
PYG_HIDDEN = 8

# Representation blocks: self, outgoing-neighbour mean, incoming-neighbour
# mean (each F_node wide), then the incident-edge mean (F_edge wide).
_NODE_BLOCKS = 3


def _gc_fraction(sequence: str) -> float:
    if not sequence:
        return 0.0
    upper = sequence.upper()
    return (upper.count("G") + upper.count("C")) / len(upper)


def _forbidden_namespaces(gold_namespaces: Iterable[str] | None) -> frozenset[str]:
    extra = {str(name).strip().lower() for name in (gold_namespaces or ()) if str(name).strip()}
    return FORBIDDEN_COLOUR_NAMESPACES | frozenset(extra)


def _is_forbidden_namespace(namespace: object, forbidden: frozenset[str]) -> bool:
    folded = str(namespace or "").strip().lower()
    if not folded:
        return False
    if folded in forbidden:
        return True
    # Compound names such as ``taxon_gold`` or ``reference:x`` are gold too.
    separators = folded.replace(":", "_").replace("-", "_").replace(".", "_")
    parts = {part for part in separators.split("_") if part}
    if parts & forbidden:
        return True
    # Multi-word gold names (``ground_truth``, ``expected_action``) as substrings.
    return any(token in folded for token in forbidden if "_" in token)


def _forbidden_color_ids(cdbg: Cdbg, forbidden: frozenset[str]) -> set[int]:
    return {
        int(row["color_id"])
        for row in (cdbg.colors or [])
        if _is_forbidden_namespace(row.get("namespace", ""), forbidden)
    }


def _strip_target_colours(cdbg: Cdbg, gold_namespaces: Iterable[str] | None = None) -> Cdbg:
    """Return a CDBG view free of forbidden/gold colour namespaces without mutating input."""
    forbidden_ids = _forbidden_color_ids(cdbg, _forbidden_namespaces(gold_namespaces))
    if not forbidden_ids:
        return cdbg
    cleaned = copy.deepcopy(cdbg)
    cleaned.colors = [
        row for row in (cleaned.colors or []) if int(row["color_id"]) not in forbidden_ids
    ]
    for unitig in cleaned.unitigs:
        unitig.color_ids = [cid for cid in unitig.color_ids if cid not in forbidden_ids]
    for link in cleaned.links:
        link.color_ids = [cid for cid in link.color_ids if cid not in forbidden_ids]
    for attr in ("internal_edges", "edge_mapping"):
        for edge in getattr(cleaned, attr, None) or ():
            if hasattr(edge, "color_ids") and edge.color_ids is not None:
                edge.color_ids = [cid for cid in edge.color_ids if cid not in forbidden_ids]
    for row in cleaned.mapping:
        row.color_ids = [cid for cid in row.color_ids if cid not in forbidden_ids]
    if getattr(cleaned, "color_weights", None) is not None:
        cleaned.color_weights = [
            row
            for row in cleaned.color_weights
            if int(row.get("color_id", -1)) not in forbidden_ids
        ]
    return cleaned


def _clean_graph(
    graph: AssemblyGraph, gold_namespaces: Iterable[str] | None = None
) -> AssemblyGraph:
    """Copy ``graph`` without gold colour layers. The input is never mutated.

    ``colour_weights`` (#281) are kept, minus weights of forbidden colour ids.
    """
    forbidden_ids = _forbidden_color_ids(graph.cdbg, _forbidden_namespaces(gold_namespaces))
    cleaned_cdbg = _strip_target_colours(graph.cdbg, gold_namespaces)
    original = graph.colour_weights or {}
    weights = {
        unitig_id: {
            int(cid): float(w) for cid, w in per_colour.items() if int(cid) not in forbidden_ids
        }
        for unitig_id, per_colour in original.items()
    }
    weights = {unitig_id: per_colour for unitig_id, per_colour in weights.items() if per_colour}
    if cleaned_cdbg is graph.cdbg and weights == original:
        return graph
    return AssemblyGraph(
        cdbg=cleaned_cdbg,
        node_coverage=dict(graph.node_coverage),
        link_coverage=dict(graph.link_coverage),
        lineage=copy.deepcopy(graph.lineage),
        read_support=dict(graph.read_support),
        colour_weights=weights,
        coverage_source=graph.coverage_source,
    )


def build_launch_cgt(
    graph: AssemblyGraph,
    bubbles: Sequence[Bubble],
    *,
    node_labels: Mapping[str, int] | Sequence[int] | np.ndarray | None = None,
    gold_namespaces: Iterable[str] | None = None,
) -> tuple[Cgt, dict[str, BubbleFeatures]]:
    """Build a target-leak-free MetaMetro ``Cgt`` for GCN launch classification.

    ``X_node`` and ``X_edge`` contain only sequence, coverage, topology, and
    non-target bubble structure features (raw values; the trained model applies
    its own training-set scaling). Gold/target colour namespaces are stripped
    before tensorisation so neither ``X_node``/``X_edge`` nor
    ``C_node``/``C_edge`` can leak evaluation taxids.

    ``node_labels`` is only for offline training targets. When it is ``None``
    (inference), ``cgt.node_labels`` stays ``None``: no heuristic labels are
    written. Neither ``graph`` nor its CDBG is mutated.
    """
    clean = _clean_graph(graph, gold_namespaces)
    cdbg = clean.cdbg

    in_deg: dict[str, int] = {unitig.unitig_id: 0 for unitig in cdbg.unitigs}
    out_deg: dict[str, int] = {unitig.unitig_id: 0 for unitig in cdbg.unitigs}
    for link in cdbg.links:
        if link.source in out_deg:
            out_deg[link.source] += 1
        if link.target in in_deg:
            in_deg[link.target] += 1

    bubble_feats: dict[str, BubbleFeatures] = {}
    unitig_bubble_stats: dict[str, tuple[float, float, float, float]] = {}
    for bubble in bubbles:
        feats = extract_features(clean, bubble)
        bubble_feats[bubble.bubble_id] = feats
        eq_flag = 1.0 if feats.colours_equal else 0.0
        disj_flag = 1.0 if feats.colours_disjoint else 0.0
        has_interior = False
        for branch in bubble.branches:
            for uid in branch.path:
                has_interior = True
                unitig_bubble_stats[uid] = (1.0, feats.coverage_ratio, eq_flag, disj_flag)
        if not has_interior and bubble.source in in_deg:
            unitig_bubble_stats.setdefault(
                bubble.source, (1.0, feats.coverage_ratio, eq_flag, disj_flag)
            )

    ordered = sorted(cdbg.unitigs, key=lambda unitig: unitig.unitig_id)
    rows: list[list[float]] = []
    for unitig in ordered:
        uid = unitig.unitig_id
        cov = float(clean.node_coverage.get(uid, 0.0))
        in_b, cov_ratio, eq_f, disj_f = unitig_bubble_stats.get(uid, (0.0, 1.0, 0.0, 0.0))
        rows.append(
            [
                math.log1p(len(unitig.sequence)),
                _gc_fraction(unitig.sequence),
                math.log1p(max(cov, 0.0)),
                float(in_deg[uid]),
                float(out_deg[uid]),
                in_b,
                float(cov_ratio),
                eq_f,
                disj_f,
            ]
        )
    node_matrix = (
        np.asarray(rows, dtype=np.float32)
        if rows
        else np.zeros((0, len(NODE_FEATURE_NAMES)), dtype=np.float32)
    )

    edge_features: dict[str, list[float]] | np.ndarray
    if cdbg.links:
        edge_features = {}
        for link in cdbg.links:
            lcov = float(clean.link_coverage.get(link.link_id, 0.0))
            overlap = float(link.overlap) if link.overlap is not None else 0.0
            edge_features[link.link_id] = [math.log1p(max(lcov, 0.0)), overlap]
    else:
        edge_features = np.zeros((0, len(EDGE_FEATURE_NAMES)), dtype=np.float32)

    labels: Any = None
    if node_labels is not None:
        labels = dict(node_labels) if isinstance(node_labels, Mapping) else np.asarray(node_labels, dtype=np.int64)

    cgt = cdbg_to_cgt(
        cdbg,
        node_features=node_matrix,
        edge_features=edge_features,
        node_labels=labels,
        node_feature_names=NODE_FEATURE_NAMES,
        edge_feature_names=EDGE_FEATURE_NAMES,
    )
    assert_cgt_no_target_leak(cgt)
    return cgt, bubble_feats


# --------------------------------------------------------------------------
# Model
# --------------------------------------------------------------------------


@dataclass
class LaunchGcnModel:
    """Frozen launch GCN: weights, training-set scaling, and metadata.

    ``backend='numpy'``: one sparse graph aggregation (self, outgoing
    neighbours, incoming neighbours, incident ``X_edge``) followed by a linear
    softmax head ``node_weight``, ``node_bias``.
    ``backend='pyg'``: two ``torch_geometric.nn.GCNConv`` layers on the same
    aggregation, stored in ``pyg_state``.
    """

    backend: str
    node_weight: np.ndarray
    node_bias: np.ndarray
    center: np.ndarray
    scale: np.ndarray
    edge_center: np.ndarray
    edge_scale: np.ndarray
    node_feature_names: list[str] = field(default_factory=lambda: list(NODE_FEATURE_NAMES))
    edge_feature_names: list[str] = field(default_factory=lambda: list(EDGE_FEATURE_NAMES))
    class_names: list[str] = field(default_factory=lambda: list(CLASS_NAMES))
    seed: int = 0
    epochs: int = 0
    learning_rate: float = 0.0
    model_version: str = "gcn-numpy-1"
    training_metadata: dict[str, Any] = field(default_factory=dict)
    pyg_state: dict[str, np.ndarray] | None = None

    @property
    def representation_width(self) -> int:
        """Width of the aggregated node representation."""
        return _NODE_BLOCKS * len(self.node_feature_names) + len(self.edge_feature_names)


def _check_cgt_for_model(model: LaunchGcnModel, cgt: Cgt) -> None:
    validate_cgt(cgt)
    assert_cgt_no_target_leak(cgt)
    names = list(cgt.metadata.get("node_feature_names") or [])
    enames = list(cgt.metadata.get("edge_feature_names") or [])
    if names != list(model.node_feature_names):
        raise ContractError(["CGT node_feature_names do not match the launch GCN model"])
    if enames != list(model.edge_feature_names):
        raise ContractError(["CGT edge_feature_names do not match the launch GCN model"])


def _sources(cgt: Cgt) -> np.ndarray:
    return np.repeat(np.arange(cgt.num_nodes, dtype=np.int64), np.diff(np.asarray(cgt.indptr)))


def _mean_by(index: np.ndarray, values: np.ndarray, n: int) -> np.ndarray:
    out = np.zeros((n, values.shape[1]), dtype=np.float64)
    count = np.zeros(n, dtype=np.float64)
    if index.size:
        np.add.at(out, index, values)
        np.add.at(count, index, 1.0)
    nonzero = count > 0
    out[nonzero] /= count[nonzero, None]
    return out


def _representation(model: LaunchGcnModel, cgt: Cgt) -> np.ndarray:
    """Scaled [self | out-neighbour mean | in-neighbour mean | incident-edge mean]."""
    n = cgt.num_nodes
    x = np.asarray(cgt.node_features, dtype=np.float64)
    e = np.asarray(cgt.edge_features, dtype=np.float64)
    if e.ndim != 2 or e.shape[0] != cgt.num_edges:
        raise ContractError(["CGT edge_features are not aligned with the CSR edges"])
    xs = (x - model.center) / model.scale
    es = (e - model.edge_center) / model.edge_scale if e.shape[1] else np.zeros((e.shape[0], 0))
    src = _sources(cgt)
    dst = np.asarray(cgt.indices, dtype=np.int64)
    out_mean = _mean_by(src, xs[dst], n) if n else np.zeros((0, x.shape[1]))
    in_mean = _mean_by(dst, xs[src], n) if n else np.zeros((0, x.shape[1]))
    edge_mean = np.zeros((n, es.shape[1]), dtype=np.float64)
    if n and es.shape[0]:
        count = np.zeros(n)
        np.add.at(edge_mean, src, es)
        np.add.at(edge_mean, dst, es)
        np.add.at(count, src, 1.0)
        np.add.at(count, dst, 1.0)
        nonzero = count > 0
        edge_mean[nonzero] /= count[nonzero, None]
    return np.concatenate([xs, out_mean, in_mean, edge_mean], axis=1)


def _softmax(logits: np.ndarray) -> np.ndarray:
    shifted = logits - logits.max(axis=1, keepdims=True)
    exp = np.exp(shifted)
    return exp / exp.sum(axis=1, keepdims=True)


def _pyg_modules():
    try:
        import torch
        from torch_geometric.nn import GCNConv
    except ImportError as exc:
        raise ImportError(
            "the PyG launch GCN needs torch and torch_geometric; install them or use backend='numpy'"
        ) from exc
    return torch, GCNConv


def _build_pyg_net(in_features: int, hidden: int, n_classes: int):
    torch, GCNConv = _pyg_modules()

    class Net(torch.nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.conv1 = GCNConv(in_features, hidden)
            self.conv2 = GCNConv(hidden, n_classes)

        def forward(self, x, edge_index):
            h = torch.relu(self.conv1(x, edge_index))
            return self.conv2(h, edge_index)

    return Net()


def _pyg_forward(model: LaunchGcnModel, cgt: Cgt) -> np.ndarray:
    torch, _ = _pyg_modules()
    from metametro.converters.cgt_to_pyg import to_pyg

    if not model.pyg_state:
        raise ContractError(["PyG launch GCN model has no stored weights"])
    data = to_pyg(cgt)
    x = torch.tensor(_representation(model, cgt), dtype=torch.float32)
    edge_index = data.edge_index
    hidden = int(model.pyg_state["conv1.bias"].shape[0])
    net = _build_pyg_net(int(x.shape[1]), hidden, len(model.class_names))
    net.load_state_dict(
        {k: torch.tensor(v, dtype=torch.float32) for k, v in model.pyg_state.items()}
    )
    net.eval()
    with torch.no_grad():
        probs = torch.softmax(net(x, edge_index), dim=1).cpu().numpy().astype(np.float64)
    return probs


def infer_launch_gcn(model: LaunchGcnModel, cgt: Cgt) -> tuple[np.ndarray, np.ndarray]:
    """Forward pass with frozen weights.

    Returns ``(predicted_labels, probabilities)`` with ``probabilities`` of
    shape ``(N, 3)`` over ``["none", "merge", "split"]``. Never trains, never
    reads ``cgt.node_labels``, and never mutates ``cgt``.
    """
    _check_cgt_for_model(model, cgt)
    if cgt.num_nodes == 0:
        return np.zeros(0, dtype=np.int64), np.zeros((0, len(model.class_names)))
    if model.backend == "numpy":
        rep = _representation(model, cgt)
        probs = _softmax(rep @ model.node_weight + model.node_bias)
    elif model.backend == "pyg":
        probs = _pyg_forward(model, cgt)
    else:
        raise ValueError(f"unknown GCN backend: {model.backend}")
    return probs.argmax(axis=1).astype(np.int64), probs


# --------------------------------------------------------------------------
# Training
# --------------------------------------------------------------------------


def _sample_arrays(sample: Any) -> tuple[Cgt, np.ndarray]:
    if isinstance(sample, Cgt):
        cgt, labels = sample, sample.node_labels
    else:
        cgt, labels = sample
    if labels is None:
        raise ContractError(["training sample has no node labels"])
    if isinstance(labels, Mapping):
        ids = [row["source_id"] for row in cgt.mapping]
        missing = [uid for uid in ids if uid not in labels]
        if missing:
            raise ContractError([f"missing training label for {missing[0]}"])
        arr = np.asarray([int(labels[uid]) for uid in ids], dtype=np.int64)
    else:
        arr = np.asarray(labels, dtype=np.int64)
    if arr.shape != (cgt.num_nodes,):
        raise ContractError(["training labels must have one entry per node"])
    if arr.size and (arr.min() < 0 or arr.max() >= len(CLASS_NAMES)):
        raise ContractError(["training labels must be 0 (none), 1 (merge), or 2 (split)"])
    return cgt, arr


def _fit_scaling(blocks: list[np.ndarray], width: int) -> tuple[np.ndarray, np.ndarray]:
    stacked = np.concatenate(blocks, axis=0) if blocks else np.zeros((0, width))
    if stacked.shape[0] == 0:
        return np.zeros(width), np.ones(width)
    center = stacked.mean(axis=0)
    scale = stacked.std(axis=0)
    scale[scale < 1e-6] = 1.0
    return center, scale


def _class_weights(labels: np.ndarray, n_classes: int) -> np.ndarray:
    counts = np.bincount(labels, minlength=n_classes).astype(np.float64)
    weights = np.zeros(n_classes)
    present = counts > 0
    weights[present] = counts.sum() / (present.sum() * counts[present])
    return weights


def train_launch_gcn(
    samples: Sequence[Any],
    *,
    backend: str = "numpy",
    epochs: int = 400,
    seed: int = 0,
    learning_rate: float = 0.1,
    training_metadata: Mapping[str, Any] | None = None,
) -> tuple[LaunchGcnModel, dict[str, Any]]:
    """Train a launch GCN on ``samples`` (``(cgt, node_labels)`` pairs or labelled CGTs).

    Feature scaling is fitted on these training graphs only. The loss is
    class-weighted cross-entropy. Graphs are combined as a disjoint union, so
    messages never cross graph boundaries. Inputs are not mutated. The NumPy
    backend is deterministic for a fixed seed.
    """
    if backend not in {"numpy", "pyg"}:
        raise ValueError(f"unknown GCN backend: {backend}")
    if epochs < 1 or learning_rate <= 0:
        raise ValueError("epochs must be >= 1 and learning_rate > 0")
    pairs = [_sample_arrays(sample) for sample in samples]
    if not pairs or sum(cgt.num_nodes for cgt, _ in pairs) == 0:
        raise ContractError(["training needs at least one non-empty labelled CGT"])

    proto = LaunchGcnModel(
        backend=backend,
        node_weight=np.zeros((0, 0)),
        node_bias=np.zeros(0),
        center=np.zeros(len(NODE_FEATURE_NAMES)),
        scale=np.ones(len(NODE_FEATURE_NAMES)),
        edge_center=np.zeros(len(EDGE_FEATURE_NAMES)),
        edge_scale=np.ones(len(EDGE_FEATURE_NAMES)),
    )
    for cgt, _ in pairs:
        _check_cgt_for_model(proto, cgt)
    center, scale = _fit_scaling(
        [np.asarray(cgt.node_features, dtype=np.float64) for cgt, _ in pairs],
        len(NODE_FEATURE_NAMES),
    )
    edge_center, edge_scale = _fit_scaling(
        [np.asarray(cgt.edge_features, dtype=np.float64) for cgt, _ in pairs if cgt.num_edges],
        len(EDGE_FEATURE_NAMES),
    )
    proto.center, proto.scale = center, scale
    proto.edge_center, proto.edge_scale = edge_center, edge_scale

    reps = [_representation(proto, cgt) for cgt, _ in pairs]
    labels = np.concatenate([lab for _, lab in pairs])
    n_classes = len(CLASS_NAMES)
    class_weight = _class_weights(labels, n_classes)
    width = reps[0].shape[1]

    model = LaunchGcnModel(
        backend=backend,
        node_weight=np.zeros((width, n_classes)),
        node_bias=np.zeros(n_classes),
        center=center,
        scale=scale,
        edge_center=edge_center,
        edge_scale=edge_scale,
        seed=int(seed),
        epochs=int(epochs),
        learning_rate=float(learning_rate),
        model_version=f"gcn-{backend}-1",
        training_metadata=dict(training_metadata or {}),
    )

    if backend == "numpy":
        rep = np.concatenate(reps, axis=0)
        rng = np.random.default_rng(seed)
        weights = rng.normal(0.0, 0.1, size=(width, n_classes))
        bias = np.zeros(n_classes)
        one_hot = np.zeros((labels.size, n_classes))
        one_hot[np.arange(labels.size), labels] = 1.0
        sample_w = class_weight[labels]
        norm = max(float(sample_w.sum()), 1.0)
        for _ in range(epochs):
            probs = _softmax(rep @ weights + bias)
            grad = (probs - one_hot) * sample_w[:, None] / norm
            weights -= learning_rate * (rep.T @ grad)
            bias -= learning_rate * grad.sum(axis=0)
        model.node_weight = weights
        model.node_bias = bias
    else:
        torch, _ = _pyg_modules()
        from metametro.converters.cgt_to_pyg import edge_index_array

        torch.manual_seed(seed)
        xs, eis, offset = [], [], 0
        for (cgt, _), rep in zip(pairs, reps):
            xs.append(rep)
            eis.append(edge_index_array(cgt) + offset)
            offset += cgt.num_nodes
        x = torch.tensor(np.concatenate(xs, axis=0), dtype=torch.float32)
        edge_index = torch.tensor(np.concatenate(eis, axis=1), dtype=torch.long)
        y = torch.tensor(labels, dtype=torch.long)
        cw = torch.tensor(class_weight, dtype=torch.float32)
        net = _build_pyg_net(width, PYG_HIDDEN, n_classes)
        optimizer = torch.optim.Adam(net.parameters(), lr=learning_rate)
        net.train()
        for _ in range(epochs):
            optimizer.zero_grad()
            loss = torch.nn.functional.cross_entropy(net(x, edge_index), y, weight=cw)
            loss.backward()
            optimizer.step()
        model.pyg_state = {
            k: v.detach().cpu().numpy().astype(np.float64) for k, v in net.state_dict().items()
        }

    predicted = np.concatenate([infer_launch_gcn(model, cgt)[0] for cgt, _ in pairs])
    metrics = classification_metrics(labels, predicted)
    metrics.update({"seed": int(seed), "epochs": int(epochs), "backend": backend})
    return model, metrics


def classification_metrics(truth: np.ndarray, predicted: np.ndarray) -> dict[str, Any]:
    """Accuracy, macro-F1, per-class precision/recall/F1, and a confusion matrix."""
    truth = np.asarray(truth, dtype=np.int64)
    predicted = np.asarray(predicted, dtype=np.int64)
    n = len(CLASS_NAMES)
    confusion = np.zeros((n, n), dtype=np.int64)
    for t, p in zip(truth, predicted):
        confusion[int(t), int(p)] += 1
    per_class: dict[str, dict[str, float]] = {}
    f1s = []
    for k, name in enumerate(CLASS_NAMES):
        tp = int(confusion[k, k])
        fp = int(confusion[:, k].sum() - tp)
        fn = int(confusion[k, :].sum() - tp)
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        per_class[name] = {
            "precision": precision,
            "recall": recall,
            "f1": f1,
            "support": int(confusion[k, :].sum()),
        }
        f1s.append(f1)
    return {
        "n": int(truth.size),
        "accuracy": float(np.mean(truth == predicted)) if truth.size else float("nan"),
        "macro_f1": float(np.mean(f1s)),
        "per_class": per_class,
        "confusion_matrix": confusion.tolist(),
        "confusion_labels": list(CLASS_NAMES),
    }


# --------------------------------------------------------------------------
# Persistence
# --------------------------------------------------------------------------


def _model_to_dict(model: LaunchGcnModel) -> dict[str, Any]:
    payload: dict[str, Any] = {
        "format": MODEL_FORMAT,
        "format_version": MODEL_FORMAT_VERSION,
        "backend": model.backend,
        "model_version": model.model_version,
        "class_names": list(model.class_names),
        "node_feature_names": list(model.node_feature_names),
        "edge_feature_names": list(model.edge_feature_names),
        "seed": int(model.seed),
        "epochs": int(model.epochs),
        "learning_rate": float(model.learning_rate),
        "center": np.asarray(model.center, dtype=np.float64).tolist(),
        "scale": np.asarray(model.scale, dtype=np.float64).tolist(),
        "edge_center": np.asarray(model.edge_center, dtype=np.float64).tolist(),
        "edge_scale": np.asarray(model.edge_scale, dtype=np.float64).tolist(),
        "node_weight": np.asarray(model.node_weight, dtype=np.float64).tolist(),
        "node_bias": np.asarray(model.node_bias, dtype=np.float64).tolist(),
        "training_metadata": model.training_metadata,
    }
    if model.pyg_state is not None:
        payload["pyg_state"] = {
            k: np.asarray(v, dtype=np.float64).tolist() for k, v in sorted(model.pyg_state.items())
        }
    return payload


def dumps_launch_gcn(model: LaunchGcnModel) -> str:
    """Serialise a model to deterministic JSON text."""
    return json.dumps(_model_to_dict(model), indent=1, sort_keys=True, allow_nan=False) + "\n"


def save_launch_gcn(model: LaunchGcnModel, path: Path | str) -> None:
    """Write a model as human-readable JSON (no pickle)."""
    Path(path).write_text(dumps_launch_gcn(model), encoding="utf-8")


def loads_launch_gcn(text: str) -> LaunchGcnModel:
    """Parse a model from JSON text written by :func:`dumps_launch_gcn`."""
    payload = json.loads(text)
    if payload.get("format") != MODEL_FORMAT or payload.get("format_version") != MODEL_FORMAT_VERSION:
        raise ContractError(["not a BubbleBlower launch GCN checkpoint"])
    backend = str(payload["backend"])
    if backend not in {"numpy", "pyg"}:
        raise ContractError([f"unknown launch GCN backend in checkpoint: {backend}"])
    model = LaunchGcnModel(
        backend=backend,
        node_weight=np.asarray(payload["node_weight"], dtype=np.float64),
        node_bias=np.asarray(payload["node_bias"], dtype=np.float64),
        center=np.asarray(payload["center"], dtype=np.float64),
        scale=np.asarray(payload["scale"], dtype=np.float64),
        edge_center=np.asarray(payload["edge_center"], dtype=np.float64),
        edge_scale=np.asarray(payload["edge_scale"], dtype=np.float64),
        node_feature_names=list(payload["node_feature_names"]),
        edge_feature_names=list(payload["edge_feature_names"]),
        class_names=list(payload["class_names"]),
        seed=int(payload["seed"]),
        epochs=int(payload["epochs"]),
        learning_rate=float(payload["learning_rate"]),
        model_version=str(payload["model_version"]),
        training_metadata=dict(payload.get("training_metadata") or {}),
        pyg_state=(
            {k: np.asarray(v, dtype=np.float64) for k, v in payload["pyg_state"].items()}
            if "pyg_state" in payload
            else None
        ),
    )
    if list(model.class_names) != list(CLASS_NAMES):
        raise ContractError(["launch GCN checkpoint classes must be none, merge, split"])
    n_node = len(model.node_feature_names)
    n_edge = len(model.edge_feature_names)
    if model.center.shape != (n_node,) or model.scale.shape != (n_node,):
        raise ContractError(["launch GCN checkpoint node scaling has the wrong shape"])
    if model.edge_center.shape != (n_edge,) or model.edge_scale.shape != (n_edge,):
        raise ContractError(["launch GCN checkpoint edge scaling has the wrong shape"])
    if backend == "numpy" and (
        model.node_weight.shape != (model.representation_width, len(CLASS_NAMES))
        or model.node_bias.shape != (len(CLASS_NAMES),)
    ):
        raise ContractError(["launch GCN checkpoint weights have the wrong shape"])
    if np.any(model.scale <= 0) or np.any(model.edge_scale <= 0):
        raise ContractError(["launch GCN checkpoint scale must be positive"])
    return model


def load_launch_gcn(path: Path | str) -> LaunchGcnModel:
    """Read a model saved by :func:`save_launch_gcn`."""
    return loads_launch_gcn(Path(path).read_text(encoding="utf-8"))


_DEFAULT_MODEL: LaunchGcnModel | None = None


def load_default_launch_gcn() -> LaunchGcnModel:
    """Load the pretrained NumPy checkpoint shipped in ``bubbleblower/data``."""
    global _DEFAULT_MODEL
    if _DEFAULT_MODEL is None:
        resource = resources.files("bubbleblower").joinpath("data", DEFAULT_MODEL_RESOURCE)
        if not resource.is_file():
            raise ContractError([f"missing pretrained launch GCN: {DEFAULT_MODEL_RESOURCE}"])
        _DEFAULT_MODEL = loads_launch_gcn(resource.read_text(encoding="utf-8"))
    return _DEFAULT_MODEL


# --------------------------------------------------------------------------
# Bubble classification
# --------------------------------------------------------------------------


def _resolve_model(backend: str, model: LaunchGcnModel | None) -> LaunchGcnModel:
    if model is not None:
        if model.backend != backend:
            raise ValueError(
                f"launch GCN model backend {model.backend!r} does not match requested backend {backend!r}"
            )
        return model
    if backend == "numpy":
        return load_default_launch_gcn()
    raise ValueError(
        "backend='pyg' needs a trained PyG LaunchGcnModel passed as model=...; "
        "the shipped default checkpoint is NumPy"
    )


def classify_bubbles_gcn(
    graph: AssemblyGraph,
    bubbles: Sequence[Bubble],
    *,
    backend: str = "numpy",
    model: LaunchGcnModel | None = None,
    min_confidence: float = 0.6,
    gold_namespaces: Iterable[str] | None = None,
) -> tuple[dict[str, Posterior], dict[str, LaunchDecision]]:
    """Classify bubbles with the trained, frozen launch GCN on a CGT.

    ``backend='numpy'`` (default) uses ``model`` or the shipped pretrained
    checkpoint. ``backend='pyg'`` requires a trained PyG ``model``. The CGT is
    built without labels, and inference is a forward pass only. Branch-node
    softmax probabilities ``(p_none, p_merge, p_split)`` are averaged into
    ``Posterior`` ``(p_other, p_error, p_strain)``.
    """
    if backend not in {"numpy", "pyg"}:
        raise ValueError(f"unknown GCN backend: {backend}")
    if not bubbles:
        return {}, {}
    fitted = _resolve_model(backend, model)

    cgt, bubble_feats = build_launch_cgt(
        graph, bubbles, node_labels=None, gold_namespaces=gold_namespaces
    )
    _, probs = infer_launch_gcn(fitted, cgt)
    by_unitig = {row["source_id"]: probs[idx] for idx, row in enumerate(cgt.mapping)}
    model_version = fitted.model_version or f"gcn-{backend}-1"

    posteriors: dict[str, Posterior] = {}
    decisions: dict[str, LaunchDecision] = {}
    for bubble in bubbles:
        feats = bubble_feats[bubble.bubble_id]
        target_nodes = [uid for branch in bubble.branches for uid in branch.path if uid in by_unitig]
        if not target_nodes:
            target_nodes = [uid for uid in (bubble.source, bubble.sink) if uid in by_unitig]

        if target_nodes:
            mean = np.mean([by_unitig[uid] for uid in target_nodes], axis=0)
            p_other, p_error, p_strain = (float(mean[0]), float(mean[1]), float(mean[2]))
        else:
            p_other, p_error, p_strain = 1.0, 0.0, 0.0

        scores = (p_error, p_strain, p_other)
        labels = ("error", "strain", "other")
        best_idx = max(range(3), key=lambda idx: scores[idx])
        posterior = Posterior(
            bubble_id=bubble.bubble_id,
            p_error=p_error,
            p_strain=p_strain,
            p_other=p_other,
            decision=labels[best_idx],
            confidence=scores[best_idx],
            model_version=model_version,
        )
        decision = choose_launch_action(feats, posterior=posterior, min_confidence=min_confidence)
        posteriors[bubble.bubble_id] = posterior
        decisions[bubble.bubble_id] = LaunchDecision(
            bubble_id=decision.bubble_id,
            action=decision.action,
            posterior=posterior,
            reason=f"gcn({backend}): {decision.reason}",
        )

    return posteriors, decisions
