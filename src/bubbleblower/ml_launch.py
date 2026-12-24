"""ML launch criterion on a MetaMetro CGT using MetaMetro's NumPy or PyG GCN.

Builds a leak-free ``Cgt`` from an ``AssemblyGraph`` (excluding ground-truth
target namespaces such as ``taxon``, ``truth``, ``gold``, ``target``, and
``expected_action`` from ``X_node``, ``X_edge``, and the CGT colour channels),
validates it with ``metametro.bench.leakage.assert_cgt_no_target_leak``, and
runs ``metametro.contracts.ds.run_ds`` with ``backend='numpy'`` or
``backend='pyg'``.
"""

from __future__ import annotations

import copy
import math
from collections.abc import Mapping, Sequence

import numpy as np

from metametro.bench.leakage import assert_cgt_no_target_leak
from metametro.contracts.ds import run_ds
from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.formats.cdbg.model import Cdbg
from metametro.formats.cgt.model import Cgt

from bubbleblower.classify import LaunchDecision, Posterior, choose_launch_action
from bubbleblower.detect import Bubble
from bubbleblower.features import BubbleFeatures, extract_features
from bubbleblower.graph import AssemblyGraph

ACTION_TO_LABEL: dict[str, int] = {"none": 0, "merge": 1, "split": 2}
LABEL_TO_ACTION: dict[int, str] = {0: "none", 1: "merge", 2: "split"}

FORBIDDEN_COLOUR_NAMESPACES: frozenset[str] = frozenset(
    {"taxon", "truth", "gold", "target", "expected_action"}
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


def _gc_fraction(sequence: str) -> float:
    if not sequence:
        return 0.0
    upper = sequence.upper()
    return (upper.count("G") + upper.count("C")) / len(upper)


def _strip_target_colours(cdbg: Cdbg) -> Cdbg:
    """Return a CDBG view free of forbidden/gold colour namespaces without mutating input."""
    forbidden_ids = {
        int(row["color_id"])
        for row in (cdbg.colors or [])
        if str(row.get("namespace", "")).strip().lower() in FORBIDDEN_COLOUR_NAMESPACES
    }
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
    if hasattr(cleaned, "color_weights") and cleaned.color_weights is not None:
        cleaned.color_weights = [
            row
            for row in cleaned.color_weights
            if int(row.get("color_id", -1)) not in forbidden_ids
        ]
    return cleaned


def _clean_graph(graph: AssemblyGraph) -> AssemblyGraph:
    cleaned_cdbg = _strip_target_colours(graph.cdbg)
    if cleaned_cdbg is graph.cdbg:
        return graph
    return AssemblyGraph(
        cdbg=cleaned_cdbg,
        node_coverage=dict(graph.node_coverage),
        link_coverage=dict(graph.link_coverage),
        coverage_source=graph.coverage_source,
    )


def build_launch_cgt(
    graph: AssemblyGraph,
    bubbles: Sequence[Bubble],
    *,
    node_labels: Mapping[str, int] | None = None,
) -> tuple[Cgt, dict[str, BubbleFeatures]]:
    """Build a target-leak-free MetaMetro ``Cgt`` for GCN launch classification.

    ``X_node`` and ``X_edge`` contain only sequence, coverage, topology, and
    non-target bubble structure features. Gold/target colour namespaces are
    stripped before tensorisation so neither ``X_node``/``X_edge`` nor
    ``C_node``/``C_edge`` can leak evaluation taxids.
    """
    clean = _clean_graph(graph)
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
    weak_labels: dict[str, int] = {unitig.unitig_id: 0 for unitig in cdbg.unitigs}

    for bubble in bubbles:
        feats = extract_features(clean, bubble)
        bubble_feats[bubble.bubble_id] = feats
        decision = choose_launch_action(feats, mode="multimodal")
        label = ACTION_TO_LABEL[decision.action]
        eq_flag = 1.0 if feats.colours_equal else 0.0
        disj_flag = 1.0 if feats.colours_disjoint else 0.0
        has_interior = False
        for branch in bubble.branches:
            for uid in branch.path:
                has_interior = True
                unitig_bubble_stats[uid] = (1.0, feats.coverage_ratio, eq_flag, disj_flag)
                if label != 0 or weak_labels.get(uid, 0) == 0:
                    weak_labels[uid] = label
        if not has_interior and bubble.source in weak_labels:
            unitig_bubble_stats.setdefault(
                bubble.source, (1.0, feats.coverage_ratio, eq_flag, disj_flag)
            )
            if weak_labels[bubble.source] == 0:
                weak_labels[bubble.source] = label

    node_features: dict[str, list[float]] = {}
    for unitig in cdbg.unitigs:
        uid = unitig.unitig_id
        cov = float(clean.node_coverage.get(uid, 0.0))
        in_b, cov_ratio, eq_f, disj_f = unitig_bubble_stats.get(uid, (0.0, 1.0, 0.0, 0.0))
        node_features[uid] = [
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

    edge_features: dict[str, list[float]] = {}
    for link in cdbg.links:
        lcov = float(clean.link_coverage.get(link.link_id, 0.0))
        overlap = float(link.overlap) if link.overlap is not None else 0.0
        edge_features[link.link_id] = [
            math.log1p(max(lcov, 0.0)),
            overlap,
        ]

    ordered_ids = sorted(node_features)
    if ordered_ids:
        raw_x = np.asarray([node_features[uid] for uid in ordered_ids], dtype=np.float64)
        mean = raw_x.mean(axis=0, keepdims=True)
        std = raw_x.std(axis=0, keepdims=True)
        std[std < 1e-6] = 1.0
        scaled_x = ((raw_x - mean) / std).astype(np.float32)
        node_matrix: np.ndarray | dict[str, list[float]] = scaled_x
    else:
        node_matrix = np.zeros((0, len(NODE_FEATURE_NAMES)), dtype=np.float32)

    labels = dict(node_labels) if node_labels is not None else weak_labels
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


def _node_probs(predicted_label: int, probability: float) -> tuple[float, float, float]:
    """Expand a predicted label and its softmax probability into (p_none, p_merge, p_split)."""
    prob = min(max(float(probability), 0.0), 1.0)
    rem = (1.0 - prob) / 2.0
    probs = [rem, rem, rem]
    if 0 <= predicted_label <= 2:
        probs[predicted_label] = prob
    total = sum(probs)
    if total <= 0.0:
        return (1.0, 0.0, 0.0)
    return (probs[0] / total, probs[1] / total, probs[2] / total)


def classify_bubbles_gcn(
    graph: AssemblyGraph,
    bubbles: Sequence[Bubble],
    *,
    backend: str = "numpy",
    epochs: int = 80,
    seed: int = 0,
    min_confidence: float = 0.6,
    node_labels: Mapping[str, int] | None = None,
) -> tuple[dict[str, Posterior], dict[str, LaunchDecision]]:
    """Classify bubbles and choose launch actions using MetaMetro's GCN on a CGT.

    Supports ``backend='numpy'`` (default, pure NumPy via ``metametro.contracts.ds.run_ds``)
    and ``backend='pyg'`` (PyTorch Geometric via ``metametro.contracts.ds.run_ds``).
    """
    if backend not in {"numpy", "pyg"}:
        raise ValueError(f"unknown GCN backend: {backend}")
    if not bubbles:
        return {}, {}

    cgt, bubble_feats = build_launch_cgt(graph, bubbles, node_labels=node_labels)
    ds_result = run_ds(cgt, epochs=epochs, seed=seed, backend=backend)
    by_unitig = {row["source_id"]: row for row in ds_result["result"]}
    model_version = f"gcn-{backend}-1"

    posteriors: dict[str, Posterior] = {}
    decisions: dict[str, LaunchDecision] = {}
    for bubble in bubbles:
        feats = bubble_feats[bubble.bubble_id]
        target_nodes = [uid for branch in bubble.branches for uid in branch.path if uid in by_unitig]
        if not target_nodes:
            target_nodes = [uid for uid in (bubble.source, bubble.sink) if uid in by_unitig]

        if target_nodes:
            accum = [0.0, 0.0, 0.0]
            for uid in target_nodes:
                row = by_unitig[uid]
                p_none, p_merge, p_split = _node_probs(int(row["predicted_label"]), float(row["probability"]))
                accum[0] += p_none
                accum[1] += p_merge
                accum[2] += p_split
            n = float(len(target_nodes))
            p_other, p_error, p_strain = accum[0] / n, accum[1] / n, accum[2] / n
        else:
            p_other, p_error, p_strain = 1.0, 0.0, 0.0

        probs = (p_error, p_strain, p_other)
        labels = ("error", "strain", "other")
        best_idx = max(range(3), key=lambda idx: probs[idx])
        posterior = Posterior(
            bubble_id=bubble.bubble_id,
            p_error=p_error,
            p_strain=p_strain,
            p_other=p_other,
            decision=labels[best_idx],
            confidence=probs[best_idx],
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
