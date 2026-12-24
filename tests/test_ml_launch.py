"""Mandatory tests for the CGT GCN launch criterion (#287)."""

from __future__ import annotations

import numpy as np
import pytest
from metametro.bench.leakage import assert_cgt_no_target_leak
from metametro.formats.cgt.model import Cgt

import bubbleblower.ml_launch as ml_launch
from bubbleblower.detect import detect_bubbles
from bubbleblower.fixtures import error_bubble, strain_bubble
from bubbleblower.graph import records_to_tocumg
from bubbleblower.ml_launch import (
    EDGE_FEATURE_NAMES,
    FORBIDDEN_COLOUR_NAMESPACES,
    NODE_FEATURE_NAMES,
    build_launch_cgt,
    classify_bubbles_gcn,
)
from bubbleblower.search import beam_search, greedy_search, mcmc_search


def _neutral_bubble():
    graph = strain_bubble().copy()
    for unitig in graph.cdbg.unitigs:
        unitig.color_ids = []
        graph.node_coverage[unitig.unitig_id] = 20.0
    for row in graph.cdbg.mapping:
        row.color_ids = []
    return graph


def _inject_target_colours(graph):
    """Return a copy with injected gold ``taxon`` and ``truth`` colour namespaces."""
    leaked = graph.copy()
    existing_ids = [int(row["color_id"]) for row in (leaked.cdbg.colors or [])]
    tax_id = (max(existing_ids) + 1) if existing_ids else 100
    truth_id = tax_id + 1
    leaked.cdbg.colors = list(leaked.cdbg.colors or []) + [
        {"color_id": str(tax_id), "namespace": "taxon", "name": "taxid:562"},
        {"color_id": str(truth_id), "namespace": "truth", "name": "genome_gold_1"},
    ]
    for idx, unitig in enumerate(leaked.cdbg.unitigs):
        unitig.color_ids = sorted(set(unitig.color_ids) | {tax_id if idx % 2 == 0 else truth_id})
    for link in leaked.cdbg.links:
        link.color_ids = sorted(set(link.color_ids) | {tax_id})
    for row in leaked.cdbg.mapping:
        row.color_ids = sorted(set(row.color_ids) | {tax_id})
    return leaked, {tax_id, truth_id}


@pytest.mark.mandatory
def test_build_launch_cgt_no_target_taxon_leakage() -> None:
    base = strain_bubble()
    leaked, forbidden_ids = _inject_target_colours(base)
    before_unitig_colors = [list(u.color_ids) for u in leaked.cdbg.unitigs]

    base_bubbles = detect_bubbles(base)
    leaked_bubbles = detect_bubbles(leaked)
    cgt_base, _ = build_launch_cgt(base, base_bubbles)
    cgt_leaked, _ = build_launch_cgt(leaked, leaked_bubbles)

    assert_cgt_no_target_leak(cgt_leaked)
    assert tuple(cgt_leaked.metadata["node_feature_names"]) == NODE_FEATURE_NAMES
    assert tuple(cgt_leaked.metadata["edge_feature_names"]) == EDGE_FEATURE_NAMES
    assert cgt_leaked.node_features.shape == (len(base.cdbg.unitigs), len(NODE_FEATURE_NAMES))
    assert cgt_leaked.edge_features.shape == (len(base.cdbg.links), len(EDGE_FEATURE_NAMES))

    # Real non-trivial feature values
    assert float(np.abs(cgt_leaked.node_features).sum()) > 0.0
    assert float(np.abs(cgt_leaked.edge_features).sum()) > 0.0

    # Zero leakage: X_node, X_edge, C_node, C_edge, and labels are invariant to injected taxon/truth colours
    np.testing.assert_array_equal(cgt_leaked.node_features, cgt_base.node_features)
    np.testing.assert_array_equal(cgt_leaked.edge_features, cgt_base.edge_features)
    np.testing.assert_array_equal(cgt_leaked.node_colors, cgt_base.node_colors)
    np.testing.assert_array_equal(cgt_leaked.edge_colors, cgt_base.edge_colors)
    np.testing.assert_array_equal(cgt_leaked.node_labels, cgt_base.node_labels)
    assert not (set(cgt_leaked.color_ids) & forbidden_ids)
    for name in list(cgt_leaked.metadata["node_feature_names"]) + list(cgt_leaked.metadata["edge_feature_names"]):
        assert not any(tok in name.lower() for tok in FORBIDDEN_COLOUR_NAMESPACES)

    # Input graph was not mutated
    assert [list(u.color_ids) for u in leaked.cdbg.unitigs] == before_unitig_colors


@pytest.mark.mandatory
def test_classify_bubbles_gcn_numpy_merge_split_none() -> None:
    err_g = error_bubble()
    err_b = detect_bubbles(err_g)
    err_posts, err_decs = classify_bubbles_gcn(err_g, err_b, backend="numpy", seed=0)
    err_post = err_posts[err_b[0].bubble_id]
    err_dec = err_decs[err_b[0].bubble_id]
    assert err_dec.action == "merge"
    assert err_post.model_version == "gcn-numpy-1"
    assert abs((err_post.p_error + err_post.p_strain + err_post.p_other) - 1.0) < 1e-6

    strain_g = strain_bubble()
    strain_b = detect_bubbles(strain_g)
    strain_posts, strain_decs = classify_bubbles_gcn(strain_g, strain_b, backend="numpy", seed=0)
    strain_post = strain_posts[strain_b[0].bubble_id]
    strain_dec = strain_decs[strain_b[0].bubble_id]
    assert strain_dec.action == "split"
    assert strain_post.model_version == "gcn-numpy-1"
    assert abs((strain_post.p_error + strain_post.p_strain + strain_post.p_other) - 1.0) < 1e-6

    neutral_g = _neutral_bubble()
    neutral_b = detect_bubbles(neutral_g)
    _, neutral_decs = classify_bubbles_gcn(neutral_g, neutral_b, backend="numpy", seed=0)
    assert neutral_decs[neutral_b[0].bubble_id].action == "none"

    with pytest.raises(ValueError, match="unknown GCN backend"):
        classify_bubbles_gcn(strain_g, strain_b, backend="invalid")


@pytest.mark.mandatory
@pytest.mark.parametrize("algo", ["greedy", "beam", "mcmc"])
@pytest.mark.parametrize("mode", ["gcn", "gcn_numpy"])
def test_search_algorithms_with_gcn_mode(algo: str, mode: str) -> None:
    def _run(graph):
        if algo == "greedy":
            return greedy_search(graph, max_iterations=5, mode=mode)
        if algo == "beam":
            return beam_search(graph, beam_width=2, max_iterations=4, mode=mode)
        return mcmc_search(graph, n_steps=10, seed=1, mode=mode)

    err_res = _run(error_bubble())
    assert len(err_res.launch_decisions) == 1
    assert err_res.launch_decisions[0].action == "merge"
    assert err_res.launch_decisions[0].posterior.model_version == "gcn-numpy-1"
    assert len(err_res.edits) >= 1
    assert all(edit.edit_type in {"pop", "merge"} for edit in err_res.edits)

    strain_res = _run(strain_bubble())
    assert len(strain_res.launch_decisions) == 1
    assert strain_res.launch_decisions[0].action == "split"
    assert strain_res.launch_decisions[0].posterior.model_version == "gcn-numpy-1"
    assert len(strain_res.edits) >= 1
    assert all(edit.edit_type == "split" for edit in strain_res.edits)

    neutral_res = _run(_neutral_bubble())
    assert len(neutral_res.launch_decisions) == 1
    assert neutral_res.launch_decisions[0].action == "none"
    assert neutral_res.edits == []


@pytest.mark.mandatory
def test_gcn_pyg_backend_dispatch(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[tuple[str, Cgt]] = []

    def _fake_run_ds(cgt: Cgt, *, epochs: int = 40, seed: int = 0, backend: str = "numpy"):
        calls.append((backend, cgt))
        assert_cgt_no_target_leak(cgt)
        rows = [
            {
                "dense_id": int(row["dense_id"]),
                "source_id": row["source_id"],
                "cfa_node_ids": list(row["cfa_node_ids"]),
                "predicted_label": 2 if int(cgt.node_labels[idx]) == 2 else 0,
                "predicted_class": 2 if int(cgt.node_labels[idx]) == 2 else 0,
                "probability": 0.9,
                "confidence": 0.9,
                "model_id": "pyg_softmax_gcn",
                "model_version": "0.30.8",
            }
            for idx, row in enumerate(cgt.mapping)
        ]
        return {"result": rows, "mapping": list(cgt.mapping), "metadata": {"backend": backend}}

    monkeypatch.setattr(ml_launch, "run_ds", _fake_run_ds)
    res = greedy_search(strain_bubble(), max_iterations=4, mode="gcn_pyg")
    assert calls, "expected gcn_pyg mode to call MetaMetro run_ds"
    assert all(backend == "pyg" for backend, _ in calls)
    assert len(res.launch_decisions) == 1
    assert res.launch_decisions[0].action == "split"
    assert res.launch_decisions[0].posterior.model_version == "gcn-pyg-1"
    assert len(res.edits) >= 1
    assert all(edit.edit_type == "split" for edit in res.edits)


@pytest.mark.mandatory
def test_direct_link_bubble_gcn() -> None:
    graph = records_to_tocumg(
        graph_id="direct_gcn",
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0, 1], "coverage": 100.0},
            {"id": "T", "sequence": "TTTTGGGG", "colors": [0, 1], "coverage": 100.0},
        ],
        links=[
            {"id": "e1", "source": "S", "target": "T", "orientation": "++", "colors": [0], "coverage": 50.0},
            {"id": "e2", "source": "S", "target": "T", "orientation": "++", "colors": [1], "coverage": 50.0},
        ],
        colors=[
            {"color_id": "0", "namespace": "sample", "name": "s0"},
            {"color_id": "1", "namespace": "sample", "name": "s1"},
        ],
    )
    bubbles = detect_bubbles(graph)
    assert len(bubbles) == 1
    posts, decs = classify_bubbles_gcn(graph, bubbles, backend="numpy")
    assert bubbles[0].bubble_id in posts
    assert decs[bubbles[0].bubble_id].action in {"merge", "split", "none"}
