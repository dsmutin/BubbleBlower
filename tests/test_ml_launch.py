"""Mandatory tests for the trained CGT GCN launch criterion (#287)."""

from __future__ import annotations

import copy
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from metametro.bench.leakage import assert_cgt_no_target_leak
from metametro.errors import ContractError

import bubbleblower.ml_launch as ml_launch
from bubbleblower.detect import detect_bubbles
from bubbleblower.fixtures import error_bubble, strain_bubble
from bubbleblower.graph import records_to_tocumg
from bubbleblower.ml_launch import (
    EDGE_FEATURE_NAMES,
    FORBIDDEN_COLOUR_NAMESPACES,
    NODE_FEATURE_NAMES,
    LaunchGcnModel,
    build_launch_cgt,
    classify_bubbles_gcn,
    infer_launch_gcn,
    load_default_launch_gcn,
    load_launch_gcn,
    save_launch_gcn,
    train_launch_gcn,
)
from bubbleblower.search import beam_search, greedy_search, mcmc_search
from bubbleblower.train_ml_launch import build_dataset, evaluate_bubbles

HAS_PYG = importlib.util.find_spec("torch") is not None and importlib.util.find_spec("torch_geometric") is not None


def _neutral_bubble():
    graph = strain_bubble().copy()
    for unitig in graph.cdbg.unitigs:
        unitig.color_ids = []
        graph.node_coverage[unitig.unitig_id] = 20.0
    for row in graph.cdbg.mapping:
        row.color_ids = []
    return graph


def _inject_namespaces(graph, namespaces):
    """Return a copy with one injected colour per namespace, on nodes, links, and mapping."""
    leaked = graph.copy()
    existing_ids = [int(row["color_id"]) for row in (leaked.cdbg.colors or [])]
    next_id = (max(existing_ids) + 1) if existing_ids else 100
    injected: dict[str, int] = {}
    rows = list(leaked.cdbg.colors or [])
    for offset, namespace in enumerate(namespaces):
        injected[namespace] = next_id + offset
        rows.append({"color_id": str(next_id + offset), "namespace": namespace, "name": f"{namespace}_gold"})
    leaked.cdbg.colors = rows
    ids = sorted(injected.values())
    for unitig in leaked.cdbg.unitigs:
        unitig.color_ids = sorted(set(unitig.color_ids) | set(ids))
    for link in leaked.cdbg.links:
        link.color_ids = sorted(set(link.color_ids) | set(ids))
    for row in leaked.cdbg.mapping:
        row.color_ids = sorted(set(row.color_ids) | set(ids))
    return leaked, injected


def _edgeless_graph(n_nodes: int):
    nodes = [
        {"id": f"N{i}", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0 + i}
        for i in range(n_nodes)
    ]
    return records_to_tocumg(
        graph_id=f"edgeless_{n_nodes}",
        nodes=nodes,
        links=[],
        colors=[{"color_id": "0", "namespace": "sample", "name": "s0"}],
    )


def _snapshot(graph):
    return (
        [list(u.color_ids) for u in graph.cdbg.unitigs],
        [list(link.color_ids) for link in graph.cdbg.links],
        copy.deepcopy(graph.cdbg.colors),
        copy.deepcopy(graph.colour_weights),
        dict(graph.node_coverage),
    )


def _cgt_snapshot(cgt):
    return {
        name: None if getattr(cgt, name) is None else np.array(getattr(cgt, name), copy=True)
        for name in ("node_features", "edge_features", "node_colors", "edge_colors", "indptr", "indices", "node_labels")
    }


def _assert_same_cgt(before, cgt):
    for name, value in before.items():
        current = getattr(cgt, name)
        if value is None:
            assert current is None
        else:
            np.testing.assert_array_equal(current, value)


# --------------------------------------------------------------------------
# Leakage
# --------------------------------------------------------------------------


@pytest.mark.mandatory
def test_build_launch_cgt_no_target_taxon_leakage() -> None:
    base = strain_bubble()
    leaked, injected = _inject_namespaces(base, ["taxon", "truth"])
    forbidden_ids = set(injected.values())
    before = _snapshot(leaked)

    cgt_base, _ = build_launch_cgt(base, detect_bubbles(base))
    cgt_leaked, _ = build_launch_cgt(leaked, detect_bubbles(leaked))

    assert_cgt_no_target_leak(cgt_leaked)
    assert tuple(cgt_leaked.metadata["node_feature_names"]) == NODE_FEATURE_NAMES
    assert tuple(cgt_leaked.metadata["edge_feature_names"]) == EDGE_FEATURE_NAMES
    assert cgt_leaked.node_features.shape == (len(base.cdbg.unitigs), len(NODE_FEATURE_NAMES))
    assert cgt_leaked.edge_features.shape == (len(base.cdbg.links), len(EDGE_FEATURE_NAMES))
    assert float(np.abs(cgt_leaked.node_features).sum()) > 0.0
    assert float(np.abs(cgt_leaked.edge_features).sum()) > 0.0

    np.testing.assert_array_equal(cgt_leaked.node_features, cgt_base.node_features)
    np.testing.assert_array_equal(cgt_leaked.edge_features, cgt_base.edge_features)
    np.testing.assert_array_equal(cgt_leaked.node_colors, cgt_base.node_colors)
    np.testing.assert_array_equal(cgt_leaked.edge_colors, cgt_base.edge_colors)
    assert not (set(cgt_leaked.color_ids) & forbidden_ids)
    assert _snapshot(leaked) == before


LEAK_CASES = [
    (("taxon", "truth"), None),
    (("ground_truth", "reference", "species", "taxid"), None),
    (("genome_label", "gold", "target", "expected_action", "taxon_gold"), None),
    (("eval_layer",), ("eval_layer",)),
]


@pytest.mark.mandatory
@pytest.mark.parametrize("namespaces,gold", LEAK_CASES)
def test_gold_namespaces_do_not_reach_cgt_or_predictions(namespaces, gold) -> None:
    base = strain_bubble()
    base.colour_weights = {u.unitig_id: {int(c): 0.5 for c in u.color_ids} for u in base.cdbg.unitigs}
    leaked, injected = _inject_namespaces(base, list(namespaces))
    for unitig_id in leaked.colour_weights:
        for cid in injected.values():
            leaked.colour_weights[unitig_id][cid] = 0.9
    before = _snapshot(leaked)

    base_bubbles = detect_bubbles(base)
    leaked_bubbles = detect_bubbles(leaked)
    clean = ml_launch._clean_graph(leaked, gold)
    assert clean.colour_weights == base.colour_weights
    assert clean.colour_weights, "sample colour weights must be preserved"

    cgt_base, _ = build_launch_cgt(base, base_bubbles, gold_namespaces=gold)
    cgt_leaked, _ = build_launch_cgt(leaked, leaked_bubbles, gold_namespaces=gold)
    assert cgt_leaked.node_labels is None
    np.testing.assert_array_equal(cgt_leaked.node_features, cgt_base.node_features)
    np.testing.assert_array_equal(cgt_leaked.edge_features, cgt_base.edge_features)
    np.testing.assert_array_equal(cgt_leaked.node_colors, cgt_base.node_colors)
    np.testing.assert_array_equal(cgt_leaked.edge_colors, cgt_base.edge_colors)
    assert list(cgt_leaked.color_ids) == list(cgt_base.color_ids)
    assert not (set(cgt_leaked.color_ids) & set(injected.values()))

    model = load_default_launch_gcn()
    np.testing.assert_array_equal(infer_launch_gcn(model, cgt_leaked)[1], infer_launch_gcn(model, cgt_base)[1])
    posts_base, decs_base = classify_bubbles_gcn(base, base_bubbles, gold_namespaces=gold)
    posts_leaked, decs_leaked = classify_bubbles_gcn(leaked, leaked_bubbles, gold_namespaces=gold)
    for bubble in base_bubbles:
        assert decs_leaked[bubble.bubble_id].action == decs_base[bubble.bubble_id].action
        assert posts_leaked[bubble.bubble_id].p_strain == posts_base[bubble.bubble_id].p_strain
    assert _snapshot(leaked) == before


@pytest.mark.mandatory
def test_custom_gold_namespace_is_kept_without_declaration() -> None:
    """Without gold_namespaces, an undeclared namespace is an ordinary input colour."""
    base = strain_bubble()
    leaked, injected = _inject_namespaces(base, ["eval_layer"])
    cgt, _ = build_launch_cgt(leaked, detect_bubbles(leaked))
    assert set(injected.values()) <= set(cgt.color_ids)


@pytest.mark.mandatory
def test_forbidden_namespace_set_is_broad() -> None:
    assert {
        "taxon", "truth", "gold", "target", "expected_action",
        "ground_truth", "reference", "genome_label", "species", "taxid",
    } <= set(FORBIDDEN_COLOUR_NAMESPACES)


@pytest.mark.mandatory
def test_assert_cgt_no_target_leak_is_enforced(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[object] = []

    def _reject(cgt):
        calls.append(cgt)
        raise ContractError(["target leaked into CGT features: injected"])

    monkeypatch.setattr(ml_launch, "assert_cgt_no_target_leak", _reject)
    graph = strain_bubble()
    bubbles = detect_bubbles(graph)
    with pytest.raises(ContractError):
        build_launch_cgt(graph, bubbles)
    assert calls
    with pytest.raises(ContractError):
        classify_bubbles_gcn(graph, bubbles)


@pytest.mark.mandatory
def test_forbidden_feature_name_is_rejected() -> None:
    graph = strain_bubble()
    cgt, _ = build_launch_cgt(graph, detect_bubbles(graph))
    cgt.metadata["node_feature_names"] = list(NODE_FEATURE_NAMES[:-1]) + ["gold_standard"]
    with pytest.raises(ContractError):
        infer_launch_gcn(load_default_launch_gcn(), cgt)


# --------------------------------------------------------------------------
# Empty graphs
# --------------------------------------------------------------------------


@pytest.mark.mandatory
@pytest.mark.parametrize("n_nodes", [1, 2])
def test_graph_without_links(n_nodes: int) -> None:
    graph = _edgeless_graph(n_nodes)
    assert graph.cdbg.links == []
    cgt, _ = build_launch_cgt(graph, [])
    assert cgt.edge_features.shape == (0, len(EDGE_FEATURE_NAMES))
    assert cgt.node_features.shape == (n_nodes, len(NODE_FEATURE_NAMES))
    pred, probs = infer_launch_gcn(load_default_launch_gcn(), cgt)
    assert probs.shape == (n_nodes, 3)
    np.testing.assert_allclose(probs.sum(axis=1), 1.0)
    assert classify_bubbles_gcn(graph, []) == ({}, {})


# --------------------------------------------------------------------------
# Trained, frozen model
# --------------------------------------------------------------------------


@pytest.mark.mandatory
def test_classify_bubbles_gcn_numpy_merge_split_none() -> None:
    for graph, expected in (
        (error_bubble(), "merge"),
        (strain_bubble(), "split"),
        (_neutral_bubble(), "none"),
    ):
        bubbles = detect_bubbles(graph)
        posts, decs = classify_bubbles_gcn(graph, bubbles, backend="numpy")
        post = posts[bubbles[0].bubble_id]
        assert decs[bubbles[0].bubble_id].action == expected
        assert post.model_version == "gcn-numpy-1"
        assert abs((post.p_error + post.p_strain + post.p_other) - 1.0) < 1e-6

    with pytest.raises(ValueError, match="unknown GCN backend"):
        classify_bubbles_gcn(strain_bubble(), detect_bubbles(strain_bubble()), backend="invalid")


@pytest.mark.mandatory
def test_inference_cgt_has_no_labels_and_is_not_mutated(monkeypatch: pytest.MonkeyPatch) -> None:
    seen: list[object] = []
    original = ml_launch.infer_launch_gcn

    def _spy(model, cgt):
        seen.append(cgt.node_labels)
        return original(model, cgt)

    monkeypatch.setattr(ml_launch, "infer_launch_gcn", _spy)
    graph = strain_bubble()
    classify_bubbles_gcn(graph, detect_bubbles(graph))
    assert seen == [None]

    cgt, _ = build_launch_cgt(graph, detect_bubbles(graph))
    assert cgt.node_labels is None
    before = _cgt_snapshot(cgt)
    infer_launch_gcn(load_default_launch_gcn(), cgt)
    _assert_same_cgt(before, cgt)


@pytest.mark.mandatory
def test_inference_ignores_node_labels_and_uses_frozen_weights() -> None:
    graph = strain_bubble()
    bubbles = detect_bubbles(graph)
    model = load_default_launch_gcn()
    weights_before = np.array(model.node_weight, copy=True)

    plain, _ = build_launch_cgt(graph, bubbles)
    ids = [row["source_id"] for row in plain.mapping]
    zeros, _ = build_launch_cgt(graph, bubbles, node_labels={uid: 0 for uid in ids})
    ones, _ = build_launch_cgt(graph, bubbles, node_labels={uid: 1 for uid in ids})
    p_plain = infer_launch_gcn(model, plain)[1]
    np.testing.assert_array_equal(infer_launch_gcn(model, zeros)[1], p_plain)
    np.testing.assert_array_equal(infer_launch_gcn(model, ones)[1], p_plain)
    np.testing.assert_array_equal(model.node_weight, weights_before)

    # Changing the stored weights changes predictions deterministically.
    forced_none = copy.deepcopy(model)
    forced_none.node_weight = np.zeros_like(model.node_weight)
    forced_none.node_bias = np.array([10.0, 0.0, 0.0])
    _, decs = classify_bubbles_gcn(graph, bubbles, model=forced_none)
    assert decs[bubbles[0].bubble_id].action == "none"
    forced_split = copy.deepcopy(model)
    forced_split.node_weight = np.zeros_like(model.node_weight)
    forced_split.node_bias = np.array([0.0, 0.0, 10.0])
    posts, decs = classify_bubbles_gcn(graph, bubbles, model=forced_split)
    assert decs[bubbles[0].bubble_id].action == "split"
    assert posts[bubbles[0].bubble_id].p_strain > 0.99


@pytest.mark.mandatory
def test_edge_features_are_used() -> None:
    graph = strain_bubble()
    cgt, _ = build_launch_cgt(graph, detect_bubbles(graph))
    model = load_default_launch_gcn()
    base = infer_launch_gcn(model, cgt)[1]
    changed_model = copy.deepcopy(model)
    # Give the incident-edge block a non-zero weight on the split class.
    offset = 3 * len(NODE_FEATURE_NAMES)
    changed_model.node_weight[offset, 2] += 5.0
    a = infer_launch_gcn(changed_model, cgt)[1]
    altered = copy.deepcopy(cgt)
    altered.edge_features = np.asarray(altered.edge_features) + 3.0
    b = infer_launch_gcn(changed_model, altered)[1]
    assert not np.allclose(a, b)
    assert base.shape == a.shape


@pytest.mark.mandatory
def test_low_probability_prediction_yields_none() -> None:
    graph = error_bubble()
    bubbles = detect_bubbles(graph)
    _, decs = classify_bubbles_gcn(graph, bubbles)
    assert decs[bubbles[0].bubble_id].action == "merge"

    model = load_default_launch_gcn()
    weak = copy.deepcopy(model)
    weak.node_weight = np.zeros_like(model.node_weight)
    # softmax([0.2, 0.4, 0.0]) gives p_merge about 0.40, below min_confidence 0.6.
    weak.node_bias = np.array([0.2, 0.4, 0.0])
    posts, decs = classify_bubbles_gcn(graph, bubbles, model=weak)
    post = posts[bubbles[0].bubble_id]
    assert post.decision == "error"
    assert 0.3 < post.p_error < 0.6
    assert decs[bubbles[0].bubble_id].action == "none"

    _, decs = classify_bubbles_gcn(graph, bubbles, model=weak, min_confidence=0.3)
    assert decs[bubbles[0].bubble_id].action == "merge"


@pytest.mark.mandatory
def test_save_load_round_trip(tmp_path: Path) -> None:
    model = load_default_launch_gcn()
    path = tmp_path / "model.json"
    save_launch_gcn(model, path)
    loaded = load_launch_gcn(path)
    assert loaded.backend == model.backend
    assert loaded.class_names == ["none", "merge", "split"]
    np.testing.assert_array_equal(loaded.center, model.center)
    np.testing.assert_array_equal(loaded.edge_scale, model.edge_scale)
    for graph in (error_bubble(), strain_bubble(), _neutral_bubble()):
        cgt, _ = build_launch_cgt(graph, detect_bubbles(graph))
        np.testing.assert_array_equal(infer_launch_gcn(model, cgt)[1], infer_launch_gcn(loaded, cgt)[1])


@pytest.fixture(scope="module")
def trained():
    train, heldout = build_dataset()
    pairs = []
    for sample in train:
        cgt, _ = build_launch_cgt(sample.graph, sample.bubbles)
        pairs.append((cgt, sample.node_labels))
    model, metrics = train_launch_gcn(pairs, seed=0)
    return model, metrics, train, heldout


@pytest.mark.mandatory
def test_training_is_deterministic_and_generalises(trained) -> None:
    model, metrics, train, heldout = trained
    assert {s.seed for s in train}.isdisjoint({s.seed for s in heldout})
    train2, _ = build_dataset()
    pairs = []
    for sample in train2:
        cgt, _ = build_launch_cgt(sample.graph, sample.bubbles)
        pairs.append((cgt, sample.node_labels))
    again, _ = train_launch_gcn(pairs, seed=0)
    np.testing.assert_array_equal(again.node_weight, model.node_weight)
    np.testing.assert_array_equal(again.node_bias, model.node_bias)

    held = evaluate_bubbles(model, heldout)
    assert held["accuracy"] >= 0.85
    assert held["macro_f1"] >= 0.85
    # Scaling is fitted on training graphs only and reused unchanged.
    assert model.center.shape == (len(NODE_FEATURE_NAMES),)


@pytest.mark.mandatory
def test_shipped_checkpoint_matches_heldout_quality() -> None:
    _, heldout = build_dataset()
    held = evaluate_bubbles(load_default_launch_gcn(), heldout)
    assert held["accuracy"] >= 0.85
    assert held["macro_f1"] >= 0.85


# --------------------------------------------------------------------------
# Search
# --------------------------------------------------------------------------


def _run_search(algo: str, graph, mode: str, **kwargs):
    if algo == "greedy":
        return greedy_search(graph, max_iterations=5, mode=mode, **kwargs)
    if algo == "beam":
        return beam_search(graph, beam_width=2, max_iterations=4, mode=mode, **kwargs)
    return mcmc_search(graph, n_steps=10, seed=1, mode=mode, **kwargs)


@pytest.mark.mandatory
@pytest.mark.parametrize("algo", ["greedy", "beam", "mcmc"])
@pytest.mark.parametrize("mode", ["gcn", "gcn_numpy"])
def test_search_algorithms_with_gcn_mode(algo: str, mode: str) -> None:
    err_res = _run_search(algo, error_bubble(), mode)
    assert len(err_res.launch_decisions) == 1
    assert err_res.launch_decisions[0].action == "merge"
    assert err_res.launch_decisions[0].posterior.model_version == "gcn-numpy-1"
    assert len(err_res.edits) >= 1
    assert all(edit.edit_type in {"pop", "merge"} for edit in err_res.edits)

    strain_res = _run_search(algo, strain_bubble(), mode)
    assert len(strain_res.launch_decisions) == 1
    assert strain_res.launch_decisions[0].action == "split"
    assert strain_res.launch_decisions[0].posterior.model_version == "gcn-numpy-1"
    assert len(strain_res.edits) >= 1
    assert all(edit.edit_type == "split" for edit in strain_res.edits)

    neutral_res = _run_search(algo, _neutral_bubble(), mode)
    assert len(neutral_res.launch_decisions) == 1
    assert neutral_res.launch_decisions[0].action == "none"
    assert neutral_res.edits == []


@pytest.mark.mandatory
def test_search_accepts_explicit_model() -> None:
    model = copy.deepcopy(load_default_launch_gcn())
    model.node_weight = np.zeros_like(model.node_weight)
    model.node_bias = np.array([10.0, 0.0, 0.0])
    res = greedy_search(error_bubble(), max_iterations=3, mode="gcn", ml_model=model)
    assert res.launch_decisions[0].action == "none"
    assert res.edits == []


@pytest.mark.mandatory
def test_gcn_pyg_backend_dispatch() -> None:
    graph = strain_bubble()
    bubbles = detect_bubbles(graph)
    with pytest.raises(ValueError, match="backend='pyg' needs a trained PyG"):
        classify_bubbles_gcn(graph, bubbles, backend="pyg")
    with pytest.raises(ValueError, match="does not match"):
        classify_bubbles_gcn(graph, bubbles, backend="pyg", model=load_default_launch_gcn())
    if not HAS_PYG:
        pyg_shell = copy.deepcopy(load_default_launch_gcn())
        pyg_shell.backend = "pyg"
        pyg_shell.model_version = "gcn-pyg-1"
        with pytest.raises(ImportError, match="torch"):
            classify_bubbles_gcn(graph, bubbles, backend="pyg", model=pyg_shell)
        with pytest.raises(ImportError, match="torch"):
            train_launch_gcn([(build_launch_cgt(graph, bubbles)[0], {row["source_id"]: 0 for row in build_launch_cgt(graph, bubbles)[0].mapping})], backend="pyg")
        with pytest.raises(ValueError, match="backend='pyg' needs a trained PyG"):
            greedy_search(graph, max_iterations=2, mode="gcn_pyg")
        with pytest.raises(ImportError, match="torch"):
            greedy_search(graph, max_iterations=2, mode="gcn_pyg", ml_model=pyg_shell)


@pytest.mark.mandatory
@pytest.mark.skipif(not HAS_PYG, reason="torch and torch_geometric are not installed")
def test_gcn_pyg_trained_model_inference() -> None:  # pragma: no cover - optional dependency
    train, heldout = build_dataset()
    pairs = [(build_launch_cgt(s.graph, s.bubbles)[0], s.node_labels) for s in train]
    model, _ = train_launch_gcn(pairs, backend="pyg", epochs=200, learning_rate=0.01)
    assert model.backend == "pyg" and model.pyg_state
    held = evaluate_bubbles(model, heldout)
    assert held["accuracy"] >= 0.85
    res = greedy_search(strain_bubble(), max_iterations=4, mode="gcn_pyg", ml_model=model)
    assert res.launch_decisions[0].posterior.model_version == "gcn-pyg-1"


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


@pytest.mark.mandatory
def test_installed_package_ships_checkpoint(repo_root: Path, tmp_path: Path) -> None:
    target = tmp_path / "site"
    build = subprocess.run(
        [sys.executable, "-m", "pip", "install", "-q", "--no-deps", "--no-build-isolation",
         "--target", str(target), str(repo_root)],
        capture_output=True, text=True, cwd=tmp_path,
    )
    assert build.returncode == 0, build.stderr
    assert (target / "bubbleblower" / "data" / "launch_gcn_v1.json").is_file()
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PYTHONPATH"] = str(target) + os.pathsep + os.environ.get("PYTHONPATH", "")
    run = subprocess.run(
        [sys.executable, "-c",
         "from bubbleblower.ml_launch import load_default_launch_gcn as f; m = f(); print(m.backend, m.model_version)"],
        capture_output=True, text=True, cwd=tmp_path, env=env,
    )
    assert run.returncode == 0, run.stderr
    assert run.stdout.strip() == "numpy gcn-numpy-1"
