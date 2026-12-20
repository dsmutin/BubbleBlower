"""Tests for the merge / split / none launch criterion and its gating in search."""

from __future__ import annotations

import pytest

from bubbleblower.classify import LaunchDecision, choose_launch_action
from bubbleblower.detect import detect_bubbles
from bubbleblower.features import extract_features
from bubbleblower.fixtures import error_bubble, strain_bubble
from bubbleblower.search import beam_search, greedy_search, mcmc_search


def _neutral_bubble():
    graph = strain_bubble().copy()
    for unitig in graph.cdbg.unitigs:
        unitig.color_ids = []
        graph.node_coverage[unitig.unitig_id] = 20.0
    for row in graph.cdbg.mapping:
        row.color_ids = []
    return graph


@pytest.mark.mandatory
def test_choose_launch_action_merge_split_none() -> None:
    err_g = error_bubble()
    err_b = detect_bubbles(err_g)[0]
    err_dec = choose_launch_action(extract_features(err_g, err_b), mode="coverage")
    assert isinstance(err_dec, LaunchDecision)
    assert err_dec.action == "merge"

    strain_g = strain_bubble()
    strain_b = detect_bubbles(strain_g)[0]
    strain_dec = choose_launch_action(extract_features(strain_g, strain_b), mode="multimodal")
    assert strain_dec.action == "split"

    neutral_g = _neutral_bubble()
    neutral_b = detect_bubbles(neutral_g)[0]
    neutral_dec = choose_launch_action(extract_features(neutral_g, neutral_b), mode="coverage")
    assert neutral_dec.action == "none"


@pytest.mark.mandatory
@pytest.mark.parametrize("algo", ["greedy", "beam", "mcmc"])
def test_all_search_algorithms_respect_launch_decisions(algo: str) -> None:
    def _run(graph, *, mode: str):
        if algo == "greedy":
            return greedy_search(graph, max_iterations=5, mode=mode)
        if algo == "beam":
            return beam_search(graph, beam_width=2, max_iterations=4, mode=mode)
        return mcmc_search(graph, n_steps=10, seed=1, mode=mode)

    # 1. merge -> pop or colour-union merge, never split
    err_res = _run(error_bubble(), mode="coverage")
    assert len(err_res.launch_decisions) == 1
    assert err_res.launch_decisions[0].action == "merge"
    assert len(err_res.edits) >= 1
    assert all(edit.edit_type in {"pop", "merge"} for edit in err_res.edits)

    # 2. split -> only split, never pop
    strain_res = _run(strain_bubble(), mode="multimodal")
    assert len(strain_res.launch_decisions) == 1
    assert strain_res.launch_decisions[0].action == "split"
    assert len(strain_res.edits) >= 1
    assert all(edit.edit_type == "split" for edit in strain_res.edits)

    # 3. none -> zero edits
    neutral_res = _run(_neutral_bubble(), mode="coverage")
    assert len(neutral_res.launch_decisions) == 1
    assert neutral_res.launch_decisions[0].action == "none"
    assert neutral_res.edits == []
