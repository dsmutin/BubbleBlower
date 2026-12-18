"""Tests for the merge / split / none launch criterion and its use in search."""

from __future__ import annotations

import pytest

from bubbleblower.classify import LaunchDecision, choose_launch_action
from bubbleblower.detect import detect_bubbles
from bubbleblower.features import extract_features
from bubbleblower.fixtures import error_bubble, strain_bubble
from bubbleblower.search import greedy_search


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

    # Drop colours on strain_bubble and equalize coverage -> ambiguous -> none
    neutral_g = strain_g.copy()
    for unitig in neutral_g.cdbg.unitigs:
        unitig.color_ids = []
        neutral_g.node_coverage[unitig.unitig_id] = 20.0
    for row in neutral_g.cdbg.mapping:
        row.color_ids = []
    neutral_b = detect_bubbles(neutral_g)[0]
    neutral_dec = choose_launch_action(extract_features(neutral_g, neutral_b), mode="coverage")
    assert neutral_dec.action == "none"


@pytest.mark.mandatory
def test_search_records_and_uses_launch_decisions() -> None:
    err_res = greedy_search(error_bubble(), max_iterations=5, mode="coverage")
    assert len(err_res.launch_decisions) == 1
    assert err_res.launch_decisions[0].action == "merge"
    assert any(edit.edit_type == "pop" for edit in err_res.edits)

    strain_res = greedy_search(strain_bubble(), max_iterations=5, mode="multimodal")
    assert len(strain_res.launch_decisions) == 1
    assert strain_res.launch_decisions[0].action == "split"
