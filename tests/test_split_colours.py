"""Tests for split_instance colour partitioning: binary masks and [0, 1] weights."""

from __future__ import annotations

import pytest

from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import revert, split_instance
from bubbleblower.fixtures import strain_bubble
from bubbleblower.graph import semantic_signature


@pytest.mark.mandatory
def test_split_instance_binary_colour_mask_and_rollback() -> None:
    graph = strain_bubble()
    bubble = detect_bubbles(graph)[0]
    source_colors = list(graph.unitig(bubble.source).color_ids)
    assert len(source_colors) >= 2
    c0, c1 = source_colors[0], source_colors[1]
    groups = [[branch.links[0]] for branch in bubble.branches]
    original_sig = semantic_signature(graph)

    # Dict 0/1 mask
    edited, edit = split_instance(
        graph,
        bubble.source,
        groups,
        colour_masks=[{c0: 1, c1: 0}, {c0: 0, c1: 1}],
    )
    a, b = edit.target_ids
    assert edited.unitig(a).color_ids == [c0]
    assert edited.unitig(b).color_ids == [c1]
    assert edited.colour_weights == {}

    restored = revert(edited, edit)
    assert semantic_signature(restored) == original_sig
    assert restored.unitig(bubble.source).color_ids == source_colors
    assert restored.colour_weights == {}

    # Set mask
    edited_set, edit_set = split_instance(
        graph,
        bubble.source,
        groups,
        colour_masks=[{c0}, {c1}],
    )
    sa, sb = edit_set.target_ids
    assert edited_set.unitig(sa).color_ids == [c0]
    assert edited_set.unitig(sb).color_ids == [c1]

    with pytest.raises(ValueError, match="binary mask"):
        split_instance(graph, bubble.source, groups, colour_masks=[{c0: 2}, {c1: 1}])


@pytest.mark.mandatory
def test_split_instance_gradual_colour_weights_and_rollback() -> None:
    graph = strain_bubble()
    bubble = detect_bubbles(graph)[0]
    source_colors = list(graph.unitig(bubble.source).color_ids)
    assert len(source_colors) >= 2
    c0, c1 = source_colors[0], source_colors[1]
    groups = [[branch.links[0]] for branch in bubble.branches]
    original_sig = semantic_signature(graph)

    edited, edit = split_instance(
        graph,
        bubble.source,
        groups,
        colour_weights=[{c0: 0.75, c1: 0.0}, {c0: 0.25, c1: 1.0}],
    )
    a, b = edit.target_ids
    assert edited.unitig(a).color_ids == [c0]
    assert edited.unitig(b).color_ids == [c0, c1]
    assert edited.colour_weights[a] == {c0: 0.75, c1: 0.0}
    assert edited.colour_weights[b] == {c0: 0.25, c1: 1.0}

    restored = revert(edited, edit)
    assert semantic_signature(restored) == original_sig
    assert restored.unitig(bubble.source).color_ids == source_colors
    assert restored.colour_weights == {}

    with pytest.raises(ValueError, match="in \\[0, 1\\]"):
        split_instance(graph, bubble.source, groups, colour_weights=[{c0: 1.5}, {c1: 0.5}])

    with pytest.raises(ValueError, match="at most one"):
        split_instance(
            graph,
            bubble.source,
            groups,
            colour_masks=[{c0}, {c1}],
            colour_weights=[{c0: 1.0}, {c1: 1.0}],
        )
