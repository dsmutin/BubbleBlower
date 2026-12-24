"""Mandatory tests that bubble ids do not depend on link ids (#1309)."""

from __future__ import annotations

import pytest

from bubbleblower.detect import detect_bubbles
from bubbleblower.graph import records_to_tocumg

pytestmark = pytest.mark.mandatory


def _direct_parallel_links():
    """A bubble whose two branches are direct links from S to T (empty paths)."""
    return records_to_tocumg(
        graph_id="direct",
        colors=[],
        nodes=[
            {"id": "S", "sequence": "ACGTACGTAC", "colors": [], "coverage": 20.0},
            {"id": "T", "sequence": "TTGGTTGGTT", "colors": [], "coverage": 20.0},
        ],
        links=[
            {"id": "e1", "source": "S", "target": "T", "colors": [], "coverage": 10.0, "orientation": "++"},
            {"id": "e2", "source": "S", "target": "T", "colors": [], "coverage": 10.0, "orientation": "++"},
        ],
    )


def test_direct_link_bubble_id_ignores_link_ids() -> None:
    """Renaming link ids keeps the id of a bubble made of direct links."""
    graph = _direct_parallel_links()
    renamed = graph.copy()
    for link in renamed.cdbg.links:
        link.link_id = "zz_" + link.link_id
    before = detect_bubbles(graph)
    after = detect_bubbles(renamed)
    assert before
    assert all(not branch.path for bubble in before for branch in bubble.branches)
    assert [bubble.bubble_id for bubble in before] == [bubble.bubble_id for bubble in after]
