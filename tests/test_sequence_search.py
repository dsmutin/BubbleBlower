"""Private losses, ordered ancestry, rollback and search controls."""

from pathlib import Path
import runpy

import pytest

from bubbleblower.edits import merge_adjacent, revert, split_instance
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.sequence_search import sequence_search, through_pairs

pytestmark = pytest.mark.mandatory


def _junction():
    return runpy.run_path(str(Path(__file__).with_name("test_continuity.py")))["_junction"]()


@pytest.mark.parametrize("policy", ["mcts", "beam"])
def test_winner_crosses_a_real_loss_and_keeps_both_crossings(policy):
    graph = _junction()
    signature = semantic_signature(graph)
    uid = graph.unitig_id_for_member
    pairs = {frozenset((uid(x), uid(y))) for x, y in ("LA", "RB")}
    opts = dict(policy=policy, support=pairs, depth=2, budget=40)
    result = sequence_search(graph, uid("S"), **opts)
    assert [e.edit_type for e in result.edits] == ["split", "merge"]
    end = result.trace[result.selected]
    assert end["gain"] > 0 and end["veto"] is None
    assert result.trace[end["parent"]]["gain"] < 0
    assert any(t["op"] == "pop" and t["lost"] for t in result.trace)
    assert through_pairs(graph, result.graph, uid("S"), result.edits) == pairs
    assert not sequence_search(graph, uid("S"), monotone=True, **opts).edits
    undone = result.graph
    for edit in reversed(result.edits):
        undone = revert(undone, edit)
    assert semantic_signature(undone) == signature == semantic_signature(graph)
    assert result.attempts <= 40 and not result.invalid


def test_ordered_ancestry_survives_two_joins_without_assuming_colours():
    graph = records_to_tocumg(
        graph_id="plain", colors=[],
        nodes=[dict(id=k, sequence="ACGT", coverage=10, colors=[]) for k in "LRXAB"],
        links=[dict(id=a+b, source=a, target=b, coverage=5, colors=[])
               for a, b in ["LX", "RX", "XA", "XB"]])
    for link in graph.cdbg.links:
        link.overlap = 0
    uid = graph.unitig_id_for_member
    child, split = split_instance(graph, uid("X"), [["LX", "XA"], ["RX", "XB"]])
    with pytest.raises(ValueError, match="non-empty"):
        merge_adjacent(child, "LX", union_colours=True)
    mid, first = merge_adjacent(child, "LX", allow_uncoloured=True)
    out, second = merge_adjacent(mid, "XA", allow_uncoloured=True)
    steps = (split, first, second)
    assert through_pairs(graph, out, uid("X"), steps) == {
        frozenset((uid("L"), uid("A"))), frozenset((uid("R"), uid("B")))}
    assert not out.cdbg.colors and not out.colour_weights
    for step in reversed(steps):
        out = revert(out, step)
    assert semantic_signature(out) == semantic_signature(graph)


def test_attempt_limit_stop_and_reproducibility():
    graph = _junction()
    uid = graph.unitig_id_for_member("S")
    a = sequence_search(graph, uid, seed=7, budget=8, min_gain=1e6)
    b = sequence_search(graph, uid, seed=7, budget=8, min_gain=1e6)
    assert a.trace == b.trace and a.attempts == 8
    assert a.selected is None and not a.edits
    assert semantic_signature(a.graph) == semantic_signature(graph)
    for bad in [dict(depth=0), dict(policy="other"), dict(max_instances=2),
                dict(budget=False), dict(support=[(uid, "not-an-arm")])]:
        with pytest.raises(ValueError):
            sequence_search(graph, uid, **bad)
