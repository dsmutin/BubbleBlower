"""Audit length accounting independently of the tree and acceptance rule."""

from dataclasses import replace
from pathlib import Path
import runpy

import pytest

from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import merge_adjacent, pop_branch, revert, split_instance
from bubbleblower.fixtures import error_bubble
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.sequence_search import sequence_search
from bubbleblower.trajectory_reward import Lengths, lengths, safe_completion, utility
from bubbleblower.structure import structure

pytestmark = pytest.mark.mandatory


def _graph(nodes, edges):
    g = records_to_tocumg(
        graph_id="length", colors=[],
        nodes=[dict(id=k, sequence="ACGT", coverage=10, colors=[]) for k in nodes],
        links=[dict(id=a+b, source=a, target=b, coverage=5, colors=[]) for a, b in edges])
    for edge in g.cdbg.links:
        edge.overlap = 0
    return g


def test_a_split_never_earns_more_than_the_original_and_joins_do_not_erase_debt():
    g = _graph("LRXAB", ["LX", "RX", "XA", "XB"])
    x = g.unitig_id_for_member("X")
    child, split = split_instance(g, x, [["LX", "XA"], ["RX", "XB"]])
    assert lengths(g, g) == Lengths(20, 0, 0, 0)
    assert lengths(g, child, (split,)) == Lengths(20, 20, 0, 4)
    joined, merge = merge_adjacent(child, "LX", allow_uncoloured=True)
    assert lengths(g, joined, (split, merge)) == Lengths(20, 20, 0, 4)
    with pytest.raises(ValueError, match="trajectory"):
        lengths(g, child)


def test_partial_resolution_is_conservative_and_isolates_are_excluded():
    g = _graph("LRXABCD", ["LX", "RX", "XA", "XB", "XC"])
    child, split = split_instance(g, g.unitig_id_for_member("X"), [["LX", "XA"], ["RX", "XB", "XC"]])
    # Only L and A count. One copy of X remains branched, D is isolated.
    assert lengths(g, child, (split,)) == Lengths(28, 8, 0, 4)
    circle = _graph("XYZ", ["XY", "YZ", "ZX"])
    assert lengths(circle, circle) == Lengths(12, 12, 0, 0)


def test_pop_loss_is_measured_against_initial_denominator():
    graph = error_bubble()
    bubble = detect_bubbles(graph)[0]
    child, edit = pop_branch(graph, bubble, 0)
    assert lengths(graph, child, (edit,)) == Lengths(32, 24, 8, 0)


def test_normalized_tradeoffs_and_positive_length():
    base = Lengths(100, 0, 0, 0)
    kw = dict(walks=1, branches=2, initial_walks=4, initial_branches=4, lost=1, observed=2)
    assert utility(base, Lengths(100, 50, 10, 20), **kw) == pytest.approx(1.55)
    with pytest.raises(ValueError):
        utility(base, Lengths(10, 0, 0, 0), **kw)


@pytest.mark.parametrize("policy", ["beam", "mcts"])
def test_hints_are_soft_required_crossings_are_hard_and_legacy_is_unchanged(policy):
    graph = runpy.run_path(str(Path(__file__).with_name("test_continuity.py")))["_junction"]()
    uid = graph.unitig_id_for_member
    start = semantic_signature(graph)
    focus = uid("S")
    pairs = [(uid("L"), uid("A")), (uid("R"), uid("B"))]
    opts = dict(policy=policy, support=pairs, depth=2, budget=40)
    legacy = sequence_search(graph, focus, **opts)
    audit = sequence_search(graph, focus, audit_lengths=True, **opts)
    assert legacy.selected == audit.selected
    assert semantic_signature(legacy.graph) == semantic_signature(audit.graph)
    extra = (uid("L"), uid("B"))
    result = sequence_search(graph, focus, objective="length", hints=[extra, extra], **opts)
    assert any(t["lost"] == 0 and t["missing"] == 1 for t in result.trace)
    assert all(t["veto"] for t in result.trace if t["lost"])
    assert all(t["utility"] > 0 for t in result.trace if not t["veto"])
    if result.selected is not None:
        assert result.trace[result.selected]["utility"] == max(t["utility"] for t in result.trace
                                                               if not t["veto"])
    restored = result.graph
    for edit in reversed(result.edits):
        restored = revert(restored, edit)
    assert semantic_signature(restored) == start == semantic_signature(graph)
    with pytest.raises(ValueError):
        sequence_search(graph, focus, hints=[extra])
    with pytest.raises(ValueError):
        sequence_search(graph, focus, objective="length", hints=[(uid("L"), uid("R"))])


def test_finishing_a_line_next_to_a_fork_is_an_explicit_narrow_exception():
    g = _graph("LRXABCD", ["LX", "RX", "XA", "XB", "BC", "BD"])
    uid = g.unitig_id_for_member("X")
    opts = dict(objective="length", depth=1, max_extra=0)
    strict = sequence_search(g, uid, **opts)
    assert not strict.edits
    assert {t["veto"] for t in strict.trace} == {"unresolved_fragmentation"}
    result = sequence_search(g, uid, allow_completed_components=True, **opts)
    assert result.edits and result.trace[result.selected]["completion_exception"]
    before, after = structure(g), structure(result.graph)
    initial, final = lengths(g, g), lengths(g, result.graph, result.edits)
    assert after.lines == 1 and after.branched == 1 and final.resolved == 8
    for field in ("free_ends", "branched", "isolated"):
        changed = replace(after, **{field: getattr(before, field) + 1})
        assert not safe_completion(before, changed, initial, final)
    assert not safe_completion(before, after, initial, replace(final, deleted=1))
    with pytest.raises(ValueError):
        sequence_search(g, uid, allow_completed_components=True)
