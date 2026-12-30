"""Distinguish commuting changes from competing endpoints on small graph fixtures."""

from dataclasses import replace

import pytest
from metametro.contracts.colouring import WEIGHTED_POLICY
from metametro.formats.cdbg.io import dump_cdbg, load_cdbg

from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import duplicate_instance, pop_branch, revert, split_instance
from bubbleblower.fixtures import nested_bubbles, strain_bubble
from bubbleblower.graph import from_cdbg, semantic_signature
from bubbleblower.score import colour_consistency, score_graph
from bubbleblower.search import greedy_search, propose_edits, split_priority

pytestmark = pytest.mark.mandatory


def test_disjoint_pops_commute_after_redetection():
    def apply(order):
        graph = nested_bubbles()
        for member in order:
            source = graph.unitig_id_for_member(member)
            bubble = next(b for b in detect_bubbles(graph) if b.source == source)
            graph, _ = pop_branch(graph, bubble, 0)
        assert not detect_bubbles(graph)
        return semantic_signature(graph)

    assert apply("SU") == apply("US")


def test_competing_splits_remove_the_bubble_but_differ_in_topology(tmp_path):
    graph = strain_bubble()
    bubble, = detect_bubbles(graph)
    candidates = [(g, e) for g, e in propose_edits(graph, bubble) if e.edit_type == "split"]
    (left, first), (right, second) = candidates
    assert first.source_ids == (bubble.source,)
    assert second.source_ids == (bubble.sink,)
    assert not detect_bubbles(left) and not detect_bubbles(right)
    assert score_graph(left).n_forks == 0
    assert score_graph(right).n_forks == 1
    assert score_graph(left).total > score_graph(right).total > score_graph(graph).total
    assert greedy_search(graph).edits[0].source_ids == first.source_ids
    assert "split_priority=" in first.reason
    for new_id in first.target_ids:
        assert left.unitig(new_id).color_ids == [0, 1]
    assert colour_consistency(left) == colour_consistency(graph) == 0.0
    popped, _ = pop_branch(graph, bubble, 0)
    assert colour_consistency(popped) < 0
    dump_cdbg(left.cdbg, tmp_path)
    reloaded = from_cdbg(load_cdbg(tmp_path), left.node_coverage, left.link_coverage)
    assert colour_consistency(reloaded) == 0.0
    assert "bubbleblower_split_families" not in revert(left, first).cdbg.metadata


def test_split_order_prefers_clear_branch_ends_then_flow():
    g = strain_bubble()
    b, = detect_bubbles(g)
    g.link("eSA").color_ids = [0, 1]
    assert split_priority(g, b, "source") == (0, 2, 1, 0.0)
    assert split_priority(g, b, "sink") == (0, 2, 0, 0.0)
    edits = [e for _, e in propose_edits(g, b) if e.edit_type == "split"]
    assert edits[0].source_ids == (b.sink,)
    g.link("eSA").color_ids = [0]
    g.link_coverage["eSA"] = 0.0
    assert split_priority(g, b, "source") == (0, 2, 0, 0.25)
    g.cdbg.links.reverse()
    assert split_priority(g, detect_bubbles(g)[0], "source") == (0, 2, 0, 0.25)


def test_extra_links_count_as_copies_and_pop_ties_use_branch_order():
    graph = nested_bubbles()
    b = next(b for b in detect_bubbles(graph) if b.source == graph.unitig_id_for_member("S"))
    assert split_priority(graph, b, "source")[0] == 0
    assert split_priority(graph, b, "sink")[0] == 2
    _, edit = next(propose_edits(graph, b))
    assert edit.edit_type == "pop" and edit.source_ids == tuple(b.branches[0].path)
    graph.node_coverage[b.branches[1].path[0]] = 0
    assert all(e.edit_type != "pop" for _, e in propose_edits(graph, b))


@pytest.mark.parametrize("flows,expected", [((30, 90), (0.2, 0.6)), ((0, 90), (0, 0.8)), ((0, 0), (0.4, 0.4))])
def test_mixed_layers_and_zero_shares(flows, expected):
    graph = strain_bubble()
    graph.cdbg.colors = [dict(row, namespace=ns) for row, ns in zip(graph.cdbg.colors, ["signal", "new_layer"])]
    graph.colour_policies["signal"] = WEIGHTED_POLICY
    source = graph.unitig_id_for_member("S")
    graph.link_coverage["eSA"], graph.link_coverage["eSB"] = flows
    graph.colour_weights[source] = {0: 0.8, 1: 0.6}
    graph.cdbg.color_weights = [
        dict(target_type="node", target_id="S", color_id="0", weight="0.8"),
        dict(target_type="node", target_id="S", color_id="1", weight="0.6"),
        dict(target_type="edge", target_id="eSA", color_id="0", weight="0.3"),
    ]
    graph.validate()
    split, edit = split_instance(graph, source, [["eSA"], ["eSB"]])
    for uid, value in zip(edit.target_ids, expected):
        assert split.unitig(uid).color_ids == [0, 1]
        assert split.colour_weights[uid] == pytest.approx({0: value, 1: 0.6})
        member, = split.unitig(uid).members
        assert {int(r["color_id"]): float(r["weight"]) for r in split.cdbg.color_weights
                if r["target_id"] == member} == pytest.approx({0: value, 1: 0.6})
    assert graph.cdbg.color_weights[-1] in split.cdbg.color_weights
    assert sum(split.node_coverage[u] for u in edit.target_ids) == pytest.approx(120.0)
    for result, operation in [(split, edit), duplicate_instance(graph, source)]:
        restored = revert(result, operation)
        assert restored.cdbg.color_weights == graph.cdbg.color_weights
        assert restored.colour_weights == graph.colour_weights


def test_pop_removes_only_deleted_observations_and_restores_exact_rows():
    graph = strain_bubble()
    graph.cdbg.color_weights = [
        dict(target_type="node", target_id="A", color_id="0", weight="0.40"),
        dict(target_type="edge", target_id="eSA", color_id="0", weight="0.2"),
        dict(target_type="node", target_id="S", color_id="0", weight="0.9"),
    ]
    popped, edit = next(propose_edits(graph, detect_bubbles(graph)[0]))
    assert popped.cdbg.color_weights == graph.cdbg.color_weights[-1:]
    assert revert(popped, edit).cdbg.color_weights == graph.cdbg.color_weights


def test_split_keeps_reverse_twins_together_without_copying_them():
    graph = strain_bubble()
    source = graph.unitig_id_for_member("S")
    edge = graph.link("eSA")
    twin = replace(edge, link_id="rcSA", source=edge.target, target=edge.source, orientation="--")
    graph.cdbg.links.append(twin)
    graph.link_coverage[twin.link_id] = 30
    graph.cdbg.color_weights = [dict(target_type="edge", target_id="rcSA", color_id="0", weight="0.7")]
    graph.validate()
    split, edit = split_instance(graph, source, [["eSA"], ["eSB"]])
    assert len(split.cdbg.links) == len(graph.cdbg.links)
    assert split.link("rcSA").target == split.link("eSA").source
    assert split.cdbg.color_weights == graph.cdbg.color_weights
    assert split.node_coverage[edit.target_ids[0]] == 30
    with pytest.raises(ValueError, match="reverse twins"):
        split_instance(graph, source, [["eSA"], ["eSB", "rcSA"]])
