"""Selective split conservation, bounded UCT and withheld-view checks."""

from pathlib import Path
import runpy

import pytest
from metametro.contracts.colouring import WEIGHTED_POLICY

from bubbleblower.edits import revert, split_instance
from bubbleblower.fixtures import TAXA
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.junction import junction_beam
from bubbleblower.route_mcts import RouteTree
from bubbleblower.score import read_support_score

pytestmark = pytest.mark.mandatory


def _graph():
    edges = [("a", "x", 10), ("b", "x", 20), ("c", "x", 30),
             ("x", "d", 5), ("x", "e", 25), ("x", "f", 30)]
    graph = records_to_tocumg(
        graph_id="shared", colors=TAXA[:1],
        nodes=[dict(id=k, sequence="ACGT", coverage=v, colors=[0])
               for k, v in zip("abcxdef", [10, 20, 30, 60, 5, 25, 30])],
        links=[dict(id=source + target, source=source, target=target,
                    orientation=strand, coverage=value, colors=[0])
               for a, b, value in edges
               for source, target, strand in [(a, b, "++"), (b, a, "--")]],
    )
    graph.read_support["xd"] = 7.0
    graph.cdbg.color_weights = [
        dict(target_type="edge", target_id=edge, color_id="0", weight="0.8")
        for edge in ("xd", "dx")
    ]
    graph.validate()
    return graph


GROUPS = [["ax"], ["bx", "xe"], ["cx", "xf"]]


@pytest.mark.parametrize("weighted", [False, True])
def test_share_two_of_three_preserves_evidence_twins_and_undo(weighted):
    g = _graph()
    if weighted:
        g.colour_policies["sample"] = WEIGHTED_POLICY
    start = semantic_signature(g)
    uid = g.unitig_id_for_member("x")
    child, edit = split_instance(g, uid, GROUPS, share_to={"xd": (2, 0)})
    assert len(child.cdbg.links) == 14
    assert sum(child.node_coverage[u] for u in edit.target_ids) == pytest.approx(60)
    assert edit.payload["share_to"] == {"xd": (0, 2), "dx": (0, 2)}
    for parent in ("xd", "dx"):
        copies = edit.payload["link_copies"][parent]
        assert len(copies) == 2 and copies[0] == parent
        assert [child.link_coverage[lid] for lid in copies] == pytest.approx([5/7, 30/7])
        for lid, target in zip(copies, (edit.target_ids[0], edit.target_ids[2])):
            assert target in {child.link(lid).source, child.link(lid).target}
            assert child.cdbg.metadata["edit_provenance"]["link_parents"][lid] == parent
        weights = [float(r["weight"]) for r in child.cdbg.color_weights if r["target_id"] in copies]
        assert weights == pytest.approx([0.8/7, 4.8/7] if weighted else [0.8, 0.8], abs=1e-6)
    assert read_support_score(child) == read_support_score(g)
    restored = revert(child, edit)
    assert semantic_signature(restored) == start == semantic_signature(g)
    assert restored.cdbg.color_weights == g.cdbg.color_weights
    assert restored.read_support == g.read_support


@pytest.mark.parametrize("bad", [
    {}, {"xd": (0,)}, {"dx": (0, 0)}, {"xd": (0, 3)}, {"xd": (-1, 0)},
    {"xd": (0, True)}, {"ax": (0, 1)}, {"xd": (0, 1), "dx": (1, 2)},
])
def test_no_implicit_copy_or_duplicate_physical_assignment(bad):
    g = _graph()
    with pytest.raises(ValueError):
        split_instance(g, g.unitig_id_for_member("x"), GROUPS, share_to=bad)


def test_uct_exhausts_small_tree_and_can_recover_shared_support():
    x, y = dict(a=2, b=1), dict(c=2, d=1, e=3)
    guides = [("a", "c"), ("b", "c"), ("a", "d"), ("a", "e")]
    tree = RouteTree(x, y, guides, max_extra=1)
    plans = tree.mcts(500)
    assert len(plans) == 18  # six surjections and twelve ways to share one arm
    assert set(plans) == set(tree.beam(100))
    assert plans[0].missed == 0 and plans[0].copies == 1
    assert plans[0].split_args()[1] == {"c": (0, 1)}
    assert RouteTree(x, y, guides, max_extra=0).mcts(500)[0].missed == 1
    assert tree.mcts(6, seed=13) == tree.mcts(6, seed=13)
    with pytest.raises(ValueError):
        tree.mcts(0)
    with pytest.raises(ValueError):
        RouteTree(x, y, [("a", "b")])


@pytest.mark.parametrize("mode", ["shared", "mcts"])
def test_graph_search_understands_reverse_link_ids_and_abstains_on_missing_pairs(mode):
    g = _graph()
    uid = g.unitig_id_for_member("x")
    support = [("xa", "xd"), ("bx", "dx"), ("bx", "xe"), ("cx", "xf")]
    result = junction_beam(g, uid, depth=1, routing=mode, support=support, simulations=500)
    first = result.trace[0]
    assert first["guide_misses"] == 0 and first["extra"] == 1
    blocked = junction_beam(g, uid, depth=1, routing=mode, support=support, max_extra=0)
    assert blocked.selected is None
    assert all(t["guide_misses"] > 0 for t in blocked.trace if t["kind"] == "route")


def test_holdout_cannot_change_predictions():
    evaluate = runpy.run_path(str(Path(__file__).parents[1] / "scripts/compare_multik.py"))["evaluate"]
    site = dict(uid="x", flows=[dict(a=3, b=4), dict(c=1, d=2, e=3)],
                k39=[["a", "d"]], k79=[["b", "c"]], k141=[])
    a = evaluate(site, 32, 42)
    b = evaluate(dict(site, k141=[["b", "e"]]), 32, 42)
    assert a["target"] != b["target"]
    for key in a["methods"]:
        assert a["methods"][key]["groups"] == b["methods"][key]["groups"]
