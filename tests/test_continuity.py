"""Check a temporarily losing split, end safety and atomic replay."""

import pytest

from bubbleblower.cli import main
from bubbleblower.continuity import split_merges, unresolved_walks
from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import revert
from bubbleblower.fixtures import TAXA, error_bubble
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.junction import junction_beam
from bubbleblower.order_audit import fingerprints
from bubbleblower.report import write_result
from bubbleblower.search import greedy_search, propose_edits
from bubbleblower.structure import end_degrees, structure

pytestmark = pytest.mark.mandatory


def _junction():
    a, b = 10, 12
    cov = dict(L=a, R=b, S=a + b, A=a, B=b, T=a + b)
    labels = dict(L=[0], R=[1], S=[], A=[0], B=[1], T=[0, 1])
    g = records_to_tocumg(
        graph_id="junction", colors=TAXA[:2],
        nodes=[dict(id=k, sequence="ACGT", coverage=v, colors=labels[k]) for k, v in cov.items()],
        links=[dict(id=x + y, source=x, target=y, colors=[label], coverage=(a, b)[label])
               for x, y, label in [("L", "S", 0), ("R", "S", 1), ("S", "A", 0),
                                   ("S", "B", 1), ("A", "T", 0), ("B", "T", 1)]],
    )
    for link in g.cdbg.links:
        link.overlap = 0
    # Routing evidence lives on links. Incoming flow is uneven but totals 22.
    g.link_coverage.update(LS=15, RS=7)
    g.validate()
    return g


def _run(g, **kwargs):
    return greedy_search(g, ranking="continuity", route_by="sample", max_iterations=1,
                         max_debranch=0, **kwargs)


def test_temporary_loss_can_win_as_one_reversible_transaction(tmp_path):
    g = _junction()
    original = semantic_signature(g)
    frames, trace = [], []
    result = _run(g, frames=frames, candidate_trace=trace)
    assert [step.edit_type for step in result.edits] == ["split_merge"]
    step = result.edits[0]
    split, merge = step.payload["parts"]
    assert split.proposal and merge.proposal
    assert step.payload["split_local_gain"] < 0
    assert step.payload["global_gain"] > 0.001
    assert step.payload["component_gain"] > 0.001
    assert step.payload["branch_gain"] == 2
    assert step.payload["walk_gain"] > 0
    assert len(frames) == len(result.scores) == 2
    assert semantic_signature(frames[1]) == semantic_signature(result.graph)
    assert semantic_signature(g) == original
    assert semantic_signature(revert(result.graph, step)) == original
    assert fingerprints(g, result.graph, [step]) == fingerprints(g, result.graph, [split, merge])
    assert any(r["operation"] == "split" and not r["local_ok"] for r in trace)
    assert semantic_signature(_run(g).graph) == semantic_signature(result.graph)
    write_result(result, tmp_path)
    history = (tmp_path / "edit_history.tsv").read_text().splitlines()
    assert len(history) == 2 and "split_merge" in history[1] and "split_local_gain=" in history[1]


@pytest.mark.parametrize("overlap", [None, 1])
def test_unknown_or_inconsistent_overlap_never_unlocks_a_merge(overlap):
    graph = _junction()
    for link in graph.cdbg.links:
        link.overlap = overlap
    trace = []
    assert not _run(graph, candidate_trace=trace).edits
    assert not any(row["operation"] == "split_merge" for row in trace)


def test_budget_and_score_gates_are_never_bypassed():
    graph = _junction()
    assert not _run(graph, max_instances=len(graph.cdbg.unitigs)).edits
    assert not _run(graph, min_score_gain=1000).edits
    assert not _run(graph, max_runtime_s=0).edits
    assert not greedy_search(graph, ranking="balanced", route_by="sample", max_iterations=1).edits
    child, split = next((c, e) for c, e in propose_edits(
        graph, detect_bubbles(graph)[0], route_by="sample") if e.payload.get("route_by"))
    assert not list(split_merges(child, split, end_degrees(graph), deadline=0))


def test_pop_completes_a_line_and_removes_all_unresolved_walks():
    g = error_bubble()
    result = greedy_search(g, ranking="continuity", max_iterations=1)
    assert [step.edit_type for step in result.edits] == ["pop"]
    assert unresolved_walks(result.graph, structure(result.graph)) == 0
    assert result.edits[0].payload["walk_gain"] == unresolved_walks(g, structure(g))


def test_cli_exposes_continuity_and_explicit_routing(tmp_path):
    assert main(["--search", "continuity", "--route-by", "sample", "--out-dir", str(tmp_path)]) == 0
    assert (tmp_path / "edit_history.tsv").exists()


def test_targeted_beam_can_recover_a_losing_first_move_and_undo_both_steps():
    g = _junction()
    uid = g.unitig_id_for_member("S")
    root = semantic_signature(g)
    result = junction_beam(g, uid, width=2)
    winner = result.trace[result.selected]
    assert winner["kind"] == "join" and winner["global_gain"] > 0
    assert result.trace[winner["parent"]]["local_gain"] < 0
    assert {row["parent"] for row in result.trace if row["kind"] == "join"} == {0, 1}
    undone = result.graph
    for edit in reversed(result.edits):
        undone = revert(undone, edit)
    assert semantic_signature(undone) == root == semantic_signature(g)
    assert len(junction_beam(g, uid, depth=1).edits) == 1
    limited = junction_beam(g, uid, max_trials=1)
    assert limited.truncated and not limited.edits
    assert semantic_signature(limited.graph) == root
