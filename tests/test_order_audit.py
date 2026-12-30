"""Check alternative first moves, fixed budgets and graph comparisons."""

from __future__ import annotations

import json

import pytest

from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import pop_branch
from bubbleblower.fixtures import error_bubble, nested_bubbles, strain_bubble
from bubbleblower.graph import semantic_signature
from bubbleblower.order_audit import audit_order, fingerprints, trace_splits
from bubbleblower.search import greedy_search

pytestmark = pytest.mark.mandatory


def test_audit_has_both_eligible_ends_and_separates_forced_pop():
    graph = strain_bubble()
    untouched = semantic_signature(graph)
    rows = list(audit_order(graph))
    assert [r["gate"] for r in rows] == ["baseline", "eligible"]
    assert rows[0]["trajectory"][0]["sources"] == greedy_search(graph).edits[0].source_ids
    assert [r["score"]["n_forks"] for r in rows] == [0, 1]
    assert len({r["topology"] for r in rows}) == 2
    assert all(r["stop"] == "exhausted" and not r["ambiguous"] for r in rows)
    forced = list(audit_order(graph, include_blocked=True))
    assert forced[:2] == rows
    assert forced[2]["trajectory"][0]["operation"] == "pop"
    assert forced[2]["gate"] == "launch"
    assert forced[2]["first_gain"] < 0
    assert semantic_signature(graph) == untouched
    json.dumps(forced, allow_nan=False)


def test_baseline_with_no_move_and_budget_are_distinct():
    graph = strain_bubble()
    rows = list(audit_order(graph, iterations=1, min_gain=1000, include_blocked=True))
    baseline, left, right, blocked = rows
    assert baseline["trajectory"] == [] and baseline["stop"] == "exhausted"
    assert left["gate"] == right["gate"] == "raw_gain"
    assert blocked["gate"] == "launch"
    assert all(row["stop"] == "budget" and len(row["trajectory"]) == 1 for row in rows[1:])
    assert len(list(audit_order(graph, max_instances=4))) == 1
    with pytest.raises(ValueError):
        list(audit_order(graph, iterations=0))


def test_equal_endpoints_after_independent_pops_have_the_same_fingerprints():
    initial = nested_bubbles()

    def replay(order):
        state = initial
        actions = []
        for m in order:
            uid = state.unitig_id_for_member(m)
            bubble = next(b for b in detect_bubbles(state) if b.source == uid)
            state, edit = pop_branch(state, bubble, 0)
            actions.append(edit)
        return fingerprints(initial, state, actions)

    assert replay("SU") == replay("US")


def test_fingerprint_detects_changes_outside_score_and_ignores_row_order():
    graph = error_bubble()
    before = fingerprints(graph, graph, [])
    child = graph.copy()
    child.cdbg.links.reverse()
    child.cdbg.unitigs.reverse()
    child.cdbg.mapping.reverse()
    assert fingerprints(graph, child, []) == before
    child.cdbg.color_weights = [
        dict(target_type="edge", target_id="eSA", color_id="1", weight="0.5")
    ]
    child.validate()
    after = fingerprints(graph, child, [])
    assert after["evidence"] != before["evidence"]
    assert after["topology"] == before["topology"]
    child.link("eSA").orientation = "+-"
    assert fingerprints(graph, child, [])["topology"] != before["topology"]


def test_trace_shows_the_score_terms_and_the_selected_endpoint():
    first, last = trace_splits(strain_bubble())
    assert len(first["splits"]) == 2
    assert first["chosen"] == first["splits"][0]["edit"]
    assert last["chosen"] is None and not last["splits"]
    delta = first["splits"][0]["delta"]
    assert last["score"]["total"] - first["score"]["total"] == pytest.approx(delta["total"])
    assert delta["total"] == pytest.approx(
        0.05 * delta["coverage"] + sum(delta[k] for k in ("flow", "topology", "complexity", "colour", "read_support"))
    )
    assert list(trace_splits(error_bubble()))[0]["splits"] == []
