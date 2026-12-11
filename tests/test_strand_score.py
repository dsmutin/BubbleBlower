"""Mandatory: strand-aware score._incident, features degrees, and search posteriors (#1205)."""

from __future__ import annotations

import pytest

from bubbleblower.detect import Branch, Bubble, detect_bubbles
from bubbleblower.features import extract_features
from bubbleblower.graph import records_to_tocumg
from bubbleblower.score import colour_consistency, residual_likelihood, score_graph
from bubbleblower.search import _bubble_key, _classify_map

pytestmark = pytest.mark.mandatory

COLORS = [
    {"color_id": "0", "namespace": "sample", "value": "t0"},
    {"color_id": "1", "namespace": "sample", "value": "t1"},
]


def _link(link_id: str, source: str, target: str, orientation: str, coverage: float, colors: list[int]) -> dict:
    return {
        "id": link_id,
        "source": source,
        "target": target,
        "orientation": orientation,
        "coverage": coverage,
        "colors": colors,
    }


def test_incident_flow_and_forks_are_counted_per_oriented_end() -> None:
    """A unitig with 1 out-link on '+' and 1 on '-' is not a fork and has 0 flow residual."""
    nodes = [
        {"id": "U", "sequence": "ACGTACGT", "colors": [0], "coverage": 100.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 100.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 100.0},
    ]
    links = [
        _link("eUA", "U", "A", "++", 100.0, [0]),
        _link("eUB", "U", "B", "--", 100.0, [0]),
    ]
    graph = records_to_tocumg(graph_id="both_strands", colors=COLORS, nodes=nodes, links=links)
    scored = score_graph(graph)
    assert scored.n_forks == 0
    # 4 non-empty oriented ends: out(U,+), out(U,-), in(A,+), in(B,-), each exact residual 0 -> +0.25.
    assert residual_likelihood(graph) == pytest.approx(1.0)


def test_colour_consistency_checks_each_oriented_end_separately() -> None:
    """Missing colour on one strand end is not masked by a link on the opposite strand."""
    nodes = [
        {"id": "U", "sequence": "ACGTACGT", "colors": [0, 1], "coverage": 50.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 50.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [1], "coverage": 50.0},
    ]
    links = [
        _link("eUA", "U", "A", "++", 50.0, [0]),
        _link("eUB", "U", "B", "--", 50.0, [1]),
    ]
    graph = records_to_tocumg(graph_id="strand_colours", colors=COLORS, nodes=nodes, links=links)
    # out(U,+) misses colour 1 (-50) and out(U,-) misses colour 0 (-50).
    assert colour_consistency(graph) == pytest.approx(-100.0)


def test_extract_features_degrees_use_bubble_strands() -> None:
    """source_degree and sink_degree ignore links on the opposite strand of source/sink."""
    nodes = [
        {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 100.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 30.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 70.0},
        {"id": "T", "sequence": "GGCCTTAA", "colors": [0], "coverage": 100.0},
        {"id": "X", "sequence": "TTTTAAAA", "colors": [0], "coverage": 100.0},
        {"id": "Y", "sequence": "CCCCGGGG", "colors": [0], "coverage": 100.0},
    ]
    links = [
        _link("eSA", "S", "A", "++", 30.0, [0]),
        _link("eSB", "S", "B", "++", 70.0, [0]),
        _link("eAT", "A", "T", "++", 30.0, [0]),
        _link("eBT", "B", "T", "++", 70.0, [0]),
        # Extra links on the opposite strands of S and T: must not inflate bubble degrees.
        _link("eSX", "S", "X", "--", 100.0, [0]),
        _link("eYT", "Y", "T", "--", 100.0, [0]),
    ]
    graph = records_to_tocumg(graph_id="strand_deg", colors=COLORS, nodes=nodes, links=links)
    bubbles = detect_bubbles(graph)
    assert len(bubbles) == 1
    feats = extract_features(graph, bubbles[0])
    assert feats.source_degree == 2
    assert feats.sink_degree == 2


def test_classify_map_separates_bubbles_with_same_endpoints_on_opposite_strands() -> None:
    nodes = [
        {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 100.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 10.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 90.0},
        {"id": "C", "sequence": "TTAA", "colors": [0], "coverage": 50.0},
        {"id": "D", "sequence": "GGCC", "colors": [0], "coverage": 50.0},
        {"id": "T", "sequence": "GGCCTTAA", "colors": [0], "coverage": 100.0},
    ]
    links = [
        _link("eSA", "S", "A", "++", 10.0, [0]),
        _link("eSB", "S", "B", "++", 90.0, [0]),
        _link("eAT", "A", "T", "++", 10.0, [0]),
        _link("eBT", "B", "T", "++", 90.0, [0]),
        _link("eSC", "S", "C", "--", 50.0, [0]),
        _link("eSD", "S", "D", "--", 50.0, [0]),
        _link("eCT", "C", "T", "--", 50.0, [0]),
        _link("eDT", "D", "T", "--", 50.0, [0]),
    ]
    graph = records_to_tocumg(graph_id="two_strands", colors=COLORS, nodes=nodes, links=links)
    s, t = graph.unitig_id_for_member("S"), graph.unitig_id_for_member("T")
    a, b = graph.unitig_id_for_member("A"), graph.unitig_id_for_member("B")
    c, d = graph.unitig_id_for_member("C"), graph.unitig_id_for_member("D")
    lid = {(l.source, l.target): l.link_id for l in graph.cdbg.links}
    b_plus = Bubble(
        bubble_id="b_plus",
        source=s,
        sink=t,
        source_strand="+",
        sink_strand="+",
        branches=(
            Branch(path=(a,), links=(lid[(s, a)], lid[(a, t)])),
            Branch(path=(b,), links=(lid[(s, b)], lid[(b, t)])),
        ),
    )
    b_minus = Bubble(
        bubble_id="b_minus",
        source=s,
        sink=t,
        source_strand="-",
        sink_strand="-",
        branches=(
            Branch(path=(c,), links=(lid[(s, c)], lid[(c, t)])),
            Branch(path=(d,), links=(lid[(s, d)], lid[(d, t)])),
        ),
    )
    cmap = _classify_map(graph, [b_plus, b_minus], mode="coverage")
    assert len(cmap) == 2
    assert _bubble_key(b_plus) in cmap
    assert _bubble_key(b_minus) in cmap
    assert cmap[_bubble_key(b_plus)].p_error != cmap[_bubble_key(b_minus)].p_error
