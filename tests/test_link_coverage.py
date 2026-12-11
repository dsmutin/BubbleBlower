"""Mandatory: links without coverage get the twin-symmetric ``split`` share (#1202, #1213)."""

from __future__ import annotations

import copy

import pytest

from bubbleblower.graph import from_cdbg, records_to_tocumg, split_link_coverage
from bubbleblower.score import score_graph

pytestmark = pytest.mark.mandatory

COLORS = [{"color_id": "0", "namespace": "sample", "value": "s1"}]
NODES = [
    {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 120.0},
    {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 30.0},
    {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 90.0},
    {"id": "T", "sequence": "GGCCTTAA", "colors": [0], "coverage": 120.0},
]
FORWARD = [("eSA", "S", "A"), ("eAT", "A", "T"), ("eSB", "S", "B"), ("eBT", "B", "T")]
FLIP = {"+": "-", "-": "+"}


def _link(link_id: str, source: str, target: str, orientation: str) -> dict:
    return {"id": link_id, "source": source, "target": target, "orientation": orientation, "colors": [0], "coverage": 1.0}


def _without_link_coverage(links: list[dict], nodes: list[dict] | None = None):
    built = records_to_tocumg(graph_id="split", colors=COLORS, nodes=nodes or NODES, links=links)
    return from_cdbg(built.cdbg, node_coverage=dict(built.node_coverage))


def _uid(graph, name: str) -> str:
    return graph.unitig_id_for_member(name)


def test_graph_without_link_coverage_scores_after_split() -> None:
    forward = [_link(i, s, t, "++") for i, s, t in FORWARD]
    reverse = [_link(f"r{i}", t, s, "--") for i, s, t in FORWARD]
    graph = _without_link_coverage(forward + reverse)
    assert graph.link_coverage == {}
    with pytest.raises(KeyError):
        score_graph(graph)
    graph.link_coverage = split_link_coverage(graph.cdbg, graph.node_coverage, graph.link_coverage)
    graph.validate()
    score_graph(graph)


def test_fork_sums_to_source_coverage_on_each_end() -> None:
    forward = [_link(i, s, t, "++") for i, s, t in FORWARD]
    reverse = [_link(f"r{i}", t, s, "--") for i, s, t in FORWARD]
    graph = _without_link_coverage(forward + reverse)
    coverage = split_link_coverage(graph.cdbg, graph.node_coverage, {})
    source, sink = _uid(graph, "S"), _uid(graph, "T")
    for unitig, strand in ((source, "+"), (sink, "-")):
        fork = [link for link in graph.cdbg.links if link.source == unitig and link.orientation[0] == strand]
        assert len(fork) == 2
        assert sum(coverage[link.link_id] for link in fork) == pytest.approx(graph.node_coverage[unitig])
    by_target = {link.target: coverage[link.link_id] for link in graph.cdbg.links if link.source == source}
    assert by_target[_uid(graph, "A")] == pytest.approx(120.0 * 30.0 / 120.0)
    assert by_target[_uid(graph, "B")] == pytest.approx(120.0 * 90.0 / 120.0)


def test_twins_match_and_in_end_residual_is_symmetric() -> None:
    nodes = [
        {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 120.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 30.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 90.0},
        {"id": "T", "sequence": "GGCCTTAA", "colors": [0], "coverage": 200.0},
    ]
    forward = [_link(i, s, t, "++") for i, s, t in FORWARD]
    reverse = [_link(f"r{i}", t, s, "--") for i, s, t in FORWARD]
    graph = _without_link_coverage(forward + reverse, nodes=nodes)
    coverage = split_link_coverage(graph.cdbg, graph.node_coverage, {})
    by_key = {(link.source, link.target, link.orientation): coverage[link.link_id] for link in graph.cdbg.links}
    for (u, v, ori), value in by_key.items():
        twin_ori = FLIP[ori[1]] + FLIP[ori[0]]
        assert value == pytest.approx(by_key[(v, u, twin_ori)], abs=1e-12)
    a, b, t = _uid(graph, "A"), _uid(graph, "B"), _uid(graph, "T")
    # denom = max(out(A,+)=200, in(T,+)=120) = 200; both twins get 30*200/200 = 30.
    assert by_key[(a, t, "++")] == pytest.approx(30.0)
    assert by_key[(t, a, "--")] == pytest.approx(30.0)
    assert by_key[(b, t, "++")] == pytest.approx(90.0)
    assert by_key[(t, b, "--")] == pytest.approx(90.0)
    # In-end sums on (A, '-') and (B, '-') match node coverage exactly (residual 0).
    for unitig in (a, b):
        in_minus = sum(
            coverage[link.link_id]
            for link in graph.cdbg.links
            if link.target == unitig and link.orientation[1] == "-"
        )
        assert in_minus == pytest.approx(graph.node_coverage[unitig])


def test_unitig_forking_on_both_strands_uses_source_strand_only() -> None:
    """Kills S1 (group by node) and S2 (key on target strand)."""
    nodes = [
        {"id": "U", "sequence": "ACGTACGT", "colors": [0], "coverage": 100.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 20.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 80.0},
        {"id": "C", "sequence": "TTAA", "colors": [0], "coverage": 60.0},
        {"id": "D", "sequence": "GGCC", "colors": [0], "coverage": 40.0},
    ]
    links = [
        _link("eUA", "U", "A", "++"),
        _link("eUB", "U", "B", "++"),
        _link("eUC", "U", "C", "--"),
        _link("eUD", "U", "D", "-+"),
    ]
    graph = _without_link_coverage(links, nodes=nodes)
    coverage = split_link_coverage(graph.cdbg, graph.node_coverage, {})
    u = _uid(graph, "U")
    by_target = {link.target: coverage[link.link_id] for link in graph.cdbg.links if link.source == u}
    assert by_target[_uid(graph, "A")] == pytest.approx(20.0)
    assert by_target[_uid(graph, "B")] == pytest.approx(80.0)
    assert by_target[_uid(graph, "C")] == pytest.approx(60.0)
    assert by_target[_uid(graph, "D")] == pytest.approx(40.0)


def test_existing_link_coverage_is_kept_on_partial_fork() -> None:
    """Kills S4 (overwrite existing coverage on a multi-link fork)."""
    graph = _without_link_coverage([_link(i, s, t, "++") for i, s, t in FORWARD])
    source = _uid(graph, "S")
    fork = [link for link in graph.cdbg.links if link.source == source]
    assert len(fork) == 2
    kept, missing = fork[0], fork[1]
    coverage = split_link_coverage(graph.cdbg, graph.node_coverage, {kept.link_id: 7.0})
    assert coverage[kept.link_id] == 7.0
    assert coverage[missing.link_id] == pytest.approx(graph.node_coverage[missing.target])
    assert set(coverage) == {link.link_id for link in graph.cdbg.links}


def test_zero_coverage_end_gives_zero() -> None:
    nodes = [
        {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 0.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 0.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 0.0},
    ]
    links = [_link("eSA", "S", "A", "++"), _link("eSB", "S", "B", "++")]
    graph = _without_link_coverage(links, nodes=nodes)
    coverage = split_link_coverage(graph.cdbg, graph.node_coverage, {})
    assert all(value == 0.0 for value in coverage.values())


def test_unoriented_link_leaves_plus_end() -> None:
    """Kills S7 (unoriented link grouped with '-' instead of '+')."""
    nodes = [
        {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 100.0},
        {"id": "A", "sequence": "ATATCG", "colors": [0], "coverage": 25.0},
        {"id": "B", "sequence": "CGCGTA", "colors": [0], "coverage": 75.0},
        {"id": "C", "sequence": "TTAA", "colors": [0], "coverage": 100.0},
    ]
    links = [
        _link("eSA", "S", "A", "++"),
        _link("eSB", "S", "B", "++"),
        _link("eSC", "S", "C", "-+"),
    ]
    graph = _without_link_coverage(links, nodes=nodes)
    cdbg = copy.deepcopy(graph.cdbg)
    s, a, b, c = _uid(graph, "S"), _uid(graph, "A"), _uid(graph, "B"), _uid(graph, "C")
    for link in cdbg.links:
        if link.source == s and link.target == a:
            link.orientation = None
    coverage = split_link_coverage(cdbg, graph.node_coverage, {})
    by_target = {link.target: coverage[link.link_id] for link in cdbg.links}
    assert by_target[a] == pytest.approx(25.0)
    assert by_target[b] == pytest.approx(75.0)
    assert by_target[c] == pytest.approx(100.0)


def test_bench_without_link_coverage_loads_and_scores(tmp_path, monkeypatch) -> None:
    """Kills S6 (source copy at load_bench_graph call site) and checks twin symmetry."""
    pytest.importorskip("metametro.bench.build")
    from bubbleblower.bench_input import BENCH_ROOT_ENV, load_bench_graph

    monkeypatch.delenv(BENCH_ROOT_ENV, raising=False)
    _root, graph = load_bench_graph("bubble_reads_2", root=tmp_path)
    expected = split_link_coverage(graph.cdbg, graph.node_coverage, {})
    assert set(graph.link_coverage) == {link.link_id for link in graph.cdbg.links}
    for link in graph.cdbg.links:
        assert graph.link_coverage[link.link_id] == pytest.approx(expected[link.link_id])
    assert any(
        graph.link_coverage[link.link_id] != pytest.approx(graph.node_coverage[link.source])
        for link in graph.cdbg.links
    )
    by_key = {
        (link.source, link.target, link.orientation or "++"): graph.link_coverage[link.link_id]
        for link in graph.cdbg.links
    }
    for (u, v, ori), value in by_key.items():
        twin_ori = FLIP[ori[1]] + FLIP[ori[0]]
        if (v, u, twin_ori) in by_key:
            assert value == pytest.approx(by_key[(v, u, twin_ori)], abs=1e-12)
    assert "split" in graph.coverage_source
    graph.validate()
    score_graph(graph)
