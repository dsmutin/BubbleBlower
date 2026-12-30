"""Check both gain gates, physical-end accounting and non-branching walks."""

from __future__ import annotations

import json
from dataclasses import replace

import pytest

from bubbleblower.cli import main
from bubbleblower.components import ComponentScores, weak_components
from bubbleblower.contigs import contig_sequences
from bubbleblower.edits import pop_branch, split_instance
from bubbleblower.fixtures import error_bubble, strain_bubble
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.search import greedy_search
from bubbleblower.structure import contig_walks, structure, structural_veto
from bubbleblower.detect import detect_bubbles

pytestmark = pytest.mark.mandatory


def _with_isolates():
    graph = strain_bubble()
    for i in range(5):
        original = graph.cdbg.unitigs[0]
        uid = f"alone{i}"
        row = next(r for r in graph.cdbg.mapping if r.unitig_id == original.unitig_id)
        graph.cdbg.unitigs.append(replace(original, unitig_id=uid, members=[uid]))
        graph.cdbg.mapping.append(replace(row, unitig_id=uid, cfa_node_id=uid))
        graph.lineage[uid] = dict(graph.lineage[original.unitig_id])
        graph.node_coverage[uid] = 10.0
    graph.validate()
    return graph


def _walk_graph(edges):
    nodes = sorted({x for _, a, b, _ in edges for x in (a, b)})
    return records_to_tocumg(
        graph_id="orientation",
        colors=[],
        nodes=[dict(id=uid, sequence="ACGT", coverage=10, colors=[]) for uid in nodes],
        links=[dict(id=name, source=a, target=b, orientation=ori, coverage=10, colors=[])
               for name, a, b, ori in edges],
    )


def test_local_gain_is_invariant_to_remote_nodes_and_global_veto_wins():
    full = _with_isolates()
    original = semantic_signature(full)
    local, remote = [], []
    plain = greedy_search(strain_bubble(), ranking="component", candidate_trace=local)
    result = greedy_search(full, ranking="component", candidate_trace=remote)
    assert len(weak_components(full)) == 6 and structure(full).isolated == 5
    assert plain.edits and not result.edits
    assert remote[0]["local_gain"] == pytest.approx(local[0]["global_gain"])
    assert remote[0]["local_ok"] and not remote[0]["global_ok"]
    assert greedy_search(full, ranking="component").edits == []
    assert semantic_signature(full) == original


@pytest.mark.parametrize("fixture", [error_bubble, strain_bubble])
def test_one_component_recovers_ordinary_greedy(fixture):
    graph = fixture()
    baseline = greedy_search(graph)
    result = greedy_search(graph, ranking="component")
    assert result.scores == baseline.scores
    assert semantic_signature(result.graph) == semantic_signature(baseline.graph)
    assert all(e.payload["component_gain"] == pytest.approx(e.payload["global_gain"]) for e in result.edits)


def test_balanced_rejects_an_extra_open_end_but_keeps_an_error_pop():
    trace = []
    result = greedy_search(strain_bubble(), ranking="balanced", candidate_trace=trace)
    assert not result.edits
    assert trace[0]["structural_veto"] == "unresolved_fragmentation"
    assert trace[0]["global_ok"] and trace[0]["local_ok"]
    resolved = greedy_search(error_bubble(), ranking="balanced")
    assert [e.edit_type for e in resolved.edits] == ["pop"]
    assert structure(resolved.graph).lines == 1
    assert structure(resolved.graph).free_ends == 2


def test_split_keeps_both_fragments_in_the_original_scope():
    g = _walk_graph([("one", "A", "B", "++"), ("two", "A", "C", "++")])
    child, edit = split_instance(g, g.unitig_id_for_member("A"), [["one"], ["two"]])
    before, _, after = ComponentScores(g).views(child, edit)
    assert len(after.node_coverage) == 4
    assert structure(after).lines == 2
    assert structural_veto(structure(before), structure(after), "split") is None


def test_direct_pop_resolves_component_from_links():
    g = _walk_graph([("a", "A", "B", "++"), ("b", "B", "C", "++"), ("c", "A", "C", "++")])
    bubble = detect_bubbles(g)[0]
    direct = next(i for i, b in enumerate(bubble.branches) if not b.path)
    child, edit = pop_branch(g, bubble, direct)
    before, _, after = ComponentScores(g).views(child, edit)
    assert len(before.cdbg.links) == 3 and len(after.cdbg.links) == 2


def test_reciprocal_edges_are_one_physical_join_but_parallel_edges_count():
    graph = _walk_graph([("ab", "A", "B", "+-"), ("ba", "B", "A", "+-")])
    assert structure(graph).lines == 1
    assert structure(graph).free_ends == 2
    assert structure(graph).branch_excess == 0
    graph.cdbg.links.append(replace(graph.link("ab"), link_id="second"))
    assert structure(graph).branch_excess == 2
    assert structure(graph).branched == 1


def test_line_and_circle_survive_together_and_consume_the_closure_once():
    graph = _walk_graph([("ab", "A", "B", "++"), ("bc", "B", "C", "++"),
                         ("ca", "C", "A", "++"), ("ed", "E", "D", "++")])
    for link in graph.cdbg.links:
        link.overlap = 0
    graph.link("ca").overlap = 1
    shape = structure(graph)
    assert (shape.lines, shape.circles, shape.line_nodes, shape.circle_nodes) == (1, 1, 2, 3)
    walks = contig_walks(graph)
    assert sorted((len(w.nodes), w.circular) for w in walks) == [(2, False), (3, True)]
    assert sorted(len(seq) for _, seq in contig_sequences(graph)) == [8, 11]
    graph.cdbg.links.reverse()
    assert contig_walks(graph) == walks


@pytest.mark.parametrize("ranking", ["component", "balanced"])
def test_cli_modes_write_structure_and_paths(ranking, tmp_path, capsys):
    assert main(["--search", ranking, "--out-dir", str(tmp_path)]) == 0
    assert json.loads(capsys.readouterr().out)["search"] == ranking
    assert json.loads((tmp_path / "structure.json").read_text())["isolated"] == 0
    lines = (tmp_path / "contig_paths.tsv").read_text().splitlines()
    assert len(lines) == 1 + (4 if ranking == "balanced" else 5)


def test_unknown_ranking_and_negative_gate_are_refused():
    with pytest.raises(ValueError, match="ranking"):
        greedy_search(error_bubble(), ranking="unknown")
    with pytest.raises(ValueError, match="nonnegative"):
        greedy_search(error_bubble(), ranking="component", min_score_gain=-1)


def test_routing_is_explicit_and_never_uses_reference_namespaces():
    graph = strain_bubble()
    for name in ["taxon", "gold", "absent"]:
        with pytest.raises(ValueError, match="namespace"):
            greedy_search(graph, ranking="balanced", route_by=name)
    with pytest.raises(ValueError, match="balanced"):
        greedy_search(graph, route_by="sample")
    assert not greedy_search(graph, ranking="balanced", route_by="sample").edits
