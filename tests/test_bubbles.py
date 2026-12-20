"""Mandatory bubble contracts: detection, edits, classifier, search."""

from __future__ import annotations

import pytest

from bubbleblower.classify import classify_bubble
from bubbleblower.detect import detect_bubbles, detect_superbubbles
from bubbleblower.edits import duplicate_instance, merge_instances, pop_branch, revert, split_instance
from bubbleblower.evaluate import classification_metrics, resolution_metrics
from bubbleblower.features import extract_features
from bubbleblower.fixtures import error_bubble, nested_bubbles, shared_duplicate_node, strain_bubble
from bubbleblower.generate import generate_bubble_benchmark
from bubbleblower.graph import records_to_tocumg, semantic_signature, sequence_hash
from bubbleblower.search import greedy_search

pytestmark = pytest.mark.mandatory


def test_strain_bubble_is_retained() -> None:
    graph = strain_bubble()
    bubbles = detect_bubbles(graph)
    assert len(bubbles) == 1
    features = extract_features(graph, bubbles[0])
    posterior = classify_bubble(features)
    assert posterior.decision == "strain"
    assert features.colours_disjoint is True
    assert {"S", "T"} <= graph.member_ids()


def test_error_bubble_is_classified_error() -> None:
    graph = error_bubble()
    bubbles = detect_bubbles(graph)
    assert len(bubbles) == 1
    posterior = classify_bubble(extract_features(graph, bubbles[0]))
    assert posterior.decision == "error"
    assert posterior.p_error > posterior.p_strain


def test_duplicate_keeps_sequence_and_changes_instance() -> None:
    graph = shared_duplicate_node()
    shared = graph.unitig_id_for_member("X")
    edited, edit = duplicate_instance(graph, shared)
    original = edited.unitig(shared)
    created = edited.unitig(edit.target_ids[1])
    assert original.sequence == created.sequence
    assert sequence_hash(original.sequence) == sequence_hash(created.sequence)
    assert original.unitig_id != created.unitig_id
    assert semantic_signature(graph) != semantic_signature(edited)


def test_duplicate_revert_restores_mapping_colours() -> None:
    """Reverting a duplication restores the CFA mapping colours saved before the edit."""
    from metametro.fixtures import chain_cfa

    from bubbleblower.graph import adopt_cfa

    graph = adopt_cfa(chain_cfa())
    shared = graph.unitig_id_for_member("n000001")
    before = {
        (row.cfa_node_id, row.ordinal): list(row.color_ids)
        for row in graph.cdbg.mapping
        if row.unitig_id == shared
    }
    edited, edit = duplicate_instance(graph, shared)
    restored = revert(edited, edit)
    after = {
        (row.cfa_node_id, row.ordinal): list(row.color_ids)
        for row in restored.cdbg.mapping
        if row.unitig_id == shared
    }
    assert before["n000001", 0] == [0]
    assert after == before


def test_duplicate_merge_round_trip() -> None:
    graph = shared_duplicate_node()
    shared = graph.unitig_id_for_member("X")
    edited, edit = duplicate_instance(graph, shared)
    restored, _merge = merge_instances(edited, list(edit.target_ids), shared)
    assert semantic_signature(restored) == semantic_signature(graph)


def test_pop_restore_round_trip() -> None:
    graph = error_bubble()
    bubble = detect_bubbles(graph)[0]
    edited, edit = pop_branch(graph, bubble, 1)
    assert semantic_signature(edited) != semantic_signature(graph)
    restored = revert(edited, edit)
    assert semantic_signature(restored) == semantic_signature(graph)


def test_split_restore_round_trip() -> None:
    graph = strain_bubble()
    bubble = detect_bubbles(graph)[0]
    groups = [[branch.links[0]] for branch in bubble.branches]
    edited, edit = split_instance(graph, bubble.source, groups)
    assert len(edited.cdbg.unitigs) == len(graph.cdbg.unitigs) + 1
    restored = revert(edited, edit)
    assert semantic_signature(restored) == semantic_signature(graph)


def test_fifty_bubble_classifier() -> None:
    graph, truth = generate_bubble_benchmark(seed=42)
    bubbles = detect_bubbles(graph)
    assert len(bubbles) == 50
    by_source = {bubble.source: bubble for bubble in bubbles}
    rows = []
    for row in truth:
        bubble = by_source[row["source_id"]]
        rows.append((row["type"], classify_bubble(extract_features(graph, bubble))))
    metrics = classification_metrics(rows)
    assert metrics["auroc_error"] >= 0.9
    assert metrics["amber_f1"] >= 0.85
    resolved = greedy_search(graph, max_iterations=60, patience=1, max_runtime_s=60.0)
    resolution = resolution_metrics(
        resolved.graph,
        truth,
        score_before=resolved.scores[0],
        score_after=resolved.scores[-1],
    )
    assert resolution["false_pops"] == 0
    assert resolution["amber_f1"] >= 0.85
    assert resolution["delta_score"] > 0


def test_rare_strain_needs_more_than_coverage() -> None:
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="rare",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "dominant"},
            {"color_id": "1", "namespace": "sample", "value": "rare"},
        ],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0, 1], "coverage": 105.0},
            {"id": "A", "sequence": "ATATATAT", "colors": [0], "coverage": 100.0},
            {"id": "R", "sequence": "CGCGCGCG", "colors": [1], "coverage": 5.0},
            {"id": "T", "sequence": "GGCCTTAA", "colors": [0, 1], "coverage": 105.0},
        ],
        links=[
            {"id": "e1", "source": "S", "target": "A", "colors": [0], "coverage": 100.0},
            {"id": "e2", "source": "A", "target": "T", "colors": [0], "coverage": 100.0},
            {"id": "e3", "source": "S", "target": "R", "colors": [1], "coverage": 5.0},
            {"id": "e4", "source": "R", "target": "T", "colors": [1], "coverage": 5.0},
        ],
    )
    bubble = detect_bubbles(graph)[0]
    coverage = classify_bubble(extract_features(graph, bubble), mode="coverage")
    multimodal = classify_bubble(
        extract_features(graph, bubble, linkage=True),
        mode="multimodal",
    )
    assert coverage.decision != "strain" or coverage.p_strain < multimodal.p_strain
    assert multimodal.decision == "strain"


def test_equal_coverage_is_uncertain_without_linkage() -> None:
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="equal",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0, 1], "coverage": 102.0},
            {"id": "A", "sequence": "ATATATAT", "colors": [0], "coverage": 50.0},
            {"id": "B", "sequence": "CGCGCGCG", "colors": [1], "coverage": 52.0},
            {"id": "T", "sequence": "GGCCTTAA", "colors": [0, 1], "coverage": 102.0},
        ],
        links=[
            {"id": "e1", "source": "S", "target": "A", "colors": [0], "coverage": 50.0},
            {"id": "e2", "source": "A", "target": "T", "colors": [0], "coverage": 50.0},
            {"id": "e3", "source": "S", "target": "B", "colors": [1], "coverage": 52.0},
            {"id": "e4", "source": "B", "target": "T", "colors": [1], "coverage": 52.0},
        ],
    )
    bubble = detect_bubbles(graph)[0]
    coverage = classify_bubble(extract_features(graph, bubble))
    linked = classify_bubble(extract_features(graph, bubble, linkage=True), mode="multimodal")
    assert coverage.decision == "other"
    assert linked.decision == "strain"


def test_misleading_coverage_uses_kmer_evidence() -> None:
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="misleading",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 18.0},
            {"id": "A", "sequence": "ATATATAT", "colors": [0], "coverage": 10.0},
            {"id": "E", "sequence": "CGCGCGCG", "colors": [1], "coverage": 8.0},
            {"id": "T", "sequence": "GGCCTTAA", "colors": [0], "coverage": 18.0},
        ],
        links=[
            {"id": "e1", "source": "S", "target": "A", "colors": [0], "coverage": 10.0},
            {"id": "e2", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
            {"id": "e3", "source": "S", "target": "E", "colors": [1], "coverage": 8.0},
            {"id": "e4", "source": "E", "target": "T", "colors": [1], "coverage": 8.0},
        ],
    )
    bubble = detect_bubbles(graph)[0]
    coverage = classify_bubble(extract_features(graph, bubble))
    full = classify_bubble(extract_features(graph, bubble, low_kmer=True), mode="multimodal")
    assert coverage.decision != "error"
    assert full.decision == "error"


def test_greedy_improves_score_and_pops_error() -> None:
    error = error_bubble()
    strain = strain_bubble()
    before_error = greedy_search(error, max_iterations=5)
    assert before_error.scores[-1].total > before_error.scores[0].total
    assert "E" not in before_error.graph.member_ids()
    resolved = greedy_search(strain, max_iterations=5)
    sequences = {unitig.sequence for unitig in resolved.graph.cdbg.unitigs}
    assert "ATATCG" in sequences
    assert "CGCGTA" in sequences
    assert resolved.scores[-1].total >= resolved.scores[0].total


def test_nested_bubbles_are_both_found() -> None:
    bubbles = detect_bubbles(nested_bubbles())
    assert len(bubbles) >= 2


def test_superbubble_finds_an_outer_region_with_an_internal_fork() -> None:
    graph = records_to_tocumg(
        graph_id="superbubble",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "S", "sequence": "AAAAAA", "colors": [0, 1], "coverage": 30.0},
            {"id": "A", "sequence": "CCCCCC", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "GGGGGG", "colors": [1], "coverage": 20.0},
            {"id": "C", "sequence": "TTTTTT", "colors": [1], "coverage": 20.0},
            {"id": "D", "sequence": "ACACAC", "colors": [1], "coverage": 10.0},
            {"id": "T", "sequence": "AGAGAG", "colors": [0, 1], "coverage": 30.0},
        ],
        links=[
            {"id": "eSA", "source": "S", "target": "A", "colors": [0], "coverage": 10.0},
            {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
            {"id": "eSB", "source": "S", "target": "B", "colors": [1], "coverage": 20.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [1], "coverage": 10.0},
            {"id": "eBD", "source": "B", "target": "D", "colors": [1], "coverage": 10.0},
            {"id": "eDC", "source": "D", "target": "C", "colors": [1], "coverage": 10.0},
            {"id": "eCT", "source": "C", "target": "T", "colors": [1], "coverage": 20.0},
        ],
    )
    source = graph.unitig_id_for_member("S")
    sink = graph.unitig_id_for_member("T")
    simple = detect_bubbles(graph)
    assert all(bubble.source != source or bubble.sink != sink for bubble in simple)
    found = detect_superbubbles(graph)
    outer = [bubble for bubble in found if bubble.source == source and bubble.sink == sink]
    assert len(outer) == 1
    assert len(outer[0].branches) == 2

    chained = records_to_tocumg(
        graph_id="superbubble_tail",
        colors=graph.cdbg.colors,
        nodes=[
            {"id": "S", "sequence": "AAAAAA", "colors": [0, 1], "coverage": 30.0},
            {"id": "A", "sequence": "CCCCCC", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "GGGGGG", "colors": [1], "coverage": 20.0},
            {"id": "C", "sequence": "TTTTTT", "colors": [1], "coverage": 20.0},
            {"id": "D", "sequence": "ACACAC", "colors": [1], "coverage": 10.0},
            {"id": "T", "sequence": "AGAGAG", "colors": [0, 1], "coverage": 30.0},
            *[
                {"id": f"X{index}", "sequence": "ACGTAC", "colors": [0], "coverage": 4.0}
                for index in range(29)
            ],
        ],
        links=[
            {"id": "eSA", "source": "S", "target": "A", "colors": [0], "coverage": 10.0},
            {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
            {"id": "eSB", "source": "S", "target": "B", "colors": [1], "coverage": 20.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [1], "coverage": 10.0},
            {"id": "eBD", "source": "B", "target": "D", "colors": [1], "coverage": 10.0},
            {"id": "eDC", "source": "D", "target": "C", "colors": [1], "coverage": 10.0},
            {"id": "eCT", "source": "C", "target": "T", "colors": [1], "coverage": 20.0},
            {"id": "eTX0", "source": "T", "target": "X0", "colors": [0], "coverage": 4.0},
            *[
                {"id": f"eX{index}", "source": f"X{index}", "target": f"X{index + 1}", "colors": [0], "coverage": 4.0}
                for index in range(28)
            ],
        ],
    )
    tail_source = chained.unitig_id_for_member("S")
    tail_sink = chained.unitig_id_for_member("T")
    assert any(
        bubble.source == tail_source and bubble.sink == tail_sink
        for bubble in detect_superbubbles(chained)
    )

    cyclic = records_to_tocumg(
        graph_id="superbubble_cycle",
        colors=graph.cdbg.colors,
        nodes=[
            {"id": "S", "sequence": "AAAAAA", "colors": [0, 1], "coverage": 30.0},
            {"id": "A", "sequence": "CCCCCC", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "GGGGGG", "colors": [1], "coverage": 20.0},
            {"id": "C", "sequence": "TTTTTT", "colors": [1], "coverage": 20.0},
            {"id": "D", "sequence": "ACACAC", "colors": [1], "coverage": 10.0},
            {"id": "T", "sequence": "AGAGAG", "colors": [0, 1], "coverage": 30.0},
        ],
        links=[
            {"id": "eSA", "source": "S", "target": "A", "colors": [0], "coverage": 10.0},
            {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
            {"id": "eSB", "source": "S", "target": "B", "colors": [1], "coverage": 20.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [1], "coverage": 10.0},
            {"id": "eBD", "source": "B", "target": "D", "colors": [1], "coverage": 10.0},
            {"id": "eDC", "source": "D", "target": "C", "colors": [1], "coverage": 10.0},
            {"id": "eCB", "source": "C", "target": "B", "colors": [1], "coverage": 10.0},
            {"id": "eCT", "source": "C", "target": "T", "colors": [1], "coverage": 20.0},
        ],
    )
    assert detect_superbubbles(cyclic) == []


def _series_superbubble(*, bypass: bool, both_strands: bool):
    nodes = [
        {"id": "P", "sequence": "AAAAAA", "colors": [0, 1], "coverage": 30.0},
        {"id": "L", "sequence": "CCCCCC", "colors": [0], "coverage": 10.0},
        {"id": "R", "sequence": "GGGGGG", "colors": [1], "coverage": 10.0},
        {"id": "S", "sequence": "TTTTTT", "colors": [0, 1], "coverage": 30.0},
        {"id": "A", "sequence": "ACACAC", "colors": [0], "coverage": 10.0},
        {"id": "B", "sequence": "AGAGAG", "colors": [1], "coverage": 20.0},
        {"id": "C", "sequence": "TCTCTC", "colors": [1], "coverage": 20.0},
        {"id": "D", "sequence": "CACACA", "colors": [1], "coverage": 10.0},
        {"id": "T", "sequence": "GCGCGC", "colors": [0, 1], "coverage": 30.0},
    ]
    links = [
        {"id": "ePL", "source": "P", "target": "L", "colors": [0], "coverage": 10.0},
        {"id": "eLS", "source": "L", "target": "S", "colors": [0], "coverage": 10.0},
        {"id": "ePR", "source": "P", "target": "R", "colors": [1], "coverage": 10.0},
        {"id": "eRS", "source": "R", "target": "S", "colors": [1], "coverage": 10.0},
        {"id": "eSA", "source": "S", "target": "A", "colors": [0], "coverage": 10.0},
        {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
        {"id": "eSB", "source": "S", "target": "B", "colors": [1], "coverage": 20.0},
        {"id": "eBC", "source": "B", "target": "C", "colors": [1], "coverage": 10.0},
        {"id": "eBD", "source": "B", "target": "D", "colors": [1], "coverage": 10.0},
        {"id": "eDC", "source": "D", "target": "C", "colors": [1], "coverage": 10.0},
        {"id": "eCT", "source": "C", "target": "T", "colors": [1], "coverage": 20.0},
    ]
    if bypass:
        links.append({"id": "ePT", "source": "P", "target": "T", "colors": [0, 1], "coverage": 4.0})
    if both_strands:
        reverse = []
        for link in links:
            reverse.append(
                {
                    "id": link["id"] + "r",
                    "source": link["target"],
                    "target": link["source"],
                    "colors": list(link["colors"]),
                    "coverage": link["coverage"],
                }
            )
        links.extend(reverse)
    graph = records_to_tocumg(
        graph_id="series_superbubble",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=nodes,
        links=links,
    )
    if both_strands:
        for link in graph.cdbg.links:
            link.orientation = "--" if link.link_id.endswith("r") else "++"
    return graph


def test_superbubble_series_keeps_the_closer_exit() -> None:
    graph = _series_superbubble(bypass=False, both_strands=True)
    source = graph.unitig_id_for_member("S")
    sink = graph.unitig_id_for_member("T")
    start = graph.unitig_id_for_member("P")
    found = detect_superbubbles(graph)
    assert any(bubble.source == source and bubble.sink == sink for bubble in found)
    assert all(not (bubble.source == start and bubble.sink == sink) for bubble in found)


def test_superbubble_bypass_keeps_the_outer_region() -> None:
    graph = _series_superbubble(bypass=True, both_strands=False)
    start = graph.unitig_id_for_member("P")
    sink = graph.unitig_id_for_member("T")
    found = detect_superbubbles(graph)
    assert any(bubble.source == start and bubble.sink == sink for bubble in found)


def test_synthetic_fixtures_and_generator_use_sample_not_taxon() -> None:
    """#1192: synthetic fixtures and demo generator emit namespace=sample, never gold taxon."""
    from bubbleblower.fixtures import strain_bubble
    from bubbleblower.generate import generate_bubble_benchmark

    bench_graph, _truth = generate_bubble_benchmark(n_bubbles=4, n_error_bubbles=2, seed=0)
    for graph in (strain_bubble(), bench_graph):
        namespaces = {row["namespace"] for row in graph.cdbg.colors}
        assert namespaces == {"sample"}
        assert "taxon" not in namespaces
