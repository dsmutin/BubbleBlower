"""Colour-union merge of adjacent unitigs and of identical bubble unitigs."""

from __future__ import annotations

import pytest
from metametro.contracts.colouring import WEIGHTED_POLICY

from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import duplicate_instance, merge_adjacent, merge_instances, revert
from bubbleblower.fixtures import strain_bubble
from bubbleblower.graph import records_to_tocumg, semantic_signature, sequence_hash
from bubbleblower.search import (
    beam_search,
    greedy_search,
    mcmc_search,
    propose_adjacent_merges,
    propose_edits,
)


def _adjacent_pair():
    graph = records_to_tocumg(
        graph_id="adjacent_union",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [1], "coverage": 8.0},
        ],
        links=[{"id": "eAB", "source": "A", "target": "B", "colors": [0, 1], "coverage": 8.0}],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
    return graph


def _same_sequence_strain():
    graph = strain_bubble()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    sequence = graph.unitig(left).sequence
    graph.unitig(right).sequence = sequence
    graph.lineage[right]["sequence_hash"] = sequence_hash(sequence)
    return graph, left, right


@pytest.mark.mandatory
def test_adjacent_colour_union_merge_and_rollback() -> None:
    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    original = semantic_signature(graph)
    merged, edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert len(merged.cdbg.unitigs) == 1
    joined = merged.cdbg.unitigs[0]
    assert joined.sequence == "ACGTACGTTTGGTTGG"
    assert joined.color_ids == [0, 1]
    restored = revert(merged, edit)
    assert semantic_signature(restored) == original
    assert restored.unitig(left).color_ids == [0]
    assert restored.unitig(right).color_ids == [1]

    weighted = _adjacent_pair()
    weighted.colour_weights[left] = {0: 0.4}
    weighted.colour_weights[right] = {1: 0.7}
    merged_w, edit_w = merge_adjacent(weighted, "eAB", union_colours=True)
    assert merged_w.colour_weights == {edit_w.target_ids[0]: {0: 0.4, 1: 0.7}}
    rolled = revert(merged_w, edit_w)
    assert rolled.colour_weights[left] == {0: 0.4}
    assert rolled.colour_weights[right] == {1: 0.7}


@pytest.mark.mandatory
def test_adjacent_merge_drops_reverse_twin_and_rolls_back() -> None:
    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    twin = graph.cdbg.links[0].__class__(
        link_id="eBA",
        source=right,
        target=left,
        orientation="--",
        overlap=0,
        color_ids=[0, 1],
    )
    graph.cdbg.links.append(twin)
    graph.link_coverage["eBA"] = 8.0
    original = semantic_signature(graph)
    merged, edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert all(link.link_id != "eBA" for link in merged.cdbg.links)
    assert all(link.source != link.target for link in merged.cdbg.links)
    restored = revert(merged, edit)
    assert semantic_signature(restored) == original
    assert {link.link_id for link in restored.cdbg.links} == {"eAB", "eBA"}


@pytest.mark.mandatory
def test_bubble_same_sequence_merge_unions_colours_and_rolls_back() -> None:
    graph, left, right = _same_sequence_strain()
    original = semantic_signature(graph)
    merged, edit = merge_instances(graph, [left, right], left)
    assert merged.unitig(left).color_ids == [0, 1]
    assert right not in {unitig.unitig_id for unitig in merged.cdbg.unitigs}
    restored = revert(merged, edit)
    assert semantic_signature(restored) == original
    assert restored.unitig(left).color_ids == [0]
    assert restored.unitig(right).color_ids == [1]


@pytest.mark.mandatory
def test_search_proposes_colour_union_merge() -> None:
    from bubbleblower.classify import choose_launch_action
    from bubbleblower.features import extract_features

    from bubbleblower.classify import LaunchDecision, classify_bubble

    graph, left, _right = _same_sequence_strain()
    bubble = detect_bubbles(graph)[0]
    posterior = classify_bubble(extract_features(graph, bubble), mode="coverage")
    decision = LaunchDecision(bubble.bubble_id, "merge", posterior, "test")
    proposed = list(propose_edits(graph, bubble, decision=decision))
    merges = [item for item in proposed if item[1].edit_type == "merge"]
    assert merges
    edited, edit = merges[0]
    assert set(edited.unitig(edit.target_ids[0]).color_ids) == {0, 1}
    restored = revert(edited, edit)
    assert semantic_signature(restored) == semantic_signature(graph)
    assert left in {unitig.unitig_id for unitig in restored.cdbg.unitigs}


@pytest.mark.mandatory
def test_weighted_pop_does_not_hide_colour_union_merge() -> None:
    from bubbleblower.classify import LaunchDecision, classify_bubble
    from bubbleblower.features import extract_features

    graph, left, _right = _same_sequence_strain()
    graph.colour_weights[left] = {0: 0.5}
    bubble = detect_bubbles(graph)[0]
    posterior = classify_bubble(extract_features(graph, bubble), mode="coverage")
    decision = LaunchDecision(bubble.bubble_id, "merge", posterior, "test")
    proposed = list(propose_edits(graph, bubble, decision=decision))
    assert any(edit.edit_type == "merge" for _edited, edit in proposed)


@pytest.mark.mandatory
def test_same_sequence_merge_keeps_links_with_different_overlaps() -> None:
    graph, left, right = _same_sequence_strain()
    sink = graph.unitig_id_for_member("T")
    outgoing = [link for link in graph.cdbg.links if link.source in {left, right} and link.target == sink]
    assert len(outgoing) == 2
    outgoing[0].overlap = 1
    outgoing[1].overlap = 2
    with pytest.raises(ValueError, match="incident links differ"):
        merge_instances(graph, [left, right], left)


@pytest.mark.mandatory
def test_search_refuses_opposite_strand_crossover() -> None:
    from bubbleblower.classify import LaunchDecision, classify_bubble
    from bubbleblower.features import extract_features

    graph, left, right = _same_sequence_strain()
    source = graph.unitig_id_for_member("S")
    sink = graph.unitig_id_for_member("T")
    # Reverse-strand neighbours differ, so merging the branches would invent paths.
    graph.cdbg.links.append(
        graph.cdbg.links[0].__class__(
            link_id="eRA",
            source=sink,
            target=left,
            orientation="--",
            overlap=0,
            color_ids=[0],
        )
    )
    graph.link_coverage["eRA"] = 1.0
    graph.cdbg.links.append(
        graph.cdbg.links[0].__class__(
            link_id="eUB",
            source=source,
            target=right,
            orientation="--",
            overlap=0,
            color_ids=[1],
        )
    )
    graph.link_coverage["eUB"] = 1.0
    with pytest.raises(ValueError, match="incident links differ"):
        merge_instances(graph, [left, right], left)
    bubble = detect_bubbles(graph)[0]
    posterior = classify_bubble(extract_features(graph, bubble), mode="coverage")
    decision = LaunchDecision(bubble.bubble_id, "merge", posterior, "test")
    proposed = list(propose_edits(graph, bubble, decision=decision))
    assert all(edit.edit_type != "merge" for _edited, edit in proposed)


@pytest.mark.mandatory
def test_merge_signature_orders_missing_and_zero_overlap() -> None:
    graph, left, right = _same_sequence_strain()
    sink = graph.unitig_id_for_member("T")
    outgoing = [link for link in graph.cdbg.links if link.source == left and link.target == sink]
    assert outgoing
    outgoing[0].overlap = None
    twin = outgoing[0].__class__(
        link_id="eAT0",
        source=left,
        target=sink,
        orientation="++",
        overlap=0,
        color_ids=list(outgoing[0].color_ids),
    )
    graph.cdbg.links.append(twin)
    graph.link_coverage["eAT0"] = 1.0
    with pytest.raises(ValueError, match="incident links differ"):
        merge_instances(graph, [left, right], left)


@pytest.mark.mandatory
def test_search_proposes_adjacent_merge_without_a_bubble() -> None:
    graph = _adjacent_pair()
    assert detect_bubbles(graph) == []
    proposed = list(propose_adjacent_merges(graph))
    assert proposed
    edited, edit = proposed[0]
    assert edited.cdbg.unitigs[0].color_ids == [0, 1]
    restored = revert(edited, edit)
    assert semantic_signature(restored) == semantic_signature(graph)
    accepted = greedy_search(graph, max_iterations=3, min_score_gain=-10)
    assert accepted.edits and accepted.edits[0].edit_type == "merge"
    assert len(accepted.graph.cdbg.unitigs) == 1
    beam_search(graph, beam_width=2, max_iterations=2)
    mcmc_search(graph, n_steps=4, seed=1)


@pytest.mark.mandatory
def test_double_stranded_chain_still_proposes_adjacent_merge() -> None:
    graph = records_to_tocumg(
        graph_id="twin_chain",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [1], "coverage": 8.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [1], "coverage": 8.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0, 1], "coverage": 8.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [1], "coverage": 8.0},
            {"id": "eBA", "source": "B", "target": "A", "colors": [0, 1], "coverage": 8.0},
            {"id": "eCB", "source": "C", "target": "B", "colors": [1], "coverage": 8.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
        link.orientation = "++" if link.link_id in {"eAB", "eBC"} else "--"
    proposed = list(propose_adjacent_merges(graph))
    assert {edit.reason for _edited, edit in proposed}


@pytest.mark.mandatory
def test_parallel_forward_links_are_tried_once(monkeypatch) -> None:
    import bubbleblower.search as search

    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    graph.cdbg.links.append(
        graph.cdbg.links[0].__class__(
            link_id="eAB2",
            source=left,
            target=right,
            orientation="++",
            overlap=0,
            color_ids=[0, 1],
        )
    )
    graph.link_coverage["eAB2"] = 8.0
    calls: list[str] = []
    original = search.merge_adjacent

    def counted(graph, link_id, **kwargs):
        calls.append(link_id)
        return original(graph, link_id, **kwargs)

    monkeypatch.setattr(search, "merge_adjacent", counted)
    seen: set[tuple[str, ...]] = set()
    assert list(propose_adjacent_merges(graph, skip_pairs=seen)) == []
    assert len(calls) == 1
    assert (left, right) in seen


@pytest.mark.mandatory
def test_greedy_does_not_rebuild_an_adjacent_merge_on_a_stalled_state(monkeypatch) -> None:
    import bubbleblower.search as search

    graph = _adjacent_pair()
    calls: list[str] = []
    original = search.merge_adjacent

    def counted(graph, link_id, **kwargs):
        calls.append(link_id)
        return original(graph, link_id, **kwargs)

    monkeypatch.setattr(search, "merge_adjacent", counted)
    greedy_search(graph, max_iterations=3, patience=3, min_score_gain=10, mode="coverage")
    assert calls.count("eAB") == 1


@pytest.mark.mandatory
def test_adjacent_merge_keeps_node_annotation_and_rolls_back() -> None:
    from metametro.formats.cdbg.annotations import annotate_cdbg

    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    meta = graph.cdbg.metadata
    annotate_cdbg(
        graph.cdbg,
        namespace="sample",
        feature="cov",
        target_type="node",
        dtype="float64",
        kind="scalar",
        values={left: 1.5},
        provenance={
            "source": "test",
            "method": "manual",
            "version": "1",
            "parameters": {},
            "parent_graph_id": meta["graph_id"],
            "parent_schema_version": str(meta["schema_version"]),
            "parent_contract_version": str(meta["contract_version"]),
        },
    )
    merged, edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert list(_annotation(merged).target_ids) == [merged.cdbg.unitigs[0].unitig_id]
    assert float(_annotation(merged).values[0]) == 1.5
    restored = revert(merged, edit)
    assert list(_annotation(restored).target_ids) == [left]
    assert float(_annotation(restored).values[0]) == 1.5


def _find_annotation(graph, *, namespace: str = "sample", feature: str = "cov"):
    matches = [
        layer
        for layer in graph.cdbg.annotations
        if layer.namespace == namespace and layer.feature == feature
    ]
    assert len(matches) <= 1, f"expected at most one {namespace}:{feature} layer, got {len(matches)}"
    return matches[0] if matches else None


def _annotation(graph, *, namespace: str = "sample", feature: str = "cov"):
    layer = _find_annotation(graph, namespace=namespace, feature=feature)
    assert layer is not None, f"missing annotation layer {namespace}:{feature}"
    return layer


def _annotate(graph, *, feature, target_type, values):
    from metametro.formats.cdbg.annotations import annotate_cdbg

    meta = graph.cdbg.metadata
    annotate_cdbg(
        graph.cdbg,
        namespace="sample",
        feature=feature,
        target_type=target_type,
        dtype="float64",
        kind="scalar",
        values=values,
        provenance={
            "source": "test",
            "method": "manual",
            "version": "1",
            "parameters": {},
            "parent_graph_id": meta["graph_id"],
            "parent_schema_version": str(meta["schema_version"]),
            "parent_contract_version": str(meta["contract_version"]),
        },
    )


@pytest.mark.mandatory
def test_adjacent_merge_keeps_source_annotation_regardless_of_row_order() -> None:
    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    _annotate(graph, feature="cov", target_type="node", values={right: 9.0, left: 1.5})
    merged, _edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert float(_annotation(merged).values[0]) == 1.5
    layer = _annotation(graph)
    layer.target_ids = layer.target_ids[::-1]
    layer.values = layer.values[::-1]
    merged_rev, _edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert float(_annotation(merged_rev).values[0]) == 1.5


@pytest.mark.mandatory
def test_adjacent_merge_drops_edge_annotation_and_rolls_back() -> None:
    graph = _adjacent_pair()
    original = semantic_signature(graph)
    _annotate(graph, feature="cov", target_type="edge", values={"eAB": 3.0})
    merged, edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert _find_annotation(merged) is None
    restored = revert(merged, edit)
    assert semantic_signature(restored) == original
    assert list(_annotation(restored).target_ids) == ["eAB"]
    assert float(_annotation(restored).values[0]) == 3.0


@pytest.mark.mandatory
def test_adjacent_merge_keeps_surviving_edge_annotation_with_unitig_id() -> None:
    graph = records_to_tocumg(
        graph_id="edge_id_collision",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [1], "coverage": 8.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [1], "coverage": 8.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0, 1], "coverage": 8.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [1], "coverage": 8.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
    right = graph.unitig_id_for_member("B")
    for link in graph.cdbg.links:
        if link.link_id == "eBC":
            link.link_id = right
    graph.link_coverage[right] = graph.link_coverage.pop("eBC")
    _annotate(graph, feature="cov", target_type="edge", values={right: 4.0})
    merged, _edit = merge_adjacent(graph, "eAB", union_colours=True)
    assert right in {link.link_id for link in merged.cdbg.links}
    assert list(_annotation(merged).target_ids) == [right]
    assert float(_annotation(merged).values[0]) == 4.0


@pytest.mark.mandatory
def test_adjacent_merge_keeps_full_annotation_id_when_unitig_ids_are_short() -> None:
    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    rename = {left: "a", right: "b"}
    for unitig in graph.cdbg.unitigs:
        unitig.unitig_id = rename[unitig.unitig_id]
    for row in graph.cdbg.mapping:
        row.unitig_id = rename[row.unitig_id]
    for link in graph.cdbg.links:
        link.source = rename[link.source]
        link.target = rename[link.target]
    graph.node_coverage = {rename[key]: value for key, value in graph.node_coverage.items()}
    graph.lineage = {rename[key]: value for key, value in graph.lineage.items()}
    _annotate(graph, feature="cov", target_type="node", values={"a": 1.5})
    merged, _edit = merge_adjacent(graph, "eAB", union_colours=True)
    new_id = merged.cdbg.unitigs[0].unitig_id
    assert list(_annotation(merged).target_ids) == [new_id]
    assert len(str(_annotation(merged).target_ids[0])) == len(new_id)


@pytest.mark.mandatory
def test_bubble_merge_keeps_node_annotation_and_rolls_back() -> None:
    graph, left, right = _same_sequence_strain()
    _annotate(graph, feature="cov", target_type="node", values={right: 4.0, left: 2.0})
    merged, edit = merge_instances(graph, [left, right], left)
    assert list(_annotation(merged).target_ids) == [left]
    assert float(_annotation(merged).values[0]) == 2.0
    restored = revert(merged, edit)
    assert set(_annotation(restored).target_ids.tolist()) == {left, right}


@pytest.mark.mandatory
def test_adjacent_merge_refuses_reverse_strand_crossover() -> None:
    graph = records_to_tocumg(
        graph_id="reverse_cross",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "P", "sequence": "AAAAAA", "colors": [0], "coverage": 4.0},
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [1], "coverage": 8.0},
            {"id": "Q", "sequence": "CCCCCC", "colors": [1], "coverage": 4.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0, 1], "coverage": 8.0},
            {"id": "ePB", "source": "P", "target": "B", "colors": [0], "coverage": 4.0},
            {"id": "eAQ", "source": "A", "target": "Q", "colors": [1], "coverage": 4.0},
        ],
    )
    by_id = {link.link_id: link for link in graph.cdbg.links}
    by_id["eAB"].overlap = 0
    by_id["eAB"].orientation = "++"
    by_id["ePB"].overlap = 0
    by_id["ePB"].orientation = "+-"
    by_id["eAQ"].overlap = 0
    by_id["eAQ"].orientation = "-+"
    with pytest.raises(ValueError, match="reverse strand"):
        merge_adjacent(graph, "eAB", union_colours=True)


@pytest.mark.mandatory
def test_isolated_copy_does_not_bypass_link_signature() -> None:
    graph, left, right = _same_sequence_strain()
    sink = graph.unitig_id_for_member("T")
    outgoing = [link for link in graph.cdbg.links if link.source in {left, right} and link.target == sink]
    outgoing[0].overlap = 1
    outgoing[1].overlap = 2
    sample = graph.unitig(left)
    copy_id = "u-isolated"
    graph.cdbg.unitigs.append(
        sample.__class__(
            unitig_id=copy_id,
            sequence=sample.sequence,
            members=["iso"],
            color_ids=list(sample.color_ids),
        )
    )
    graph.node_coverage[copy_id] = 1.0
    graph.lineage[copy_id] = {"sequence_hash": "x", "parent_instance": left}
    with pytest.raises(ValueError, match="incident links differ"):
        merge_instances(graph, [left, right, copy_id], left)


def _chain_bubble():
    graph = records_to_tocumg(
        graph_id="chain_bubble",
        colors=[{"color_id": "1", "namespace": "sample", "value": "taxon_2"}],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [1], "coverage": 91.0},
            {"id": "A", "sequence": "ATATATAT", "colors": [1], "coverage": 90.0},
            {"id": "B", "sequence": "CGCGCGCG", "colors": [1], "coverage": 90.0},
            {"id": "E", "sequence": "TGTGTGTG", "colors": [1], "coverage": 1.0},
            {"id": "T", "sequence": "GGCCTTAA", "colors": [1], "coverage": 91.0},
        ],
        links=[
            {"id": "eSA", "source": "S", "target": "A", "colors": [1], "coverage": 90.0},
            {"id": "eAB", "source": "A", "target": "B", "colors": [1], "coverage": 90.0},
            {"id": "eBT", "source": "B", "target": "T", "colors": [1], "coverage": 90.0},
            {"id": "eSE", "source": "S", "target": "E", "colors": [1], "coverage": 1.0},
            {"id": "eET", "source": "E", "target": "T", "colors": [1], "coverage": 1.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
    return graph


@pytest.mark.mandatory
def test_search_proposes_each_adjacent_merge_once(monkeypatch) -> None:
    import bubbleblower.search as search

    graph = _chain_bubble()
    assert detect_bubbles(graph)
    calls: list[str] = []
    original = search.merge_adjacent

    def counted(graph, link_id, **kwargs):
        calls.append(link_id)
        return original(graph, link_id, **kwargs)

    monkeypatch.setattr(search, "merge_adjacent", counted)
    greedy_search(graph, max_iterations=1, min_score_gain=-10, mode="coverage")
    assert calls.count("eAB") == 1
    bubble = detect_bubbles(graph)[0]
    from bubbleblower.classify import LaunchDecision, classify_bubble
    from bubbleblower.features import extract_features

    decision = LaunchDecision(
        bubble.bubble_id,
        "merge",
        classify_bubble(extract_features(graph, bubble), mode="coverage"),
        "test",
    )
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    calls.clear()
    skipped = list(propose_edits(graph, bubble, decision=decision, skip_pairs={(left, right)}))
    assert all(edit.reason != f"merge adjacent union {left} {right}" for _edited, edit in skipped)
    assert "eAB" not in calls


@pytest.mark.mandatory
def test_failed_inplace_merge_leaves_the_graph_unchanged(monkeypatch) -> None:
    from bubbleblower.graph import AssemblyGraph

    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    right = graph.unitig_id_for_member("B")
    _annotate(graph, feature="cov", target_type="node", values={left: 1.5, right: 2.5})
    original = semantic_signature(graph)
    unitig_order = [unitig.unitig_id for unitig in graph.cdbg.unitigs]
    link_order = [link.link_id for link in graph.cdbg.links]
    coverage_order = list(graph.node_coverage)
    lineage_order = list(graph.lineage)
    annotation_ids = list(_annotation(graph).target_ids)
    annotation_values = [float(value) for value in _annotation(graph).values]
    calls = {"n": 0}
    real = AssemblyGraph.validate

    def boom(self):
        calls["n"] += 1
        if calls["n"] == 1:
            raise ValueError("forced validation failure")
        return real(self)

    monkeypatch.setattr(AssemblyGraph, "validate", boom)
    with pytest.raises(ValueError, match="forced validation failure"):
        merge_adjacent(graph, "eAB", copy_graph=False, union_colours=True)
    monkeypatch.undo()
    assert semantic_signature(graph) == original
    assert [unitig.unitig_id for unitig in graph.cdbg.unitigs] == unitig_order
    assert [link.link_id for link in graph.cdbg.links] == link_order
    assert list(graph.node_coverage) == coverage_order
    assert list(graph.lineage) == lineage_order
    assert list(_annotation(graph).target_ids) == annotation_ids
    assert [float(value) for value in _annotation(graph).values] == annotation_values


@pytest.mark.mandatory
def test_adjacent_merge_preserves_sample_annotation_alongside_cfa_layer() -> None:
    graph = _adjacent_pair()
    left = graph.unitig_id_for_member("A")
    _annotate(graph, feature="cov", target_type="node", values={left: 2.25})
    assert any(layer.namespace == "cfa" for layer in graph.cdbg.annotations)
    merged, edit = merge_adjacent(graph, "eAB", union_colours=True)
    sample_merged = _annotation(merged, namespace="sample", feature="cov")
    assert list(sample_merged.target_ids) == [merged.cdbg.unitigs[0].unitig_id]
    assert float(sample_merged.values[0]) == 2.25
    restored = revert(merged, edit)
    sample_restored = _annotation(restored, namespace="sample", feature="cov")
    assert list(sample_restored.target_ids) == [left]
    assert float(sample_restored.values[0]) == 2.25
    assert any(layer.namespace == "cfa" for layer in restored.cdbg.annotations)


@pytest.mark.mandatory
def test_adjacent_uses_observed_lengths_and_keeps_cfa_positions():
    graph = _adjacent_pair()
    left, right = (graph.unitig_id_for_member(m) for m in ("A", "B"))
    graph.colour_policies["sample"] = WEIGHTED_POLICY
    graph.unitig(right).sequence = "TTGG"
    graph.lineage[right]["sequence_hash"] = sequence_hash("TTGG")
    graph.unitig(right).color_ids = [0, 1]
    row = next(r for r in graph.cdbg.mapping if r.unitig_id == right)
    row.length, row.color_ids = 4, [0, 1]
    graph.colour_weights = {left: {0: 0.3}, right: {0: 0.9}}
    graph.cdbg.color_weights = [
        dict(target_type="node", target_id="A", color_id="0", weight="0.3"),
        dict(target_type="node", target_id="B", color_id="0", weight="0.9"),
        dict(target_type="edge", target_id="eAB", color_id="0", weight="0.2"),
    ]
    graph.validate()
    merged, edit = merge_adjacent(graph, "eAB", union_colours=True)
    uid, = edit.target_ids
    assert merged.colour_weights[uid][0] == pytest.approx(0.5)
    assert merged.cdbg.color_weights == graph.cdbg.color_weights
    copied, dup = duplicate_instance(merged, uid)
    assert len(copied.cdbg.color_weights) == 6
    assert sorted(float(r["weight"]) for r in copied.cdbg.color_weights) == [0.1, 0.1, 0.15, 0.15, 0.45, 0.45]
    assert revert(copied, dup).cdbg.color_weights == graph.cdbg.color_weights
    assert revert(merged, edit).colour_weights == graph.colour_weights
