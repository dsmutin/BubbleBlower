"""Mandatory tests for MetaMetro EditProposal routing and edit reversibility (#299)."""

from __future__ import annotations

import pytest
from metametro.contracts.colouring import WEIGHTED_POLICY
from metametro.edits import EditProposal, validate_edit_application, validate_edit_proposal
from metametro.errors import ContractError

from bubbleblower.detect import detect_bubbles
from bubbleblower.edits import (
    PROPOSAL_SOURCE,
    cut_link,
    merge_adjacent,
    merge_instances,
    paired_split_groups,
    pop_branch,
    revert,
    split_instance,
    split_unitig_boundary,
)
from bubbleblower.graph import AssemblyGraph, records_to_tocumg, semantic_signature
from bubbleblower.search import greedy_search


def _simple_bubble() -> AssemblyGraph:
    return records_to_tocumg(
        graph_id="ep_bubble",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B1", "sequence": "TTTTGGGG", "colors": [0], "coverage": 9.5},
            {"id": "B2", "sequence": "TTTTAGGG", "colors": [0], "coverage": 1.2},
            {"id": "T", "sequence": "CCCCAAAA", "colors": [0], "coverage": 10.0},
        ],
        links=[
            {"id": "eSB1", "source": "S", "target": "B1", "colors": [0], "coverage": 9.5},
            {"id": "eSB2", "source": "S", "target": "B2", "colors": [0], "coverage": 1.2},
            {"id": "eB1T", "source": "B1", "target": "T", "colors": [0], "coverage": 9.5},
            {"id": "eB2T", "source": "B2", "target": "T", "colors": [0], "coverage": 1.2},
        ],
    )


def _error_bubble_for_search() -> AssemblyGraph:
    return records_to_tocumg(
        graph_id="ep_search_bubble",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
        ],
        nodes=[
            {"id": "S", "sequence": "ACGTACGTACGT", "colors": [0], "coverage": 50.0},
            {"id": "B1", "sequence": "TTTTGGGGCCCC", "colors": [0], "coverage": 49.0},
            {"id": "B2", "sequence": "TTTTAGGGCCCC", "colors": [0], "coverage": 1.0},
            {"id": "T", "sequence": "CCCCAAAATTTT", "colors": [0], "coverage": 50.0},
        ],
        links=[
            {"id": "eSB1", "source": "S", "target": "B1", "colors": [0], "coverage": 49.0},
            {"id": "eSB2", "source": "S", "target": "B2", "colors": [0], "coverage": 1.0},
            {"id": "eB1T", "source": "B1", "target": "T", "colors": [0], "coverage": 49.0},
            {"id": "eB2T", "source": "B2", "target": "T", "colors": [0], "coverage": 1.0},
        ],
    )


def _adjacent_chain() -> AssemblyGraph:
    graph = records_to_tocumg(
        graph_id="ep_chain",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [0], "coverage": 8.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [0], "coverage": 9.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0], "coverage": 8.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [0], "coverage": 8.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
        link.orientation = "++"
    return graph


def _splittable_repeat() -> AssemblyGraph:
    return records_to_tocumg(
        graph_id="ep_repeat",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "L1", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "L2", "sequence": "TGCATGCA", "colors": [1], "coverage": 12.0},
            {"id": "R", "sequence": "GGGGCCCC", "colors": [0, 1], "coverage": 22.0},
            {"id": "O1", "sequence": "AAAATTTT", "colors": [0], "coverage": 10.0},
            {"id": "O2", "sequence": "TTTTAAAA", "colors": [1], "coverage": 12.0},
        ],
        links=[
            {"id": "eL1R", "source": "L1", "target": "R", "colors": [0], "coverage": 10.0},
            {"id": "eL2R", "source": "L2", "target": "R", "colors": [1], "coverage": 12.0},
            {"id": "eRO1", "source": "R", "target": "O1", "colors": [0], "coverage": 10.0},
            {"id": "eRO2", "source": "R", "target": "O2", "colors": [1], "coverage": 12.0},
        ],
    )


def _duplicate_pair() -> AssemblyGraph:
    return records_to_tocumg(
        graph_id="ep_dup",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
        ],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "D1", "sequence": "GGGGAAAA", "colors": [0], "coverage": 6.0},
            {"id": "D2", "sequence": "GGGGAAAA", "colors": [0], "coverage": 4.0},
            {"id": "T", "sequence": "CCCCTTTT", "colors": [0], "coverage": 10.0},
        ],
        links=[
            {"id": "eSD1", "source": "S", "target": "D1", "colors": [0], "coverage": 6.0},
            {"id": "eSD2", "source": "S", "target": "D2", "colors": [0], "coverage": 4.0},
            {"id": "eD1T", "source": "D1", "target": "T", "colors": [0], "coverage": 6.0},
            {"id": "eD2T", "source": "D2", "target": "T", "colors": [0], "coverage": 4.0},
        ],
    )


@pytest.mark.mandatory
def test_pop_branch_applies_metametro_proposal_and_reverts() -> None:
    graph = _simple_bubble()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    bubbles = detect_bubbles(graph)
    assert len(bubbles) == 1

    popped, edit = pop_branch(graph, bubbles[0], 1)

    assert isinstance(edit.proposal, EditProposal)
    assert edit.proposal.proposal_id == edit.edit_id
    assert edit.proposal.source == PROPOSAL_SOURCE
    validate_edit_proposal(edit.proposal, graph.cdbg)
    ops = [item.operation for item in edit.proposal.edits]
    assert "remove_node" in ops
    assert "remove_edge" in ops
    validate_edit_application(edit.proposal, graph.cdbg, popped.cdbg)
    prov = popped.cdbg.metadata["edit_provenance"]
    assert prov["proposal_id"] == edit.edit_id

    reverted = revert(popped, edit)
    assert semantic_signature(reverted) == orig_sig
    assert reverted.cdbg.metadata["graph_id"] == orig_graph_id
    assert "edit_provenance" not in reverted.cdbg.metadata


@pytest.mark.mandatory
def test_cut_link_applies_metametro_proposal_and_reverts() -> None:
    graph = _simple_bubble()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]

    cut, edit = cut_link(graph, "eSB2", reason="drop weak link")

    assert isinstance(edit.proposal, EditProposal)
    assert edit.proposal.proposal_id == edit.edit_id
    assert edit.proposal.source == PROPOSAL_SOURCE
    assert [item.operation for item in edit.proposal.edits] == ["remove_edge"]
    assert edit.proposal.edits[0].target == "eSB2"
    validate_edit_application(edit.proposal, graph.cdbg, cut.cdbg)
    assert cut.cdbg.metadata["edit_provenance"]["proposal_id"] == edit.edit_id

    reverted = revert(cut, edit)
    assert semantic_signature(reverted) == orig_sig
    assert reverted.cdbg.metadata["graph_id"] == orig_graph_id
    assert "edit_provenance" not in reverted.cdbg.metadata


@pytest.mark.mandatory
def test_merge_adjacent_applies_metametro_proposal_and_reverts_copy_and_inplace() -> None:
    graph = _adjacent_chain()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    orig_compaction = graph.cdbg.metadata.get("compaction")

    merged, edit = merge_adjacent(graph, "eAB")

    assert isinstance(edit.proposal, EditProposal)
    assert edit.proposal.proposal_id == edit.edit_id
    assert edit.proposal.source == PROPOSAL_SOURCE
    validate_edit_proposal(edit.proposal, graph.cdbg)
    assert [item.operation for item in edit.proposal.edits] == ["merge_unitigs"]
    prov = merged.cdbg.metadata["edit_provenance"]
    assert prov["proposal_id"] == edit.edit_id
    assert edit.target_ids[0] in prov["unitig_parents"]

    reverted = revert(merged, edit)
    assert semantic_signature(reverted) == orig_sig
    assert reverted.cdbg.metadata["graph_id"] == orig_graph_id
    assert reverted.cdbg.metadata.get("compaction") == orig_compaction
    assert "edit_provenance" not in reverted.cdbg.metadata

    # In-place merge preserves object identity and reverts cleanly.
    inplace_graph = _adjacent_chain()
    same, inplace_edit = merge_adjacent(inplace_graph, "eAB", copy_graph=False)
    assert same is inplace_graph
    assert isinstance(inplace_edit.proposal, EditProposal)
    restored = revert(inplace_graph, inplace_edit)
    assert semantic_signature(restored) == orig_sig
    assert restored.cdbg.metadata["graph_id"] == orig_graph_id
    assert restored.cdbg.metadata.get("compaction") == orig_compaction
    assert "edit_provenance" not in restored.cdbg.metadata


@pytest.mark.mandatory
def test_merge_instances_applies_metametro_proposal_and_reverts() -> None:
    graph = _duplicate_pair()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    d1 = graph.unitig_id_for_member("D1")
    d2 = graph.unitig_id_for_member("D2")

    merged, edit = merge_instances(graph, [d1, d2])

    assert isinstance(edit.proposal, EditProposal)
    assert edit.proposal.proposal_id == edit.edit_id
    assert edit.proposal.source == PROPOSAL_SOURCE
    validate_edit_proposal(edit.proposal, graph.cdbg)
    assert any(item.operation == "remove_node" and item.target == d2 for item in edit.proposal.edits)
    assert merged.cdbg.metadata["edit_provenance"]["proposal_id"] == edit.edit_id

    reverted = revert(merged, edit)
    assert semantic_signature(reverted) == orig_sig
    assert reverted.cdbg.metadata["graph_id"] == orig_graph_id
    assert "edit_provenance" not in reverted.cdbg.metadata


@pytest.mark.mandatory
def test_split_instance_applies_metametro_proposal_and_reverts() -> None:
    graph = _splittable_repeat()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    repeat_id = graph.unitig_id_for_member("R")

    split_graph, edit = split_instance(
        graph,
        repeat_id,
        groups=[("eL1R", "eRO1"), ("eL2R", "eRO2")],
        colour_masks=[[0], [1]],
    )

    assert isinstance(edit.proposal, EditProposal)
    assert edit.proposal.proposal_id == edit.edit_id
    assert edit.proposal.source == PROPOSAL_SOURCE
    ops = [item.operation for item in edit.proposal.edits]
    assert "remove_node" in ops
    assert "remove_edge" in ops
    assert "add_edge" in ops
    assert split_graph.cdbg.metadata["edit_provenance"]["proposal_id"] == edit.edit_id

    reverted = revert(split_graph, edit)
    assert semantic_signature(reverted) == orig_sig
    assert reverted.cdbg.metadata["graph_id"] == orig_graph_id
    assert "edit_provenance" not in reverted.cdbg.metadata


@pytest.mark.mandatory
def test_split_unitig_boundary_applies_metametro_split_unitig_and_reverts() -> None:
    graph = _adjacent_chain()
    merged, _merge_edit = merge_adjacent(graph, "eAB")
    merged_id = _merge_edit.target_ids[0]
    merged_sig = semantic_signature(merged)
    merged_graph_id = merged.cdbg.metadata["graph_id"]

    split_graph, edit = split_unitig_boundary(merged, merged_id, cut_after=0)

    assert isinstance(edit.proposal, EditProposal)
    assert edit.proposal.proposal_id == edit.edit_id
    assert edit.proposal.source == PROPOSAL_SOURCE
    assert len(edit.proposal.edits) == 1
    assert edit.proposal.edits[0].operation == "split_unitig"
    assert edit.proposal.edits[0].target == merged_id
    assert edit.proposal.edits[0].parameters == {"cut_after": 0}
    validate_edit_application(edit.proposal, merged.cdbg, split_graph.cdbg)
    assert len(edit.target_ids) == 2
    assert set(edit.target_ids).issubset(split_graph.node_coverage)
    assert split_graph.cdbg.metadata["edit_provenance"]["proposal_id"] == edit.edit_id

    reverted = revert(split_graph, edit)
    assert semantic_signature(reverted) == merged_sig
    assert reverted.cdbg.metadata["graph_id"] == merged_graph_id

    with pytest.raises((ValueError, ContractError)):
        split_unitig_boundary(merged, merged_id, cut_after=-1)
    with pytest.raises((ValueError, ContractError)):
        split_unitig_boundary(merged, merged_id, cut_after=1)
    with pytest.raises((ValueError, ContractError)):
        split_unitig_boundary(graph, graph.unitig_id_for_member("A"), cut_after=0)


@pytest.mark.mandatory
def test_greedy_search_accepted_edits_carry_valid_proposals_and_revert_cleanly() -> None:
    graph = _error_bubble_for_search()
    orig_sig = semantic_signature(graph)

    result = greedy_search(graph)
    assert result.edits
    for edit in result.edits:
        assert isinstance(edit.proposal, EditProposal)
        assert edit.proposal.proposal_id == edit.edit_id
        assert edit.proposal.source == PROPOSAL_SOURCE
        assert edit.proposal.edits

    current = result.graph
    for edit in reversed(result.edits):
        current = revert(current, edit)
    assert semantic_signature(current) == orig_sig


@pytest.mark.mandatory
def test_chained_merge_revert_restores_first_edit_provenance_and_annotation_provenance() -> None:
    """Kills M07 (chain edit_provenance restore) and M08 (annotation parent_graph_id restore)."""
    graph = _adjacent_chain()
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    orig_ann_provs = [layer.provenance for layer in graph.cdbg.annotations]

    first, edit1 = merge_adjacent(graph, "eAB")
    first_prov = dict(first.cdbg.metadata["edit_provenance"])
    first_graph_id = first.cdbg.metadata["graph_id"]
    first_ann_provs = [layer.provenance for layer in first.cdbg.annotations]

    second, edit2 = merge_adjacent(first, "eBC")
    assert second.cdbg.metadata["edit_provenance"]["proposal_id"] == edit2.edit_id
    assert second.cdbg.metadata["edit_provenance"]["proposal_id"] != edit1.edit_id

    back_to_first = revert(second, edit2)
    assert back_to_first.cdbg.metadata["graph_id"] == first_graph_id
    assert back_to_first.cdbg.metadata["edit_provenance"]["proposal_id"] == edit1.edit_id
    assert back_to_first.cdbg.metadata["edit_provenance"] == first_prov
    assert [layer.provenance for layer in back_to_first.cdbg.annotations] == first_ann_provs

    back_to_orig = revert(back_to_first, edit1)
    assert back_to_orig.cdbg.metadata["graph_id"] == orig_graph_id
    assert "edit_provenance" not in back_to_orig.cdbg.metadata
    assert [layer.provenance for layer in back_to_orig.cdbg.annotations] == orig_ann_provs


@pytest.mark.mandatory
def test_caller_annotation_layer_survives_pop_and_reverts_cleanly() -> None:
    """Kills M15 (caller annotation returned after _apply_proposal) and M19 (restore_pop annotations)."""
    from metametro.formats.cdbg.annotations import annotate_cdbg

    graph = _simple_bubble()
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    s_id = graph.unitig_id_for_member("S")
    b2_id = graph.unitig_id_for_member("B2")
    annotate_cdbg(
        graph.cdbg,
        namespace="caller",
        feature="score",
        target_type="node",
        dtype="float64",
        kind="scalar",
        values={s_id: 1.5, b2_id: 0.25},
        provenance={
            "source": "test",
            "method": "manual",
            "version": "1",
            "parameters": {},
            "parent_graph_id": orig_graph_id,
            "parent_schema_version": graph.cdbg.metadata["schema_version"],
            "parent_contract_version": graph.cdbg.metadata["contract_version"],
        },
    )
    orig_caller = next(
        layer for layer in graph.cdbg.annotations if layer.namespace == "caller"
    )
    bubbles = detect_bubbles(graph)
    popped, edit = pop_branch(graph, bubbles[0], 1)

    caller_after = [
        layer for layer in popped.cdbg.annotations if layer.namespace == "caller"
    ]
    assert len(caller_after) == 1
    assert caller_after[0].provenance.parent_graph_id == popped.cdbg.metadata["graph_id"]
    assert s_id in set(caller_after[0].target_ids.tolist())
    assert b2_id not in set(caller_after[0].target_ids.tolist())

    reverted = revert(popped, edit)
    caller_reverted = [
        layer for layer in reverted.cdbg.annotations if layer.namespace == "caller"
    ]
    assert len(caller_reverted) == 1
    assert set(caller_reverted[0].target_ids.tolist()) == {s_id, b2_id}
    assert caller_reverted[0].provenance == orig_caller.provenance
    assert caller_reverted[0].provenance.parent_graph_id == orig_graph_id


@pytest.mark.mandatory
def test_split_instance_preserves_link_ids_read_support_edge_annotations_and_unitig_parents() -> None:
    """Covers B2 (link_id, read_support_score, carried CFA edge annotations) and kills M16."""
    from bubbleblower.score import read_support_score

    graph = _splittable_repeat()
    for link in graph.cdbg.links:
        graph.read_support[link.link_id] = 5.0
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    repeat_id = graph.unitig_id_for_member("R")

    split_graph, edit = split_instance(
        graph,
        repeat_id,
        groups=[("eL1R", "eRO1"), ("eL2R", "eRO2")],
        colour_masks=[[0], [1]],
    )

    # M16: edit_provenance records parent_graph_id and unitig_parents for every created copy.
    prov = split_graph.cdbg.metadata["edit_provenance"]
    assert prov["parent_graph_id"] == orig_graph_id
    for new_id in edit.target_ids:
        assert prov["unitig_parents"][new_id] == [repeat_id]

    # B2 & R2f: grouped link ids stay intact in links and edit_provenance.link_parents,
    # read_support_score stays positive, and carried CFA edge coverage stays.
    link_ids = {link.link_id for link in split_graph.cdbg.links}
    assert {"eL1R", "eL2R", "eRO1", "eRO2"}.issubset(link_ids)
    assert {"eL1R", "eL2R", "eRO1", "eRO2"}.issubset(prov["link_parents"])
    assert not any(key.startswith(f"l_{edit.edit_id}_") for key in prov["link_parents"])
    assert read_support_score(split_graph) > 0.0
    edge_cov_layers = [
        layer
        for layer in split_graph.cdbg.annotations
        if layer.namespace == "cfa" and layer.feature == "coverage" and layer.target_type == "edge"
    ]
    assert len(edge_cov_layers) == 1
    assert {"eL1R", "eL2R", "eRO1", "eRO2"}.issubset(set(edge_cov_layers[0].target_ids.tolist()))


@pytest.mark.mandatory
def test_split_instance_double_stranded_leftover_links_and_revert() -> None:
    """Fixes expected double-stranded (--) leftover link distribution across split copies and revert (B2)."""
    graph = records_to_tocumg(
        graph_id="ep_ds_split",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TGCATGCA", "colors": [1], "coverage": 10.0},
            {"id": "T", "sequence": "GGGGCCCC", "colors": [0, 1], "coverage": 20.0},
        ],
        links=[
            {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
            {"id": "eBT", "source": "B", "target": "T", "colors": [1], "coverage": 10.0},
            {"id": "eTA", "source": "T", "target": "A", "colors": [0], "coverage": 10.0},
            {"id": "eTB", "source": "T", "target": "B", "colors": [1], "coverage": 10.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
        link.orientation = "++" if link.link_id in {"eAT", "eBT"} else "--"
    orig_sig = semantic_signature(graph)
    t_id = graph.unitig_id_for_member("T")

    split_graph, edit = split_instance(graph, t_id, groups=[("eAT",), ("eBT",)])

    assert len(edit.target_ids) == 2
    # Each leftover '--' link is distributed to both split copies (first copy keeps original link_id).
    rev_sources = {
        link.source for link in split_graph.cdbg.links if (link.orientation or "++") == "--"
    }
    assert rev_sources == set(edit.target_ids)
    link_ids = {link.link_id for link in split_graph.cdbg.links}
    assert {"eAT", "eBT", "eTA", "eTB"}.issubset(link_ids)

    reverted = revert(split_graph, edit)
    assert semantic_signature(reverted) == orig_sig


@pytest.mark.mandatory
def test_duplicate_instance_revert_restores_graph_id_and_provenance() -> None:
    """Covers B3: revert(duplicate_instance) restores graph_id, edit_provenance, and annotation provenance."""
    from bubbleblower.edits import duplicate_instance

    graph = _simple_bubble()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    orig_ann_provs = [layer.provenance for layer in graph.cdbg.annotations]
    s_id = graph.unitig_id_for_member("S")

    duplicated, edit = duplicate_instance(graph, s_id)
    reverted = revert(duplicated, edit)

    assert semantic_signature(reverted) == orig_sig
    assert reverted.cdbg.metadata["graph_id"] == orig_graph_id
    assert "edit_provenance" not in reverted.cdbg.metadata
    assert [layer.provenance for layer in reverted.cdbg.annotations] == orig_ann_provs


@pytest.mark.mandatory
def test_failed_inplace_merge_adjacent_restores_provenance(monkeypatch: pytest.MonkeyPatch) -> None:
    """Kills M18: failed in-place merge_adjacent rolls back graph_id, compaction, and edit_provenance."""
    from bubbleblower import edits as edits_mod

    graph = _adjacent_chain()
    orig_sig = semantic_signature(graph)
    orig_graph_id = graph.cdbg.metadata["graph_id"]
    orig_compaction = graph.cdbg.metadata.get("compaction")
    orig_ann_provs = [layer.provenance for layer in graph.cdbg.annotations]

    def _boom(_graph, _link_ids) -> None:
        raise ValueError("forced post-apply overlap failure")

    # _require_link_overlaps runs inside _apply_adjacent_merge AFTER _apply_proposal mutates cdbg.metadata.
    monkeypatch.setattr(edits_mod, "_require_link_overlaps", _boom)

    with pytest.raises(ValueError, match="forced post-apply overlap failure"):
        merge_adjacent(graph, "eAB", copy_graph=False)

    assert semantic_signature(graph) == orig_sig
    assert graph.cdbg.metadata["graph_id"] == orig_graph_id
    assert graph.cdbg.metadata.get("compaction") == orig_compaction
    assert "edit_provenance" not in graph.cdbg.metadata
    assert [layer.provenance for layer in graph.cdbg.annotations] == orig_ann_provs


@pytest.mark.mandatory
def test_split_instance_de_bruijn_non_forward_links_and_revert() -> None:
    """Covers R2g: non-forward (--) links on a de_bruijn graph take extra_non_forward_adds and revert."""
    graph = records_to_tocumg(
        graph_id="ep_dbg_ds_split",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTGGG", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TGCAGGG", "colors": [1], "coverage": 10.0},
            {"id": "T", "sequence": "GGGCCCC", "colors": [0, 1], "coverage": 20.0},
        ],
        links=[
            {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 10.0},
            {"id": "eBT", "source": "B", "target": "T", "colors": [1], "coverage": 10.0},
            {"id": "eTA", "source": "T", "target": "A", "colors": [0], "coverage": 10.0},
            {"id": "eTB", "source": "T", "target": "B", "colors": [1], "coverage": 10.0},
        ],
    )
    graph.cdbg.metadata["graph_type"] = "de_bruijn"
    graph.cdbg.k = 4
    for link in graph.cdbg.links:
        link.overlap = 3
        link.orientation = "++" if link.link_id in {"eAT", "eBT"} else "--"
    orig_sig = semantic_signature(graph)
    t_id = graph.unitig_id_for_member("T")

    split_graph, edit = split_instance(graph, t_id, groups=[("eAT",), ("eBT",)])

    assert isinstance(edit.proposal, EditProposal)
    # Forward links go through add_edge in proposal; non-forward '--' links are added alongside.
    assert sum(1 for item in edit.proposal.edits if item.operation == "add_edge") == 2
    rev_links = [link for link in split_graph.cdbg.links if (link.orientation or "++") == "--"]
    assert {link.source for link in rev_links} == set(edit.target_ids)
    assert {"eAT", "eBT", "eTA", "eTB"}.issubset({link.link_id for link in split_graph.cdbg.links})

    reverted = revert(split_graph, edit)
    assert semantic_signature(reverted) == orig_sig


@pytest.mark.mandatory
@pytest.mark.parametrize("weighted,expected", [(True, (0.7, 1.0)), (False, (0.4, 0.8))])
def test_parallel_weights_on_members_and_collapsing_links(weighted, expected):
    graph = _duplicate_pair()
    if weighted:
        graph.colour_policies["sample"] = WEIGHTED_POLICY
    left, right = (graph.unitig_id_for_member(m) for m in ("D1", "D2"))
    graph.colour_weights = {left: {0: 0.3}, right: {0: 0.4}}
    graph.cdbg.color_weights = [
        dict(target_type=kind, target_id=uid, color_id="0", weight=value)
        for kind, uid, value in [("node", "D1", "0.3"), ("node", "D2", "0.4"),
                                 ("edge", "eSD1", "0.8"), ("edge", "eSD2", "0.4")]
    ]
    graph.validate()
    for ids in ([left, right], [right, left]):
        merged, edit = merge_instances(graph, ids)
        assert merged.colour_weights == {ids[0]: {0: expected[0]}}
        assert {r["target_type"]: float(r["weight"]) for r in merged.cdbg.color_weights} == {
            "node": expected[0], "edge": expected[1]
        }
        rolled = revert(merged, edit)
        assert rolled.colour_weights == graph.colour_weights
        assert rolled.cdbg.color_weights == graph.cdbg.color_weights


@pytest.mark.mandatory
def test_split_apportions_copied_edges_but_moves_named_edges_intact():
    graph = _splittable_repeat()
    graph.colour_policies["sample"] = WEIGHTED_POLICY
    graph.cdbg.color_weights = [
        dict(target_type="edge", target_id=eid, color_id="0", weight="0.55")
        for eid in ["eL1R", "eRO1"]
    ]
    edited, edit = split_instance(graph, graph.unitig_id_for_member("R"), [["eL1R"], ["eL2R"]])
    assert sorted(float(r["weight"]) for r in edited.cdbg.color_weights) == [0.25, 0.3, 0.55]
    assert revert(edited, edit).cdbg.color_weights == graph.cdbg.color_weights


@pytest.mark.mandatory
def test_observed_labels_pair_both_ends_only_on_a_bijection():
    from bubbleblower.structure import structure

    graph = _splittable_repeat()
    uid = graph.unitig_id_for_member("R")
    groups = [["eL1R"], ["eL2R"]]
    matched = paired_split_groups(graph, uid, groups, {0, 1})
    assert matched == [["eL1R", "eRO1"], ["eL2R", "eRO2"]]
    child, edit = split_instance(graph, uid, matched)
    assert structure(child).lines == 2
    assert structure(child).branch_excess == 0
    assert len(child.cdbg.links) == len(graph.cdbg.links)
    assert semantic_signature(revert(child, edit)) == semantic_signature(graph)
    graph.cdbg.links.reverse()
    assert paired_split_groups(graph, uid, groups, {0, 1}) == matched
    assert paired_split_groups(graph, uid, groups, {0}) is None
    graph.link("eRO2").color_ids = [0]
    assert paired_split_groups(graph, uid, groups, {0, 1}) is None
