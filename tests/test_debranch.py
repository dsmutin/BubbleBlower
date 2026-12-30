"""Debranch cuts one unsupported low-coverage link and rolls back."""

from __future__ import annotations

from pathlib import Path

import pytest

from metametro.contracts.assembly import read_fastq
from metametro.contracts.colouring import colour_by_reads
from metametro.converters.cdbg_to_cfa import cdbg_to_cfa
from metametro.formats.cfa.validator import parse_color_set

from bubbleblower.colour_reads import colour_from_fastq, genome_id
from bubbleblower.edits import cut_link, revert
from bubbleblower.generate import generate_bubble_benchmark
from bubbleblower.graph import records_to_tocumg, semantic_signature
from bubbleblower.report import write_result
from bubbleblower.search import debranch_reason, greedy_search, propose_debranch

pytestmark = pytest.mark.mandatory


def _colour(graph, tmp_path: Path, reads: list[str]):
    fastq = tmp_path / "reads.fastq"
    lines = []
    for index, sequence in enumerate(reads):
        lines.extend([f"@taxon_1_{index}", sequence, "+", "I" * len(sequence)])
    fastq.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return colour_from_fastq(graph, [fastq], k=8, min_depth=2)


def _false_link_graph(tmp_path: Path):
    graph = records_to_tocumg(
        graph_id="false_link",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [], "coverage": 10.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [], "coverage": 10.0},
            {"id": "D", "sequence": "CCTTAACC", "colors": [], "coverage": 10.0},
            {"id": "E", "sequence": "AACCGGTT", "colors": [], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [], "coverage": 10.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [], "coverage": 12.4},
            {"id": "eCD", "source": "C", "target": "D", "colors": [], "coverage": 10.0},
            {"id": "eDE", "source": "D", "target": "E", "colors": [], "coverage": 10.0},
            {"id": "eCE", "source": "C", "target": "E", "colors": [], "coverage": 10.0},
            {"id": "eBD", "source": "B", "target": "D", "colors": [], "coverage": 0.4},
        ],
    )
    reads = ["ACGTACGTTTGGTTGG", "TTGGTTGGGGCCAAGG", "GGCCAAGGCCTTAACC", "CCTTAACCAACCGGTT", "GGCCAAGGAACCGGTT"]
    return _colour(graph, tmp_path, reads * 2)


def _sample_colour(graph, fastq: Path):
    reads = [(read_id, genome_id(read_id), sequence) for read_id, sequence in read_fastq(fastq)]
    cfa = cdbg_to_cfa(graph.cdbg)
    metadata = dict(cfa.metadata)
    metadata["k"] = 8
    cfa.metadata = metadata
    coloured = colour_by_reads(cfa, reads, ["taxon_1"], min_vertex_depth=2, min_edge_kmer_density=2)
    updated = graph.copy()
    updated.cdbg.colors = [dict(row) for row in coloured.colors or []]
    by_node = {row["node_id"]: parse_color_set(row.get("color_set", "")) for row in coloured.nodes}
    by_edge = {row["edge_id"]: parse_color_set(row.get("color_set", "")) for row in coloured.edges}
    for mapping in updated.cdbg.mapping:
        mapping.color_ids = list(by_node.get(mapping.cfa_node_id, []))
    for unitig in updated.cdbg.unitigs:
        members: set[int] = set()
        for node_id in unitig.members:
            members.update(by_node.get(node_id, []))
        unitig.color_ids = sorted(members)
    for link in updated.cdbg.links:
        link.color_ids = list(by_edge.get(link.link_id, []))
    updated.validate()
    return updated


def test_cut_link_rolls_back_colours_and_coverage(tmp_path: Path) -> None:
    graph = _false_link_graph(tmp_path)
    original = semantic_signature(graph)
    link_order = [link.link_id for link in graph.cdbg.links]
    colours = {unitig.unitig_id: list(unitig.color_ids) for unitig in graph.cdbg.unitigs}
    edited, edit = cut_link(graph, "eBD", reason="test")
    assert edit.edit_type == "debranch"
    assert all(link.link_id != "eBD" for link in edited.cdbg.links)
    assert {unitig.unitig_id: list(unitig.color_ids) for unitig in edited.cdbg.unitigs} == colours
    restored = revert(edited, edit)
    assert semantic_signature(restored) == original
    assert restored.link_coverage["eBD"] == 0.4
    assert restored.link("eBD").color_ids == []
    assert [link.link_id for link in restored.cdbg.links] == link_order


def test_bridge_cut_is_refused_when_a_covered_unitig_would_lose_every_link(tmp_path: Path) -> None:
    graph = records_to_tocumg(
        graph_id="bridge",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [], "coverage": 20.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [], "coverage": 20.0},
        ],
        links=[{"id": "eAB", "source": "A", "target": "B", "colors": [], "coverage": 0.2}],
    )
    graph = _colour(graph, tmp_path, ["ACGTACGT", "TTGGTTGG"] * 2)
    assert debranch_reason(graph, "eAB") is None


def test_search_cuts_only_the_false_link(tmp_path: Path) -> None:
    graph = _false_link_graph(tmp_path)
    proposed = list(propose_debranch(graph))
    assert [edit.source_ids[0] for _edited, edit in proposed] == ["eBD"]
    result = greedy_search(graph, max_iterations=3)
    cuts = [edit for edit in result.edits if edit.edit_type == "debranch"]
    assert len(cuts) == 1
    assert cuts[0].source_ids[0] == "eBD"
    assert "namespace=sample|accession" in cuts[0].reason
    assert all(link.link_id != "eBD" for link in result.graph.cdbg.links)


def test_cut_does_not_charge_a_colour_that_was_already_stranded(tmp_path: Path) -> None:
    graph = _false_link_graph(tmp_path)
    extra = tmp_path / "extra.fastq"
    extra.write_text("@taxon_2_0\nTTGGTTGG\n+\nIIIIIIII\n@taxon_2_1\nTTGGTTGG\n+\nIIIIIIII\n", encoding="utf-8")
    graph = colour_from_fastq(graph, [tmp_path / "reads.fastq", extra], k=8, min_depth=2)
    result = greedy_search(graph, max_iterations=3)
    assert any(edit.edit_type == "debranch" for edit in result.edits)


def test_sample_namespace_cut_keeps_unitig_colours(tmp_path: Path) -> None:
    graph = _sample_colour(_false_link_graph(tmp_path), tmp_path / "reads.fastq")
    assert {row["namespace"] for row in graph.cdbg.colors} == {"sample"}
    before = {unitig.unitig_id: list(unitig.color_ids) for unitig in graph.cdbg.unitigs}
    result = greedy_search(graph, max_iterations=3)
    cuts = [edit for edit in result.edits if edit.edit_type == "debranch"]
    assert len(cuts) == 1
    assert {unitig.unitig_id: list(unitig.color_ids) for unitig in result.graph.cdbg.unitigs} == before


def _cut_ids(graph, link_id: str) -> tuple[str, ...]:
    from bubbleblower.edits import _cut_twins

    return _cut_twins(graph, link_id)


def test_debranch_proposals_keep_order_and_twins(tmp_path: Path) -> None:
    """Indexed discovery returns the same non-empty proposal list twice, including the twin."""
    graph = _false_link_graph(tmp_path)
    ends = {unitig.sequence: unitig.unitig_id for unitig in graph.cdbg.unitigs}
    extra = graph.cdbg.links[0].__class__(
        link_id="eAE",
        source=ends["ACGTACGT"],
        target=ends["AACCGGTT"],
        orientation="++",
        overlap=None,
        color_ids=[],
    )
    graph.cdbg.links.append(extra)
    graph.link_coverage["eAE"] = 0.3
    graph.validate()
    from bubbleblower.search import debranch_reason

    indexed = [(edit.source_ids, edit.reason) for _edited, edit in propose_debranch(graph)]
    scanned = []
    for link in graph.cdbg.links:
        reason = debranch_reason(graph, link.link_id)
        if reason is not None:
            scanned.append((link.link_id, reason))
    assert len(indexed) >= 1
    assert [item[0] for item in indexed] == [
        tuple(_cut_ids(graph, link_id)) for link_id, _reason in scanned
    ]
    assert [item[1] for item in indexed] == [item[1] for item in scanned]


def test_empty_string_twin_is_removed_with_its_partner(tmp_path: Path) -> None:
    """A reverse twin whose link id is empty is removed together with the forward link."""
    graph = _false_link_graph(tmp_path)
    forward = graph.link("eBD")
    twin = forward.__class__(
        link_id="",
        source=forward.target,
        target=forward.source,
        orientation="--",
        overlap=forward.overlap,
        color_ids=[],
    )
    graph.cdbg.links.append(twin)
    graph.link_coverage[""] = graph.link_coverage["eBD"]
    graph.validate()
    proposed = list(propose_debranch(graph))
    removed = [edit.source_ids for _edited, edit in proposed if "eBD" in edit.source_ids or "" in edit.source_ids]
    assert removed
    assert set(removed[0]) == {"eBD", ""}
    edited = next(item for item, edit in proposed if "eBD" in edit.source_ids)
    assert all(link.link_id not in {"eBD", ""} for link in edited.cdbg.links)


def test_ambiguous_reverse_match_is_not_proposed(tmp_path: Path) -> None:
    """Two reverse links that both match one forward link are not proposed."""
    graph = _false_link_graph(tmp_path)
    forward = graph.link("eBD")
    for link_id in ("eDB1", "eDB2"):
        graph.cdbg.links.append(
            forward.__class__(
                link_id=link_id,
                source=forward.target,
                target=forward.source,
                orientation="--",
                overlap=forward.overlap,
                color_ids=[],
            )
        )
        graph.link_coverage[link_id] = graph.link_coverage["eBD"]
    graph.validate()
    proposed_ids = {link_id for _edited, edit in propose_debranch(graph) for link_id in edit.source_ids}
    assert "eBD" not in proposed_ids
    assert "eDB1" not in proposed_ids
    assert "eDB2" not in proposed_ids


def test_fifty_bubble_graph_accepts_no_debranch() -> None:
    graph, _truth = generate_bubble_benchmark(seed=42)
    result = greedy_search(graph, max_iterations=8)
    assert all(edit.edit_type != "debranch" for edit in result.edits)


def test_debranch_writes_cut_penalty_and_run_parameters(tmp_path) -> None:
    result = greedy_search(_false_link_graph(tmp_path), max_iterations=3)
    write_result(result, tmp_path)
    history = (tmp_path / "edit_history.tsv").read_text(encoding="utf-8")
    assert "debranch" in history
    assert "colour_rule=empty_or_disjoint" in history
    header = (tmp_path / "state_scores.tsv").read_text(encoding="utf-8").splitlines()[0]
    assert "cut_penalty" in header.split("\t")
    params = (tmp_path / "debranch.json").read_text(encoding="utf-8")
    assert "coverage_fraction" in params
    assert "accession" in params or "sample" in params


@pytest.mark.parametrize("ranking", ["component", "balanced"])
def test_cut_penalty_is_preserved_in_component_ranking(tmp_path, ranking):
    graph = _false_link_graph(tmp_path)
    run = greedy_search(graph, ranking=ranking, max_iterations=3)
    assert [edit.edit_type for edit in run.edits] == ["debranch"]
    assert run.scores[-1].cut < 0
    assert run.edits[0].payload["component_gain"] == pytest.approx(run.edits[0].payload["global_gain"])
