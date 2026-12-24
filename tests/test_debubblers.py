"""Mandatory graph-only debubblers: error pop, strain retain, multi split."""

from __future__ import annotations

import pytest

from bubbleblower.colour_break import break_read_colour_chimeras
from bubbleblower.debubblers import classify_debubble, compact_same_colour, resolve_debubbler
from bubbleblower.edits import merge_adjacent, revert
from bubbleblower.detect import detect_bubbles
from bubbleblower.fixtures import error_bubble, strain_bubble
from bubbleblower.graph import records_to_tocumg
from bubbleblower.modes import resolve_mode

pytestmark = pytest.mark.mandatory

_NAMES = ("kmer_divergence", "colour_topology")


def _three_branch():
    """Three equal-colour branches that share one source and one sink."""
    return records_to_tocumg(
        graph_id="three_branch",
        colors=[{"color_id": "0", "namespace": "sample", "value": "taxon_1"}],
        nodes=[
            {"id": "S", "sequence": "ACGTACGT", "colors": [0], "coverage": 150.0},
            {"id": "A", "sequence": "AAAAAAAA", "colors": [0], "coverage": 50.0},
            {"id": "B", "sequence": "CCCCCCCC", "colors": [0], "coverage": 50.0},
            {"id": "C", "sequence": "GGGGGGGG", "colors": [0], "coverage": 50.0},
            {"id": "T", "sequence": "GGCCTTAA", "colors": [0], "coverage": 150.0},
        ],
        links=[
            {"id": "eSA", "source": "S", "target": "A", "colors": [0], "coverage": 50.0},
            {"id": "eAT", "source": "A", "target": "T", "colors": [0], "coverage": 50.0},
            {"id": "eSB", "source": "S", "target": "B", "colors": [0], "coverage": 50.0},
            {"id": "eBT", "source": "B", "target": "T", "colors": [0], "coverage": 50.0},
            {"id": "eSC", "source": "S", "target": "C", "colors": [0], "coverage": 50.0},
            {"id": "eCT", "source": "C", "target": "T", "colors": [0], "coverage": 50.0},
        ],
    )


def test_error_bubble_pops_weak_branch() -> None:
    """Both models remove the 1x branch and keep the 90x branch."""
    graph = error_bubble()
    for name in _NAMES:
        decision = classify_debubble(graph, detect_bubbles(graph)[0], name)
        assert decision.label == "error"
        assert decision.action == "pop"
        resolved = resolve_mode(graph, name)
        assert "E" not in resolved.member_ids()
        assert "A" in resolved.member_ids()
        resolved.validate()
    assert "E" in graph.member_ids()


def test_strain_bubble_keeps_both_alleles() -> None:
    """30x and 90x disjoint alleles are variation. Neither model pops."""
    graph = strain_bubble()
    for name in _NAMES:
        decision = classify_debubble(graph, detect_bubbles(graph)[0], name)
        assert decision.label == "variation"
        assert decision.action == "retain"
        resolved = resolve_debubbler(graph, name)
        assert {"A", "B", "S", "T"} <= resolved.member_ids()
        sequences = {unitig.sequence for unitig in resolved.cdbg.unitigs}
        assert "ATATCG" in sequences
        assert "CGCGTA" in sequences
        resolved.validate()


def test_three_branch_bubble_is_multi() -> None:
    """Three branches are multi. The edited graph still validates."""
    graph = _three_branch()
    bubble = detect_bubbles(graph)[0]
    assert len(bubble.branches) == 3
    for name in _NAMES:
        decision = classify_debubble(graph, bubble, name)
        assert decision.label == "multi"
        resolved = resolve_debubbler(graph, name)
        resolved.validate()


def test_read_colour_break_splits_a_chimera(tmp_path) -> None:
    """A contig painted by two accessions is emitted as two pieces."""
    left = "A" * 24
    right = "C" * 24
    chimera = left + right
    fastq = tmp_path / "reads.fastq"
    lines = []
    for index in range(3):
        lines.extend([f"@GCF_000000001_{index}", left + "T" * 8, "+", "I" * 32])
        lines.extend([f"@GCF_000000002_{index}", "G" * 8 + right, "+", "I" * 32])
    fastq.write_text("\n".join(lines) + "\n", encoding="utf-8")
    broken = break_read_colour_chimeras(
        [("chimera", chimera), ("plain", left + "T" * 8)],
        [fastq],
        k=8,
        min_run=4,
        min_piece=10,
    )
    pieces = [sequence for name, sequence in broken if name.startswith("chimera")]
    assert len(pieces) >= 2
    assert any(set(piece) == {"A"} for piece in pieces)
    assert any(set(piece) == {"C"} for piece in pieces)
    plain = [sequence for name, sequence in broken if name == "plain"]
    assert plain == [left + "T" * 8]


def test_read_colour_break_reads_badread_accession(tmp_path) -> None:
    """Badread puts the genome after the read uuid, not in the first token."""
    left = "A" * 24
    right = "C" * 24
    fastq = tmp_path / "ont.fastq"
    lines = []
    for index in range(3):
        lines.extend(
            [
                f"@uuid-{index} GCF_000000001|0,+strand,1-40 length=40",
                left + "T" * 8,
                "+",
                "I" * 32,
            ]
        )
        lines.extend(
            [
                f"@uuid-{index}b GCF_000000002|0,+strand,1-40 length=40",
                "G" * 8 + right,
                "+",
                "I" * 32,
            ]
        )
    fastq.write_text("\n".join(lines) + "\n", encoding="utf-8")
    broken = break_read_colour_chimeras(
        [("chimera", left + right)],
        [fastq],
        k=8,
        min_run=4,
        min_piece=10,
    )
    pieces = [sequence for _name, sequence in broken]
    assert len(pieces) >= 2
    assert any(set(piece) == {"A"} for piece in pieces)
    assert any(set(piece) == {"C"} for piece in pieces)


def test_read_colour_break_skips_reads_without_accession(tmp_path) -> None:
    """A badread junk header has no genome and must not abort the break."""
    sequence = "A" * 24
    fastq = tmp_path / "ont.fastq"
    lines = [
        "@d1a76fea-7ac3-25e8-e0dc-e8b011a7a067 random_seq length=24",
        sequence,
        "+",
        "I" * 24,
        "@uuid GCF_000000001|0,+strand,1-40 length=24",
        sequence,
        "+",
        "I" * 24,
    ]
    fastq.write_text("\n".join(lines) + "\n", encoding="utf-8")
    broken = break_read_colour_chimeras([("plain", sequence)], [fastq], k=8, min_run=4, min_piece=10)
    assert broken == [("plain", sequence)]


def test_adjacent_same_colour_nodes_merge() -> None:
    """A simple same-colour path collapses. Different colours stay apart."""
    graph = records_to_tocumg(
        graph_id="linear",
        colors=[
            {"color_id": "0", "namespace": "sample", "value": "taxon_1"},
            {"color_id": "1", "namespace": "sample", "value": "taxon_2"},
        ],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [0], "coverage": 10.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [1], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0], "coverage": 10.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [0, 1], "coverage": 10.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
    merged, edit = merge_adjacent(graph, "eAB")
    assert graph.member_ids() == {"A", "B", "C"}
    assert len(merged.cdbg.unitigs) == 2
    sequences = {unitig.sequence for unitig in merged.cdbg.unitigs}
    assert "ACGTACGTTTGGTTGG" in sequences
    restored = revert(merged, edit)
    assert restored.member_ids() == {"A", "B", "C"}
    scratch = graph.copy()
    inplace, _inplace_edit = merge_adjacent(scratch, "eAB", copy_graph=False)
    assert inplace is scratch
    assert any(unitig.sequence == "ACGTACGTTTGGTTGG" for unitig in inplace.cdbg.unitigs)
    compacted = compact_same_colour(graph)
    assert any(unitig.sequence == "ACGTACGTTTGGTTGG" for unitig in compacted.cdbg.unitigs)
    assert any(unitig.sequence == "GGCCAAGG" for unitig in compacted.cdbg.unitigs)


def test_compact_same_colour_copies_the_graph_once(monkeypatch) -> None:
    from bubbleblower.graph import AssemblyGraph

    graph = records_to_tocumg(
        graph_id="same_colour_chain",
        colors=[{"color_id": "0", "namespace": "sample", "value": "taxon_1"}],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [0], "coverage": 10.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [0], "coverage": 10.0},
            {"id": "D", "sequence": "CCTTAACC", "colors": [0], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0], "coverage": 10.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [0], "coverage": 10.0},
            {"id": "eCD", "source": "C", "target": "D", "colors": [0], "coverage": 10.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
    copies = {"n": 0}
    original = AssemblyGraph.copy

    def counted(self):
        copies["n"] += 1
        return original(self)

    monkeypatch.setattr(AssemblyGraph, "copy", counted)
    full_link_copies = {"n": 0}
    original_deepcopy = __import__("copy").deepcopy
    link_count = len(graph.cdbg.links)

    def counted_deepcopy(value, memo=None):
        if isinstance(value, list) and len(value) == link_count and value and hasattr(value[0], "link_id"):
            full_link_copies["n"] += 1
        return original_deepcopy(value) if memo is None else original_deepcopy(value, memo)

    monkeypatch.setattr("bubbleblower.edits.copy.deepcopy", counted_deepcopy)
    compacted = compact_same_colour(graph)
    assert len(compacted.cdbg.unitigs) == 1
    assert copies["n"] == 1
    assert full_link_copies["n"] == 0


def test_compact_same_colour_snapshots_annotations_once_per_merge(monkeypatch) -> None:
    from metametro.formats.cdbg.annotations import annotate_cdbg

    graph = records_to_tocumg(
        graph_id="annotated_chain",
        colors=[{"color_id": "0", "namespace": "sample", "value": "taxon_1"}],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [0], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [0], "coverage": 10.0},
            {"id": "C", "sequence": "GGCCAAGG", "colors": [0], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [0], "coverage": 10.0},
            {"id": "eBC", "source": "B", "target": "C", "colors": [0], "coverage": 10.0},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 0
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
    copies = {"n": 0}
    original = __import__("copy").deepcopy

    def counted(value, memo=None):
        if isinstance(value, list) and value and hasattr(value[0], "target_ids") and hasattr(value[0], "namespace"):
            copies["n"] += 1
        return original(value) if memo is None else original(value, memo)

    monkeypatch.setattr("bubbleblower.edits.copy.deepcopy", counted)
    compacted = compact_same_colour(graph)
    assert len(compacted.cdbg.unitigs) == 1
    assert copies["n"] == 2
    sample_layers = [a for a in compacted.cdbg.annotations if a.namespace == "sample" and a.feature == "cov"]
    assert len(sample_layers) == 1
    assert list(sample_layers[0].target_ids) == [compacted.cdbg.unitigs[0].unitig_id]
    assert float(sample_layers[0].values[0]) == 1.5
