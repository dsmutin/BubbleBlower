"""Mandatory tests for bootstrap confidence aggregation (#279)."""

from __future__ import annotations

from pathlib import Path
import pytest
import yaml

from bubbleblower.bootstrap import run_bootstrap, write_bootstrap
from bubbleblower.cli import main as cli_main
from bubbleblower.fixtures import error_bubble, strain_bubble

pytestmark = pytest.mark.mandatory


def test_bootstrap_reproducible_and_writes_tables(tmp_path: Path) -> None:
    """Same parameters produce identical tables and a complete manifest."""
    graph = error_bubble()
    first = run_bootstrap(graph, replicates=6, axes=("seed",), search="mcmc", seed=42, n_steps=8)
    second = run_bootstrap(graph, replicates=6, axes=("seed",), search="mcmc", seed=42, n_steps=8)
    assert first.edit_rows == second.edit_rows
    assert first.link_rows == second.link_rows
    assert first.contig_rows == second.contig_rows

    out_dir = write_bootstrap(first, tmp_path)
    assert out_dir == tmp_path / "bootstrap"
    for name in ("edit_confidence.tsv", "link_confidence.tsv", "contig_confidence.tsv", "manifest.yaml"):
        assert (out_dir / name).is_file()

    edit_header = (out_dir / "edit_confidence.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert edit_header == ["bubble_id", "edit_type", "target_signature", "count", "replicates", "confidence"]
    link_header = (out_dir / "link_confidence.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert link_header == ["link_key", "count", "replicates", "confidence"]
    contig_header = (out_dir / "contig_confidence.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert contig_header == ["contig_hash", "length", "count", "replicates", "confidence"]

    manifest = yaml.safe_load((out_dir / "manifest.yaml").read_text(encoding="utf-8"))
    assert manifest["replicates"] == 6
    assert manifest["axes"] == ["seed"]
    assert manifest["base_seed"] == 42
    assert manifest["replicate_seeds"] == [42, 43, 44, 45, 46, 47]
    assert manifest["colourings_schema_ref"] == "CAM1-110"
    assert isinstance(manifest["colourings_used"], list)
    assert "bubbleblower" in manifest["versions"]
    assert "metametro" in manifest["versions"]


def test_bootstrap_workers_match_serial() -> None:
    """Process-pool execution matches serial execution for identical seeds."""
    graph = error_bubble()
    serial = run_bootstrap(graph, replicates=4, axes=("reads",), search="greedy", seed=11, max_iterations=6, workers=1)
    parallel = run_bootstrap(graph, replicates=4, axes=("reads",), search="greedy", seed=11, max_iterations=6, workers=2)
    assert serial.edit_rows == parallel.edit_rows
    assert serial.link_rows == parallel.link_rows
    assert serial.contig_rows == parallel.contig_rows


def test_bootstrap_axes_and_validation() -> None:
    """Reads/namespaces axes run cleanly; seed-only rejects deterministic search."""
    graph = error_bubble()
    with pytest.raises(ValueError, match="seed-only bootstrap requires search='mcmc'"):
        run_bootstrap(graph, replicates=3, axes=("seed",), search="greedy", seed=1)

    reads_res = run_bootstrap(graph, replicates=5, axes=("reads",), search="greedy", seed=7, max_iterations=6)
    assert reads_res.edit_rows
    assert any(row["edit_type"] == "pop" and float(row["confidence"]) >= 0.6 for row in reads_res.edit_rows)

    ns_res = run_bootstrap(strain_bubble(), replicates=3, axes=("namespaces",), search="greedy", seed=5, max_iterations=4)
    assert ns_res.replicates == 3
    assert ns_res.contig_rows


def test_opposite_strand_cuts_keep_distinct_oriented_keys() -> None:
    """Cuts that differ only by endpoint strand keep distinct sequence keys."""
    from bubbleblower.bootstrap import debranch_junction_key
    from bubbleblower.edits import cut_link
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="strands",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "ACGTAAACGT", "colors": [], "coverage": 10.0},
            {"id": "B", "sequence": "CGTAGGCC", "colors": [], "coverage": 10.0},
        ],
        links=[
            {"id": "ePP", "source": "A", "target": "B", "colors": [], "coverage": 0.4, "orientation": "++"},
            {"id": "ePM", "source": "A", "target": "B", "colors": [], "coverage": 0.4, "orientation": "-+"},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 3
    _forward, first = cut_link(graph, "ePP", reason="test")
    _other, second = cut_link(graph, "ePM", reason="test")
    assert debranch_junction_key(first) != debranch_junction_key(second)


def test_palindromic_same_direction_cuts_share_a_sequence_key() -> None:
    """Cuts with the same endpoint sequences share one sequence-derived key."""
    from bubbleblower.bootstrap import debranch_junction_key
    from bubbleblower.edits import cut_link
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="palindrome",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [], "coverage": 10.0},
            {"id": "B", "sequence": "GTAATTAC", "colors": [], "coverage": 10.0},
            {"id": "C", "sequence": "ACGTACGT", "colors": [], "coverage": 10.0},
            {"id": "D", "sequence": "GTAATTAC", "colors": [], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [], "coverage": 0.4, "orientation": "++"},
            {"id": "eCD", "source": "C", "target": "D", "colors": [], "coverage": 0.4, "orientation": "--"},
        ],
    )
    _forward, first = cut_link(graph, "eAB", reason="test")
    _reverse, second = cut_link(graph, "eCD", reason="test")
    assert debranch_junction_key(first) == debranch_junction_key(second)


def test_distinct_debranch_cuts_do_not_share_a_junction_key() -> None:
    """Two cuts with different endpoint sequences keep different confidence keys."""
    from bubbleblower.bootstrap import debranch_junction_key
    from bubbleblower.edits import cut_link
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="shared_junction",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "TTTACGTA", "colors": [], "coverage": 10.0},
            {"id": "B", "sequence": "CGTAAAAA", "colors": [], "coverage": 10.0},
            {"id": "C", "sequence": "GGGACGTA", "colors": [], "coverage": 10.0},
            {"id": "D", "sequence": "CGTAAACC", "colors": [], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [], "coverage": 0.4, "overlap": 4},
            {"id": "eCD", "source": "C", "target": "D", "colors": [], "coverage": 0.4, "overlap": 4},
        ],
    )
    for link in graph.cdbg.links:
        link.overlap = 4
    _left, first = cut_link(graph, "eAB", reason="test")
    _right, second = cut_link(graph, "eCD", reason="test")
    assert first.payload["links"][0].overlap == 4
    assert debranch_junction_key(first).startswith("ACGTAA|")
    assert debranch_junction_key(second).startswith("ACGTAA|")
    assert debranch_junction_key(first) != debranch_junction_key(second)


def test_debranch_junction_key_ignores_twin_order() -> None:
    """Cutting either reverse-complement twin yields the same junction key."""
    from bubbleblower.bootstrap import debranch_junction_key
    from bubbleblower.edits import cut_link
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="twins",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "ACGTACGT", "colors": [], "coverage": 10.0},
            {"id": "B", "sequence": "TTGGTTGG", "colors": [], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [], "coverage": 0.4, "orientation": "++"},
            {"id": "eBA", "source": "B", "target": "A", "colors": [], "coverage": 0.4, "orientation": "--"},
        ],
    )
    graph.cdbg.metadata["k"] = 4
    _forward, first = cut_link(graph, "eAB", reason="test")
    _reverse, second = cut_link(graph, "eBA", reason="test")
    first.payload["links"] = [first.payload["links"][0]]
    second.payload["links"] = [second.payload["links"][0]]
    assert debranch_junction_key(first) == debranch_junction_key(second)


def test_bootstrap_records_debranch_by_junction_not_link_id(tmp_path: Path) -> None:
    """An accepted debranch cut is keyed by its junction sequence, not its link id."""
    from bubbleblower.colour_reads import colour_from_fastq
    from bubbleblower.graph import records_to_tocumg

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
    reads = [
        "ACGTACGTTTGGTTGG",
        "TTGGTTGGGGCCAAGG",
        "GGCCAAGGCCTTAACC",
        "CCTTAACCAACCGGTT",
        "GGCCAAGGAACCGGTT",
    ]
    fastq = tmp_path / "reads.fastq"
    lines = []
    for index, sequence in enumerate(reads * 2):
        lines.extend([f"@taxon_1_{index}", sequence, "+", "I" * len(sequence)])
    fastq.write_text("\n".join(lines) + "\n", encoding="utf-8")
    coloured = colour_from_fastq(graph, [fastq], k=8, min_depth=2)
    renamed = coloured.copy()
    for link in renamed.cdbg.links:
        if link.link_id == "eBD":
            link.link_id = "alt_eBD"
    renamed.link_coverage["alt_eBD"] = renamed.link_coverage.pop("eBD")

    first = run_bootstrap(
        coloured,
        replicates=2,
        axes=("reads",),
        search="greedy",
        seed=3,
        max_iterations=3,
        fastq_paths=[fastq],
        fastq_k=8,
        fastq_min_depth=2,
    )
    second = run_bootstrap(
        renamed,
        replicates=2,
        axes=("reads",),
        search="greedy",
        seed=3,
        max_iterations=3,
        fastq_paths=[fastq],
        fastq_k=8,
        fastq_min_depth=2,
    )
    debranch = [row for row in first.edit_rows if row["edit_type"] == "debranch"]
    assert debranch
    assert debranch[0]["bubble_id"] == debranch[0]["target_signature"]
    assert "eBD" not in debranch[0]["bubble_id"]
    assert {row["bubble_id"] for row in debranch} == {
        row["bubble_id"] for row in second.edit_rows if row["edit_type"] == "debranch"
    }
    write_bootstrap(first, tmp_path / "bootstrap")
    written = (tmp_path / "bootstrap" / "edit_confidence.tsv").read_text(encoding="utf-8")
    assert "debranch" in written
    assert debranch[0]["bubble_id"] in written


def test_bootstrap_keys_are_sequence_derived_not_unitig_ids() -> None:
    """Confidence keys stay identical when unitig and link ids are relabelled."""
    base = error_bubble()
    renamed = base.copy()
    uid_map = {u.unitig_id: f"alt_{u.unitig_id}" for u in renamed.cdbg.unitigs}
    lid_map = {l.link_id: f"alt_{l.link_id}" for l in renamed.cdbg.links}
    for u in renamed.cdbg.unitigs:
        u.unitig_id = uid_map[u.unitig_id]
    for m in renamed.cdbg.mapping:
        m.unitig_id = uid_map[m.unitig_id]
    for l in renamed.cdbg.links:
        l.link_id = lid_map[l.link_id]
        l.source = uid_map[l.source]
        l.target = uid_map[l.target]
    renamed.node_coverage = {uid_map[k]: v for k, v in renamed.node_coverage.items()}
    renamed.link_coverage = {lid_map[k]: v for k, v in renamed.link_coverage.items()}
    renamed.lineage = {uid_map[k]: v for k, v in renamed.lineage.items()}

    r1 = run_bootstrap(base, replicates=4, axes=("reads",), search="greedy", seed=9, max_iterations=6)
    r2 = run_bootstrap(renamed, replicates=4, axes=("reads",), search="greedy", seed=9, max_iterations=6)
    assert {r["bubble_id"] for r in r1.edit_rows} == {r["bubble_id"] for r in r2.edit_rows}
    assert {r["link_key"] for r in r1.link_rows} == {r["link_key"] for r in r2.link_rows}
    assert {r["contig_hash"] for r in r1.contig_rows} == {r["contig_hash"] for r in r2.contig_rows}


def test_cli_bootstrap_writes_tables(tmp_path: Path) -> None:
    """CLI --bootstrap writes bootstrap/ tables and exits 0."""
    rc = cli_main(
        [
            "--out-dir",
            str(tmp_path),
            "--bootstrap",
            "3",
            "--search",
            "mcmc",
            "--bootstrap-axes",
            "seed",
            "--bootstrap-seed",
            "7",
        ]
    )
    assert rc == 0
    for name in ("edit_confidence.tsv", "link_confidence.tsv", "contig_confidence.tsv", "manifest.yaml"):
        assert (tmp_path / "bootstrap" / name).is_file()


@pytest.mark.mandatory
def test_retained_link_key_falls_back_when_overlap_does_not_match() -> None:
    """A matching overlap keeps the junction key; a mismatched overlap uses endpoint hashes."""
    from bubbleblower.bootstrap import link_junction_key
    from bubbleblower.graph import records_to_tocumg

    graph = records_to_tocumg(
        graph_id="overlap_keys",
        colors=[],
        nodes=[
            {"id": "A", "sequence": "TTTACGTA", "colors": [], "coverage": 10.0},
            {"id": "B", "sequence": "CGTAAAAA", "colors": [], "coverage": 10.0},
            {"id": "C", "sequence": "GGGGGGGG", "colors": [], "coverage": 10.0},
        ],
        links=[
            {"id": "eAB", "source": "A", "target": "B", "colors": [], "coverage": 10.0},
            {"id": "eAC", "source": "A", "target": "C", "colors": [], "coverage": 10.0},
        ],
    )
    matched = next(link for link in graph.cdbg.links if link.link_id == "eAB")
    mismatched = next(link for link in graph.cdbg.links if link.link_id == "eAC")
    matched.overlap = 4
    mismatched.overlap = 4
    assert link_junction_key(graph, matched) == "ACGTAA"
    from bubbleblower.bootstrap import _oriented, _revcomp
    from bubbleblower.graph import sequence_hash

    source = _oriented(graph.unitig(mismatched.source).sequence, "+")
    target = _oriented(graph.unitig(mismatched.target).sequence, "+")
    pair = f"{sequence_hash(source)[:16]}:{sequence_hash(target)[:16]}"
    reverse = f"{sequence_hash(_revcomp(target))[:16]}:{sequence_hash(_revcomp(source))[:16]}"
    assert link_junction_key(graph, mismatched) == min(pair, reverse)


def test_link_junction_key_no_dinucleotide_collapse_on_bench(tmp_path: Path) -> None:
    """When overlap and metadata['k'] are absent, distinct links must not collapse to 2-mers."""
    from bubbleblower.bench_input import load_bench_graph
    from bubbleblower.bootstrap import link_junction_key

    _root, graph = load_bench_graph("bubble_strain_3_n50", namespaces=("composition",), root=tmp_path)
    keys = [link_junction_key(graph, link) for link in graph.cdbg.links]
    assert all(len(key) > 2 for key in keys)
    # 50-bubble bench has >100 distinct junctions; must not collapse to <=16 dinucleotides
    assert len(set(keys)) >= 100


@pytest.mark.parametrize("missing", [None, ""])
def test_bootstrap_accepts_links_without_orientation(missing) -> None:
    """A CDBG link with no orientation is read as ++ and bootstrap completes (#1309)."""
    graph = error_bubble()
    baseline = run_bootstrap(graph, replicates=2, axes=("reads",), search="greedy", seed=1, max_iterations=4)
    for link in graph.cdbg.links:
        link.orientation = missing
    result = run_bootstrap(graph, replicates=2, axes=("reads",), search="greedy", seed=1, max_iterations=4)
    assert result.link_rows == baseline.link_rows
    assert result.contig_rows == baseline.contig_rows
