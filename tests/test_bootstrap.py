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
def test_link_junction_key_no_dinucleotide_collapse_on_bench(tmp_path: Path) -> None:
    """When overlap and metadata['k'] are absent, distinct links must not collapse to 2-mers."""
    from bubbleblower.bench_input import load_bench_graph
    from bubbleblower.bootstrap import link_junction_key

    _root, graph = load_bench_graph("bubble_strain_3_n50", namespaces=("composition",), root=tmp_path)
    keys = [link_junction_key(graph, link) for link in graph.cdbg.links]
    assert all(len(key) > 2 for key in keys)
    # 50-bubble bench has >100 distinct junctions; must not collapse to <=16 dinucleotides
    assert len(set(keys)) >= 100
