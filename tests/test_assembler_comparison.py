"""Mandatory tests for #230/#231 contig metrics, manifest, and assembler comparison runner."""

from __future__ import annotations

import importlib.util
import re
import stat
from pathlib import Path

import pytest
import yaml

from bubbleblower.assembly_metrics import contig_f1, contig_f1_against_references

pytestmark = pytest.mark.mandatory

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = REPO_ROOT / "examples" / "half" / "manifest.yaml"
SCRIPT_PATH = REPO_ROOT / "examples" / "half" / "compare_assemblers.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("compare_assemblers", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_contig_f1_and_reference_matching() -> None:
    assert contig_f1(1.0, 1.0) == pytest.approx(1.0)
    assert contig_f1(0.0, 0.0) == 0.0
    assert contig_f1(0.8, 0.5) == pytest.approx(2 * 0.8 * 0.5 / 1.3)

    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        contig_f1(-0.1, 0.5)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        contig_f1(0.5, 1.2)

    refs = ["ACGTACGTAA", "TTTTGGGGCC"]
    contigs = ["ACGTACGTAA", "GGCCCCAAAA"]  # second is revcomp of refs[1]
    res = contig_f1_against_references(contigs, refs)
    assert res["contig_precision"] == pytest.approx(1.0)
    assert res["contig_recall"] == pytest.approx(1.0)
    assert res["contig_f1"] == pytest.approx(1.0)
    assert res["misassemblies"] == 0.0
    assert res["mismatches_per_100kbp"] == 0.0

    # Chimeric contig spanning two distinct references is a misassembly, not a clean match
    chim = contig_f1_against_references(["ACGTACGTAA" + "TTTTGGGGCC"], refs)
    assert chim["misassemblies"] == 1.0
    assert chim["contig_precision"] == 0.0
    assert chim["contig_f1"] == 0.0

    # Single-base substitution yields non-zero mismatches_per_100kbp
    mm = contig_f1_against_references(["ACGTACGTAC", "TTTTGGGGCC"], refs)
    assert mm["misassemblies"] == 0.0
    assert mm["mismatches_per_100kbp"] == pytest.approx(5000.0)

    empty = contig_f1_against_references([], refs)
    assert empty == {
        "contig_precision": 0.0,
        "contig_recall": 0.0,
        "contig_f1": 0.0,
        "misassemblies": 0.0,
        "mismatches_per_100kbp": 0.0,
    }


def test_manifest_pins_metametro_seed_and_assembler_commands() -> None:
    mod = _load_module()
    manifest = mod.load_manifest(MANIFEST_PATH)

    env_text = (REPO_ROOT / "environment.yml").read_text(encoding="utf-8")
    env_sha = re.search(r"metaMetro\.git@([0-9a-f]{40})#egg=metametro", env_text)
    assert env_sha is not None
    assert manifest["metametro_commit"] == env_sha.group(1)
    assert isinstance(manifest["seed"], int)

    assemblers = manifest["assemblers"]
    assert set(assemblers.keys()) >= {"metaSPAdes", "MEGAHIT_k21", "metaFlye"}
    assert "spades.py" in assemblers["metaSPAdes"]["keep_command"]
    assert "megahit" in assemblers["MEGAHIT_k21"]["command"]
    assert "flye" in assemblers["metaFlye"]["command"]


def test_compare_assemblers_deterministic_and_honest() -> None:
    mod = _load_module()
    first = mod.run_comparison(MANIFEST_PATH)
    second = mod.run_comparison(MANIFEST_PATH)

    assert len(first["rows"]) == len(second["rows"]) >= 6
    by_method_1 = {r["method"]: r for r in first["rows"]}
    by_method_2 = {r["method"]: r for r in second["rows"]}

    for method in ("BubbleBlower greedy_search", "BubbleBlower kmer_divergence", "BubbleBlower colour_topology"):
        r1, r2 = by_method_1[method], by_method_2[method]
        assert r1["status"] == "ok"
        assert r1["amber_f1"] == r2["amber_f1"]
        assert r1["contig_f1"] == r2["contig_f1"]
        assert r1["n50"] == r2["n50"]
        assert r1["misassemblies"] == r2["misassemblies"]
        assert r1["mismatches_per_100kbp"] == r2["mismatches_per_100kbp"]
        assert r1["runtime_s"] >= 0.0

    table = mod.format_markdown_table(first)
    for col in ("bench", "AMBER F1", "contig F1", "misassemblies", "mismatches / 100 kbp", "N50", "runtime (s)"):
        assert col in table


def test_compare_assemblers_executes_manifest_command_when_run_external(tmp_path: Path) -> None:
    mod = _load_module()
    base_manifest = mod.load_manifest(MANIFEST_PATH)

    work_dir = tmp_path / "work"
    work_dir.mkdir()
    ref_seq = "A" * 600
    (work_dir / "references.fasta").write_text(f">ref1\n{ref_seq}\n", encoding="utf-8")

    stub_asm = tmp_path / "stub_asm.sh"
    stub_asm.write_text(
        f"#!/usr/bin/env bash\nset -e\nmkdir -p \"$1\"\ncat > \"$1/contigs.fasta\" <<'EOF'\n>c1\n{ref_seq}\nEOF\n",
        encoding="utf-8",
    )
    stub_asm.chmod(stub_asm.stat().st_mode | stat.S_IXUSR)

    stub_mm2 = tmp_path / "stub_minimap2.sh"
    stub_mm2.write_text(
        "#!/usr/bin/env bash\nprintf 'c1\t600\t0\t600\t+\tref1\t600\t0\t600\t598\t600\t60\tNM:i:2\n'\n",
        encoding="utf-8",
    )
    stub_mm2.chmod(stub_mm2.stat().st_mode | stat.S_IXUSR)

    test_manifest = {
        "metametro_version": base_manifest["metametro_version"],
        "metametro_commit": base_manifest["metametro_commit"],
        "seed": 42,
        "pinned_benches": base_manifest["pinned_benches"],
        "aligner": {"binary": str(stub_mm2)},
        "assemblers": {
            "stub_assembler": {
                "binary": str(stub_asm),
                "command": f"{stub_asm} {{out_dir}}",
            }
        },
    }
    manifest_file = tmp_path / "manifest.yaml"
    manifest_file.write_text(yaml.safe_dump(test_manifest), encoding="utf-8")

    report = mod.run_comparison(
        manifest_file,
        work_dir=work_dir,
        run_external=True,
        external_out_dir=tmp_path / "ext_out",
    )
    ext = next(r for r in report["rows"] if r["method"] == "stub assembler")
    assert ext["status"] == "ok"
    assert ext["contig_f1"] == pytest.approx(1.0)
    assert ext["misassemblies"] == 0.0
    assert ext["mismatches_per_100kbp"] == pytest.approx(100000.0 * 2 / 600)
    assert ext["n50"] == 600.0
    assert ext["runtime_s"] >= 0.0
