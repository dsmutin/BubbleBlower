"""Assembly metrics from minimap2 alignments and reference-contig comparisons.

A misassembly is a contig whose alignments of at least ``min_align`` bases
hit more than one reference. Genome fraction is the share of reference bases
covered by those alignments. Mismatches per 100 kbp use the ``NM`` tag.
``contig_f1`` is the harmonic mean of contig precision and contig recall.
"""

from __future__ import annotations

import subprocess
import time
from pathlib import Path

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(sequence: str) -> str:
    return sequence.translate(_RC_TABLE)[::-1]


def contig_f1(precision: float, recall: float) -> float:
    """Harmonic mean of contig precision and contig recall in ``[0, 1]``."""
    if not (0.0 <= precision <= 1.0) or not (0.0 <= recall <= 1.0):
        raise ValueError(f"precision and recall must be in [0, 1], got ({precision}, {recall})")
    if precision + recall <= 0.0:
        return 0.0
    return 2.0 * precision * recall / (precision + recall)


def _best_ungapped_mismatches(query: str, target: str) -> tuple[int, int]:
    """Return ``(min_mismatches, aligned_len)`` for the best ungapped window."""
    short, long_ = (query, target) if len(query) <= len(target) else (target, query)
    w = len(short)
    best = w
    for start in range(len(long_) - w + 1):
        sub = long_[start : start + w]
        mm = sum(a != b for a, b in zip(short, sub))
        if mm < best:
            best = mm
            if best == 0:
                break
    return best, w


def contig_f1_against_references(
    contigs: list[str],
    references: list[str],
    *,
    min_len: int = 1,
    max_mismatch_rate: float = 0.25,
) -> dict[str, float]:
    """Offline contig precision, recall, F1, misassemblies, and mismatches/100kbp.

    A contig cleanly matches a reference when its sequence (or reverse complement)
    matches exactly one distinct canonical reference by substring containment.
    A contig containing more than one distinct canonical reference is counted as a
    misassembly and excluded from clean precision (matching ``quast_like``).
    Unmatched contigs are scored for ungapped base mismatches against the closest
    reference when mismatch rate is at most ``max_mismatch_rate``.
    """
    kept_contigs = [seq.upper() for seq in contigs if len(seq) >= min_len]
    kept_refs = [seq.upper() for seq in references if len(seq) >= min_len]
    if not kept_contigs or not kept_refs:
        return {
            "contig_precision": 0.0,
            "contig_recall": 0.0,
            "contig_f1": 0.0,
            "misassemblies": 0.0,
            "mismatches_per_100kbp": 0.0,
        }

    ref_rc = [_revcomp(ref) for ref in kept_refs]
    ref_canon = [min(r, rc) for r, rc in zip(kept_refs, ref_rc)]
    clean_contigs = 0
    misassemblies = 0
    matched_refs: set[int] = set()
    aligned_bases = 0
    mismatch_bases = 0

    for contig in kept_contigs:
        contained_canons: set[str] = set()
        hit_indices: list[int] = []
        any_c_in_r = False
        for idx, (ref, r_rc, canon) in enumerate(zip(kept_refs, ref_rc, ref_canon)):
            c_in_r = contig in ref or contig in r_rc
            r_in_c = ref in contig or r_rc in contig
            if c_in_r:
                any_c_in_r = True
            if c_in_r or r_in_c:
                hit_indices.append(idx)
            if r_in_c and not c_in_r:
                contained_canons.add(canon)
        if not any_c_in_r and len(contained_canons) > 1:
            misassemblies += 1
            aligned_bases += len(contig)
        elif hit_indices:
            clean_contigs += 1
            matched_refs.update(hit_indices)
            aligned_bases += len(contig)
        else:
            best_mm: int | None = None
            best_len = 0
            for ref, r_rc in zip(kept_refs, ref_rc):
                for strand in (ref, r_rc):
                    mm, aln = _best_ungapped_mismatches(contig, strand)
                    if best_mm is None or mm < best_mm:
                        best_mm = mm
                        best_len = aln
            if best_mm is not None and best_len > 0 and (best_mm / best_len) <= max_mismatch_rate:
                aligned_bases += best_len
                mismatch_bases += best_mm

    precision = clean_contigs / len(kept_contigs)
    recall = len(matched_refs) / len(kept_refs)
    return {
        "contig_precision": precision,
        "contig_recall": recall,
        "contig_f1": contig_f1(precision, recall),
        "misassemblies": float(misassemblies),
        "mismatches_per_100kbp": (100000.0 * mismatch_bases / aligned_bases) if aligned_bases else 0.0,
    }


def n50(lengths: list[int]) -> int:
    """Contig N50. Empty input returns 0."""
    if not lengths:
        return 0
    ordered = sorted(lengths, reverse=True)
    half = sum(ordered) / 2.0
    acc = 0
    for length in ordered:
        acc += length
        if acc >= half:
            return length
    return ordered[-1]


def fasta_lengths(path: str | Path) -> list[int]:
    """Sequence lengths in a FASTA file."""
    lengths: list[int] = []
    current = 0
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if current:
                lengths.append(current)
            current = 0
        else:
            current += len(line.strip())
    if current:
        lengths.append(current)
    return lengths


def _reference_lengths(reference_fasta: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    name = ""
    current = 0
    for line in reference_fasta.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name:
                lengths[name] = current
            name = line[1:].split()[0]
            current = 0
        else:
            current += len(line.strip())
    if name:
        lengths[name] = current
    return lengths


def _covered_length(spans: list[tuple[int, int]]) -> int:
    if not spans:
        return 0
    ordered = sorted(spans)
    total = 0
    start, end = ordered[0]
    for left, right in ordered[1:]:
        if left <= end:
            end = max(end, right)
        else:
            total += end - start
            start, end = left, right
    return total + end - start


def quast_like(
    assembly: str | Path,
    references: str | Path,
    *,
    minimap2: str = "minimap2",
    min_align: int = 500,
) -> dict[str, float]:
    """Score one assembly against a multi-FASTA reference.

    ``minimap2`` is the executable. The function raises if the aligner fails.
    """
    started = time.perf_counter()
    assembly = Path(assembly)
    references = Path(references)
    lengths = fasta_lengths(assembly)
    ref_lengths = _reference_lengths(references)
    proc = subprocess.run(
        [minimap2, "-x", "asm5", "-c", "--secondary=no", str(references), str(assembly)],
        check=False,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip() or "minimap2 failed")
    intervals: dict[str, list[tuple[int, int]]] = {name: [] for name in ref_lengths}
    by_query: dict[str, set[str]] = {}
    mismatch = 0
    aligned = 0
    for line in proc.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 12:
            continue
        query, ref = fields[0], fields[5]
        qstart, qend = int(fields[2]), int(fields[3])
        rstart, rend = sorted((int(fields[7]), int(fields[8])))
        span = rend - rstart
        if span < min_align or qend - qstart < min_align:
            continue
        if ref not in intervals:
            continue
        by_query.setdefault(query, set()).add(ref)
        aligned += span
        intervals[ref].append((rstart, rend))
        for tag in fields[12:]:
            if tag.startswith("NM:i:"):
                mismatch += int(tag.split(":")[-1])
    ref_total = sum(ref_lengths.values())
    covered_bases = sum(_covered_length(spans) for spans in intervals.values())
    genome_fraction = covered_bases / ref_total if ref_total else 0.0
    misassemblies = sum(1 for refs in by_query.values() if len(refs) > 1)
    clean_aligned = sum(1 for refs in by_query.values() if len(refs) == 1)
    precision = (clean_aligned / len(lengths)) if lengths else 0.0
    return {
        "n50": float(n50(lengths)),
        "n_contigs": float(len(lengths)),
        "total_length": float(sum(lengths)),
        "genome_fraction": genome_fraction,
        "contig_precision": precision,
        "contig_f1": contig_f1(precision, genome_fraction),
        "misassemblies": float(misassemblies),
        "mismatches_per_100kbp": (100000.0 * mismatch / aligned) if aligned else 0.0,
        "duplication": (aligned / ref_total) if ref_total else 0.0,
        "runtime_s": time.perf_counter() - started,
    }
