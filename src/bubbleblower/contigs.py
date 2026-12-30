"""Walk a resolved graph into contig sequences.

A contig is a path whose internal oriented unitigs have in-degree 1 and
out-degree 1. Link orientation selects the strand. Overlap stored on the
outgoing link is consumed. A missing overlap is an error.
"""

from __future__ import annotations

from pathlib import Path

from bubbleblower.graph import AssemblyGraph
from bubbleblower.structure import contig_walks

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _oriented(sequence: str, orientation: str) -> str:
    if orientation == "+":
        return sequence
    if orientation == "-":
        return sequence.translate(_RC)[::-1]
    raise ValueError(f"orientation must be + or -, got {orientation}")


def contig_sequences(graph: AssemblyGraph) -> list[tuple[str, str]]:
    """Return ``(contig_id, sequence)`` in stable order."""
    sequences = {unitig.unitig_id: unitig.sequence for unitig in graph.cdbg.unitigs}
    records = []
    for walk in contig_walks(graph):
        pieces = [_oriented(sequences[uid], strand) for uid, strand in walk.nodes]
        for i, overlap in enumerate(walk.overlaps):
            if overlap is None:
                raise ValueError(f"join after {walk.nodes[i][0]} has no overlap; refusing to invent a join")
            if not 0 <= overlap <= min(len(pieces[i]), len(pieces[(i + 1) % len(pieces)])):
                raise ValueError(f"overlap after {walk.nodes[i][0]} is outside the incident sequences")
        # For circles consume the closing overlap once at the beginning.
        sequence = "".join(piece[walk.overlaps[i - 1]:] if i or walk.circular else piece
                           for i, piece in enumerate(pieces))
        if not sequence:
            raise ValueError("contig has no sequence left after consuming overlaps")
        records.append((f"contig_{len(records) + 1:05d}", sequence))
    return records


def write_fasta(records: list[tuple[str, str]], path: str | Path) -> None:
    """Write contig records as FASTA."""
    lines = []
    for name, sequence in records:
        lines.append(f">{name}")
        lines.append(sequence)
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
