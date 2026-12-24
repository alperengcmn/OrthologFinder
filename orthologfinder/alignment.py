"""Multiple sequence alignment through MAFFT, with validation of its output."""

from __future__ import annotations

import tempfile
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from orthologfinder.errors import InputError, ToolExecutionError
from orthologfinder.models import MoleculeType, SequenceRecord
from orthologfinder.parser import parse_fasta, write_fasta
from orthologfinder.utils import require_tool, run_tool

GAP = "-"
STRATEGIES: dict[str, list[str]] = {
    "auto": ["--auto"],
    "linsi": ["--localpair", "--maxiterate", "1000"],
    "ginsi": ["--globalpair", "--maxiterate", "1000"],
    "einsi": ["--genafpair", "--ep", "0", "--maxiterate", "1000"],
}


@dataclass(frozen=True)
class Alignment:
    """Aligned sequences of equal length; gaps are ``-``."""

    ids: tuple[str, ...]
    rows: tuple[str, ...]

    def __post_init__(self) -> None:
        if not self.ids or len(self.ids) != len(self.rows):
            raise InputError("an alignment needs one identifier per sequence")
        if len(set(self.ids)) != len(self.ids):
            raise InputError("alignment identifiers are not unique")
        if len({len(r) for r in self.rows}) != 1:
            raise InputError("aligned sequences differ in length")
        if not self.rows[0]:
            raise InputError("the alignment has no columns")

    @property
    def length(self) -> int:
        return len(self.rows[0])

    @property
    def matrix(self) -> np.ndarray:
        """Sequences x columns array of single characters."""
        return np.array([list(r) for r in self.rows], dtype="U1")

    def subset(self, ids: Sequence[str]) -> Alignment:
        """Selected rows without the columns that become all-gap."""
        matrix = self.matrix[[self.ids.index(i) for i in ids]]
        matrix = matrix[:, (matrix != GAP).any(axis=0)]
        return Alignment(tuple(ids), tuple("".join(row) for row in matrix))

    def relabel(self, names: dict[str, str]) -> Alignment:
        return Alignment(tuple(names[i] for i in self.ids), self.rows)

    def to_fasta(self) -> str:
        lines = []
        for name, row in zip(self.ids, self.rows, strict=True):
            lines.append(f">{name}")
            lines.extend(row[i : i + 70] for i in range(0, len(row), 70))
        return "\n".join(lines) + "\n"


def read_alignment(path: Path) -> Alignment:
    """Read an aligned FASTA file; ``.`` is accepted as a gap character."""
    records = parse_fasta(path)
    return Alignment(
        tuple(r.original_id for r in records),
        tuple(r.sequence.upper().replace(".", GAP) for r in records),
    )


def validate_alignment(alignment: Alignment, records: Sequence[SequenceRecord]) -> None:
    """Confirm that ungapped rows equal the input sequences, so nothing was lost or changed."""
    expected = {r.key: r.sequence.upper() for r in records}
    if set(alignment.ids) != set(expected):
        raise ToolExecutionError("alignment and input contain different sequence identifiers")
    for name, row in zip(alignment.ids, alignment.rows, strict=True):
        if row.replace(GAP, "") != expected[name]:
            raise ToolExecutionError(f"alignment changed the residues of sequence {name}")


def run_mafft(
    records: Sequence[SequenceRecord],
    molecule: MoleculeType,
    strategy: str = "auto",
    threads: int = 1,
) -> Alignment:
    """Align at least two sequences with MAFFT.

    Raises :class:`~orthologfinder.errors.ToolNotFoundError` when MAFFT is missing; there
    is no substitute alignment. ``--threadit 0`` keeps multi-threaded runs reproducible.
    """
    if len(records) < 2:
        raise InputError("a multiple sequence alignment needs at least two sequences")
    executable = require_tool(["mafft"], "MAFFT")
    kind = ["--nuc"] if molecule.is_nucleotide else ["--amino", "--anysymbol"]
    with tempfile.TemporaryDirectory(prefix="orthologfinder_") as tmp:
        source, output = Path(tmp) / "input.fasta", Path(tmp) / "aligned.fasta"
        write_fasta(list(records), source, use_keys=True)
        result = run_tool(
            [
                executable,
                *STRATEGIES[strategy],
                *kind,
                "--quiet",
                "--thread",
                str(threads),
                "--threadit",
                "0",
                str(source),
            ],
            "MAFFT",
        )
        if not result.stdout.strip():
            raise ToolExecutionError("MAFFT returned no alignment")
        output.write_text(result.stdout, encoding="utf-8")
        try:
            alignment = read_alignment(output)
        except InputError as exc:
            raise ToolExecutionError(f"MAFFT output is not a valid alignment: {exc}") from exc
    validate_alignment(alignment, records)
    return alignment
