"""Normalisation. Originals are preserved and every kind of change is logged."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict, dataclass

from orthologfinder.models import MoleculeType, SequenceRecord


@dataclass(frozen=True)
class NormalizationStep:
    sequence_id: str
    source_file: str
    operation: str
    detail: str

    def to_dict(self) -> dict[str, str]:
        return asdict(self)


def normalize_records(
    records: list[SequenceRecord], molecule: MoleculeType
) -> list[NormalizationStep]:
    """Normalise ``record.sequence`` in place and return the log.

    * lower-case (soft-masked) residues become upper case
    * one terminal ``*`` is removed from proteins
    * U becomes T in RNA, because BLAST nucleotide databases use the DNA alphabet
    """
    log: list[NormalizationStep] = []

    def add(record: SequenceRecord, operation: str, detail: str) -> None:
        log.append(NormalizationStep(record.original_id, record.source_file, operation, detail))

    for record in records:
        sequence = record.sequence
        lower = sum(c.islower() for c in sequence)
        if lower:
            sequence = sequence.upper()
            add(record, "uppercase", f"{lower} lower-case residues converted")
        if molecule is MoleculeType.PROTEIN and sequence.endswith("*"):
            sequence = sequence[:-1]
            add(record, "strip_terminal_stop", "terminal '*' removed")
        if molecule is MoleculeType.RNA and "U" in sequence:
            add(record, "rna_to_dna", f"{sequence.count('U')} U converted to T for searching")
            sequence = sequence.replace("U", "T")
        record.sequence = sequence
    return log


def select_longest_isoforms(
    records: list[SequenceRecord],
) -> tuple[list[SequenceRecord], list[NormalizationStep]]:
    """Keep the longest sequence of each (species, gene_id); ties keep the first in input order.

    Records without a gene_id are always kept.
    """
    groups: dict[tuple[str, str], list[SequenceRecord]] = defaultdict(list)
    for record in records:
        if record.gene_id:
            groups[record.species, record.gene_id].append(record)
    dropped: dict[str, SequenceRecord] = {}
    for group in groups.values():
        kept = max(group, key=len)
        dropped.update({r.key: kept for r in group if r is not kept})
    log = [
        NormalizationStep(
            r.original_id,
            r.source_file,
            "isoform_removed",
            f"gene {r.gene_id}: longest isoform {dropped[r.key].original_id} kept",
        )
        for r in records
        if r.key in dropped
    ]
    return [r for r in records if r.key not in dropped], log
