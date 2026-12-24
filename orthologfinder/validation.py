"""Sequence validation against IUPAC alphabets, and molecule type detection."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from typing import Any

from orthologfinder.models import MoleculeType, SequenceRecord

AMBIGUOUS_NUCLEOTIDES = frozenset("RYSWKMBDHVN")
AMBIGUOUS_AMINO_ACIDS = frozenset("BJZX")
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
# U (selenocysteine) and O (pyrrolysine) are real residues, not ambiguity codes.
ALPHABETS: dict[MoleculeType, frozenset[str]] = {
    MoleculeType.DNA: frozenset("ACGT") | AMBIGUOUS_NUCLEOTIDES,
    MoleculeType.RNA: frozenset("ACGU") | AMBIGUOUS_NUCLEOTIDES,
    MoleculeType.PROTEIN: STANDARD_AMINO_ACIDS | AMBIGUOUS_AMINO_ACIDS | frozenset("UO"),
}


@dataclass(frozen=True)
class Issue:
    severity: str  # "error", "warning" or "info"
    code: str
    message: str
    sequence_id: str = ""
    source_file: str = ""
    key: str = ""

    def __str__(self) -> str:
        where = " ".join(p for p in (self.source_file, self.sequence_id) if p)
        return f"[{self.severity}] {where + ': ' if where else ''}{self.message}"


@dataclass
class ValidationReport:
    molecule: MoleculeType
    n_records: int
    issues: list[Issue] = field(default_factory=list)

    @property
    def errors(self) -> list[Issue]:
        return [i for i in self.issues if i.severity == "error"]

    @property
    def is_valid(self) -> bool:
        return not self.errors

    @property
    def invalid_keys(self) -> set[str]:
        return {i.key for i in self.errors if i.key}

    def to_dict(self) -> dict[str, Any]:
        return {
            "molecule": self.molecule.value,
            "n_records": self.n_records,
            "is_valid": self.is_valid,
            "n_errors": len(self.errors),
            "n_warnings": sum(i.severity == "warning" for i in self.issues),
            "issues": [asdict(i) for i in self.issues],
        }


def ambiguous_codes(molecule: MoleculeType) -> frozenset[str]:
    return AMBIGUOUS_NUCLEOTIDES if molecule.is_nucleotide else AMBIGUOUS_AMINO_ACIDS


def detect_molecule(records: list[SequenceRecord]) -> MoleculeType:
    """Infer the molecule type of a data set.

    A record looks like nucleotide when at least 90 % of its letters are A, C, G, T, U
    or N. The majority of records decides; RNA is reported when U occurs without T.
    """
    votes = 0
    has_t = has_u = False
    considered = 0
    for record in records:
        counts = Counter(record.sequence.upper())
        total = sum(counts.values())
        if not total:
            continue
        considered += 1
        if sum(counts[c] for c in "ACGTUN") / total >= 0.9:
            votes += 1
            has_t = has_t or counts["T"] > 0
            has_u = has_u or counts["U"] > 0
    if considered and votes * 2 > considered:
        return MoleculeType.RNA if has_u and not has_t else MoleculeType.DNA
    return MoleculeType.PROTEIN


def validate_record(record: SequenceRecord, molecule: MoleculeType) -> list[Issue]:
    """Check a single record; it is never modified."""

    def issue(severity: str, code: str, message: str) -> Issue:
        return Issue(severity, code, message, record.original_id, record.source_file, record.key)

    sequence = record.sequence.upper()
    if molecule is MoleculeType.PROTEIN:
        sequence = sequence.removesuffix("*")
    if not sequence:
        return [issue("error", "empty_sequence", "sequence is empty")]
    issues: list[Issue] = []
    invalid = {c: n for c, n in Counter(sequence).items() if c not in ALPHABETS[molecule]}
    if invalid:
        first = next(i for i, c in enumerate(sequence, start=1) if c in invalid)
        listing = ", ".join(f"{c!r} x{n}" for c, n in sorted(invalid.items()))
        hint = ""
        if "*" in invalid:
            hint = "; '*' inside a protein is an internal stop codon"
        elif "-" in invalid:
            hint = "; input sequences must not be aligned (gap characters found)"
        issues.append(
            issue(
                "error",
                "invalid_characters",
                f"invalid {molecule.value} characters ({listing}), first at position {first}{hint}",
            )
        )
    n_ambiguous = sum(sequence.count(c) for c in ambiguous_codes(molecule))
    if n_ambiguous:
        percent = 100 * n_ambiguous / len(sequence)
        issues.append(
            issue(
                "warning",
                "ambiguous_residues",
                f"{n_ambiguous} ambiguous residues ({percent:.1f}%)",
            )
        )
    return issues


def validate_records(
    records: list[SequenceRecord], molecule: MoleculeType | None = None
) -> ValidationReport:
    """Validate a data set, including identifiers and duplicated sequences.

    Identifiers must be unique within a species (or within a file while species are
    still unknown). The same identifier in two species is allowed but reported.
    """
    detected = molecule or detect_molecule(records)
    report = ValidationReport(detected, len(records))
    if molecule is None:
        report.issues.append(
            Issue("info", "molecule_detected", f"molecule type detected as {detected.value}")
        )
    by_id: dict[tuple[str, str], list[SequenceRecord]] = defaultdict(list)
    by_sequence: dict[tuple[str, str], list[SequenceRecord]] = defaultdict(list)
    species_of_id: dict[str, set[str]] = defaultdict(set)
    for record in records:
        report.issues.extend(validate_record(record, detected))
        scope = record.species or record.source_file
        by_id[scope, record.original_id].append(record)
        species_of_id[record.original_id].add(scope)
        if record.sequence:
            by_sequence[scope, record.sequence.upper()].append(record)
    for (scope, identifier), group in by_id.items():
        for record in group[1:]:
            report.issues.append(
                Issue(
                    "error",
                    "duplicate_id",
                    f"identifier occurs {len(group)} times in {scope}",
                    identifier,
                    record.source_file,
                    record.key,
                )
            )
    for identifier, scopes in species_of_id.items():
        if len(scopes) > 1:
            report.issues.append(
                Issue(
                    "warning",
                    "shared_id",
                    f"identifier is used in several species: {', '.join(sorted(scopes))}",
                    identifier,
                )
            )
    for (scope, _), group in by_sequence.items():
        if len(group) > 1:
            ids = ", ".join(r.original_id for r in group)
            report.issues.append(
                Issue(
                    "warning",
                    "duplicate_sequence",
                    f"identical sequences in {scope}: {ids} (these produce tied best hits)",
                    group[0].original_id,
                    group[0].source_file,
                    "",
                )
            )
    return report
