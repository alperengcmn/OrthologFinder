"""Data structures shared by the analysis modules."""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import StrEnum

SCHEMA_VERSION = 1  # layout of results.json


class MoleculeType(StrEnum):
    DNA = "dna"
    RNA = "rna"
    PROTEIN = "protein"

    @property
    def is_nucleotide(self) -> bool:
        return self is not MoleculeType.PROTEIN


@dataclass
class SequenceRecord:
    """One input sequence.

    ``original_sequence`` and ``original_id`` are never modified. ``sequence`` is the
    normalised copy used for computation, and ``key`` is an internal identifier that is
    safe to hand to external programs.
    """

    key: str
    original_id: str
    description: str
    sequence: str
    original_sequence: str
    source_file: str
    species: str = ""
    species_source: str = ""
    gene_id: str = ""

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class HSP:
    """One local alignment (high-scoring segment pair), 1-based inclusive coordinates.

    For minus-strand nucleotide matches ``sstart > send`` as in BLAST tabular output.
    """

    query: str
    subject: str
    pident: float
    length: int
    mismatch: int
    gapopen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float


@dataclass(frozen=True)
class Hit:
    """All HSPs between one query and one subject, summarised.

    ``evalue`` and ``bitscore`` come from the best-scoring HSP. ``pident`` is weighted by
    HSP alignment length. Coverages (0-100) use the union of aligned intervals.
    """

    query: str
    subject: str
    pident: float
    alignment_length: int
    mismatch: int
    gapopen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    query_length: int
    subject_length: int
    query_coverage: float
    subject_coverage: float
    n_hsps: int = 1


class ReciprocalStatus(StrEnum):
    """Outcome of comparing the best hits of both search directions."""

    RECIPROCAL_UNIQUE = "reciprocal_unique"
    RECIPROCAL_TIED = "reciprocal_tied"
    NOT_RECIPROCAL = "not_reciprocal"
    NO_RETURN_HIT = "no_return_hit"


class Confidence(StrEnum):
    """Confidence in the *RBH call*. This is not a probability of orthology."""

    HIGH = "high"
    MODERATE = "moderate"
    LOW = "low"
    BELOW_THRESHOLD = "below_threshold"
    NOT_RBH = "not_rbh"


@dataclass
class RBHResult:
    """A best-hit relationship between a sequence of species A and one of species B."""

    species_a: str
    species_b: str
    seq_a: str
    seq_b: str
    status: ReciprocalStatus
    confidence: Confidence
    passes_thresholds: bool
    forward: Hit | None
    reverse: Hit | None
    n_ties_a: int = 1
    n_ties_b: int = 1
    margin: float | None = None
    reasons: list[str] = field(default_factory=list)

    @property
    def is_reciprocal(self) -> bool:
        return self.status in (
            ReciprocalStatus.RECIPROCAL_UNIQUE,
            ReciprocalStatus.RECIPROCAL_TIED,
        )


class Relationship(StrEnum):
    ONE_TO_ONE = "one-to-one"
    ONE_TO_MANY = "one-to-many"
    MANY_TO_ONE = "many-to-one"
    MANY_TO_MANY = "many-to-many"


@dataclass
class Candidate:
    """One cross-species ortholog (or co-ortholog) candidate pair and its evidence."""

    candidate_id: str
    group_id: str
    species_a: str
    species_b: str
    seq_a: str
    seq_b: str
    relationship: Relationship
    role: str  # "seed_rbh" or "co_ortholog"
    status: ReciprocalStatus | None
    confidence: Confidence
    forward: Hit | None
    reverse: Hit | None
    inparalogs_assessed: bool
    alignment_quality: float | None = None
    phylogeny_status: str = "not_assessed"
    phylogeny_note: str = ""
    phylogeny_support: float | None = None
    synteny_status: str = "not_assessed"
    synteny_score: float | None = None
    synteny_note: str = ""
    components: dict[str, float | None] = field(default_factory=dict)
    composite_score: float | None = None
    evidence_completeness: float | None = None
    score_band: str = ""
    evidence_level: str = ""
    evidence_summary: str = ""


@dataclass
class ParalogCandidate:
    """A within-species homologous pair."""

    species: str
    seq_a: str
    seq_b: str
    pident: float
    coverage_a: float
    coverage_b: float
    evalue: float
    bitscore: float
    category: str
    relative_to: list[str] = field(default_factory=list)
