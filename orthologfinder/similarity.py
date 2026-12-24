"""Similarity search interface, HSP summarising and a built-in exact aligner.

Any object with ``name``, ``version`` and ``search`` as described by
:class:`SimilarityBackend` can be used by the pipeline.
"""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Iterable, Mapping
from typing import Any, Protocol

import numpy as np
from Bio import __version__ as biopython_version
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import reverse_complement

from orthologfinder.config import SearchConfig
from orthologfinder.errors import InputError
from orthologfinder.models import HSP, Hit, MoleculeType, SequenceRecord


class SimilarityBackend(Protocol):
    """Anything that can search a set of queries against a set of subjects."""

    name: str
    version: str

    def search(
        self, queries: list[SequenceRecord], subjects: list[SequenceRecord], label: str = "search"
    ) -> list[HSP]:
        """Return all HSPs that satisfy the E-value cut-off."""
        ...


def interval_union(intervals: Iterable[tuple[int, int]]) -> int:
    """Number of positions covered by 1-based inclusive intervals (either orientation)."""
    covered = 0
    last = 0
    for start, end in sorted((min(i), max(i)) for i in intervals):
        start = max(start, last + 1)
        if end >= start:
            covered += end - start + 1
            last = end
    return covered


def summarize_hsps(hsps: Iterable[HSP], lengths: Mapping[str, int]) -> list[Hit]:
    """Combine the HSPs of each query-subject pair into one :class:`Hit`.

    Coverage is ``100 * |union of aligned intervals| / full sequence length``, separately
    for query and subject. It is not alignment length / sequence length: the alignment
    length includes gap columns, and overlapping HSPs would be counted twice. For
    nucleotide searches only HSPs on the strand of the best HSP are combined.
    """
    grouped: dict[tuple[str, str], list[HSP]] = defaultdict(list)
    for hsp in hsps:
        grouped[hsp.query, hsp.subject].append(hsp)
    hits = []
    for (query, subject), group in grouped.items():
        try:
            qlen, slen = lengths[query], lengths[subject]
        except KeyError as exc:
            raise InputError(f"search result names an unknown sequence: {exc.args[0]}") from exc
        best = max(group, key=lambda h: (h.bitscore, -h.evalue))
        strand = _strand(best)
        used = [h for h in group if _strand(h) == strand]
        total = sum(h.length for h in used)
        hits.append(
            Hit(
                query=query,
                subject=subject,
                pident=sum(h.pident * h.length for h in used) / total,
                alignment_length=total,
                mismatch=sum(h.mismatch for h in used),
                gapopen=sum(h.gapopen for h in used),
                qstart=best.qstart,
                qend=best.qend,
                sstart=best.sstart,
                send=best.send,
                evalue=best.evalue,
                bitscore=best.bitscore,
                query_length=qlen,
                subject_length=slen,
                query_coverage=100 * interval_union((h.qstart, h.qend) for h in used) / qlen,
                subject_coverage=100 * interval_union((h.sstart, h.send) for h in used) / slen,
                n_hsps=len(used),
            )
        )
    return sorted(hits, key=lambda h: (h.query, -h.bitscore, h.evalue, h.subject))


def _strand(hsp: HSP) -> bool:
    return (hsp.qend >= hsp.qstart) == (hsp.send >= hsp.sstart)


def passes_thresholds(hit: Hit, config: SearchConfig) -> bool:
    """Apply the configured E-value, identity and (both) coverage thresholds."""
    return (
        hit.evalue <= config.evalue
        and hit.pident >= config.min_identity
        and hit.query_coverage >= config.min_query_coverage
        and hit.subject_coverage >= config.min_subject_coverage
    )


class BuiltinBackend:
    """Exact Smith-Waterman search through Biopython, for small data sets without BLAST+.

    Bit scores use the gapped Karlin-Altschul parameters that BLAST+ prints for the same
    scoring systems. ``E = m * n * 2**-bits`` uses full sequence and database lengths,
    without BLAST's edge-effect and composition corrections, so E-values are approximate
    and differ from those of BLAST+. One alignment is reported per sequence pair.
    """

    name = "builtin Smith-Waterman (Biopython PairwiseAligner)"
    version = str(biopython_version)
    MAX_CELLS = 20_000_000_000  # dynamic programming cells per search, minutes of work

    def __init__(self, molecule: MoleculeType, config: SearchConfig) -> None:
        self.config = config
        self.nucleotide = molecule.is_nucleotide
        self.aligner: Any = PairwiseAligner(mode="local")
        if self.nucleotide:
            self.aligner.substitution_matrix = _nucleotide_matrix(2, -3)
            self.aligner.open_gap_score, self.aligner.extend_gap_score = -7, -2
            self.lam, self.k = 0.625, 0.410
        else:
            self.aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
            self.aligner.open_gap_score, self.aligner.extend_gap_score = -12, -1
            self.lam, self.k = 0.267, 0.041

    def bitscore(self, raw: float) -> float:
        return (self.lam * raw - math.log(self.k)) / math.log(2)

    def _prepare(self, sequence: str) -> str:
        return sequence if self.nucleotide else sequence.translate(str.maketrans("UOJ", "XXX"))

    def search(
        self, queries: list[SequenceRecord], subjects: list[SequenceRecord], label: str = "search"
    ) -> list[HSP]:
        cells = sum(map(len, queries)) * sum(map(len, subjects)) * (2 if self.nucleotide else 1)
        if cells > self.MAX_CELLS:
            raise InputError(
                "the data set is too large for the builtin engine "
                f"({cells:.1e} alignment cells, limit {self.MAX_CELLS:.0e}); "
                "install BLAST+ and use --engine blast"
            )
        database_size = sum(len(s) for s in subjects)
        hsps = []
        for query in queries:
            q = self._prepare(query.sequence)
            found = []
            for subject in subjects:
                s = self._prepare(subject.sequence)
                strands = [(s, False)]
                if self.nucleotide:
                    strands.append((str(reverse_complement(s)), True))
                score, target, minus = max(
                    ((self.aligner.score(q, t), t, m) for t, m in strands), key=lambda x: x[0]
                )
                bits = self.bitscore(score)
                evalue = len(q) * database_size * 2.0**-bits
                if score > 0 and evalue <= self.config.evalue:
                    found.append(self._hsp(query.key, subject.key, q, target, minus, evalue, bits))
            found.sort(key=lambda h: (-h.bitscore, h.subject))
            hsps.extend(found[: self.config.max_target_seqs])
        return hsps

    def _hsp(
        self, query: str, subject: str, q: str, s: str, minus: bool, evalue: float, bits: float
    ) -> HSP:
        blocks = np.asarray(self.aligner.align(q, s)[0].coordinates)
        matches = mismatches = gaps = gap_opens = 0
        for i in range(blocks.shape[1] - 1):
            (q0, q1), (s0, s1) = blocks[0, i : i + 2], blocks[1, i : i + 2]
            if q1 > q0 and s1 > s0:
                same = sum(a == b for a, b in zip(q[q0:q1], s[s0:s1], strict=True))
                matches += same
                mismatches += int(q1 - q0) - same
            else:
                gaps += int(max(q1 - q0, s1 - s0))
                gap_opens += 1
        length = matches + mismatches + gaps
        sstart, send = int(blocks[1, 0]) + 1, int(blocks[1, -1])
        if minus:
            sstart, send = len(s) - sstart + 1, len(s) - send + 1
        return HSP(
            query,
            subject,
            100 * matches / length,
            length,
            mismatches,
            gap_opens,
            int(blocks[0, 0]) + 1,
            int(blocks[0, -1]),
            sstart,
            send,
            evalue,
            round(bits, 1),
        )


def _nucleotide_matrix(match: float, mismatch: float) -> Any:
    """Match/mismatch matrix over IUPAC codes; ambiguity codes never count as a match."""
    letters = "ACGTRYSWKMBDHVN"
    matrix = substitution_matrices.Array(letters, dims=2)
    for a in letters:
        for b in letters:
            matrix[a, b] = match if a == b and a in "ACGT" else mismatch
    return matrix
