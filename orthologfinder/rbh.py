"""Reciprocal Best Hit analysis.

RBH is a heuristic for finding ortholog *candidates*. Gene duplication, gene loss,
incomplete assemblies and unequal evolutionary rates can all produce reciprocal best
hits between paralogs, or hide true orthologs.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass

from orthologfinder.config import RBHConfig, SearchConfig
from orthologfinder.models import Confidence, Hit, RBHResult, ReciprocalStatus
from orthologfinder.similarity import passes_thresholds


@dataclass(frozen=True)
class BestHits:
    """Best hit(s) of one query. ``hits`` holds more than one entry when scores tie."""

    hits: tuple[Hit, ...]
    margin: float | None  # best score outside the tie / best score; None without competitor

    @property
    def subjects(self) -> frozenset[str]:
        return frozenset(h.subject for h in self.hits)


def best_hits(hits: Iterable[Hit], tie_tolerance: float = 0.0) -> dict[str, BestHits]:
    """Find each query's best hit by bit score, keeping every tied subject."""
    grouped: dict[str, list[Hit]] = defaultdict(list)
    for hit in hits:
        grouped[hit.query].append(hit)
    result = {}
    for query, group in grouped.items():
        top = max(h.bitscore for h in group)
        tied = sorted(
            (h for h in group if h.bitscore >= top - tie_tolerance),
            key=lambda h: (-h.bitscore, h.subject),
        )
        rest = [h.bitscore for h in group if h.bitscore < top - tie_tolerance]
        result[query] = BestHits(tuple(tied), max(rest) / top if rest and top > 0 else None)
    return result


def find_rbh(
    species_a: str,
    species_b: str,
    forward_hits: Iterable[Hit],
    reverse_hits: Iterable[Hit],
    search: SearchConfig,
    config: RBHConfig,
) -> list[RBHResult]:
    """Compare A->B with B->A best hits.

    Best hits are determined *before* identity and coverage thresholds are applied;
    otherwise a rejected best hit would silently be replaced by the second best one. All
    best-hit relationships are returned, including those that are not reciprocal.
    """
    forward, reverse = list(forward_hits), list(reverse_hits)
    fwd = {(h.query, h.subject): h for h in forward}
    rev = {(h.subject, h.query): h for h in reverse}
    best_a = best_hits(forward, config.tie_tolerance_bits)
    best_b = best_hits(reverse, config.tie_tolerance_bits)
    pairs = {(a, b) for a, best in best_a.items() for b in best.subjects}
    pairs |= {(a, b) for b, best in best_b.items() for a in best.subjects}

    results = []
    for a, b in sorted(pairs):
        of_a, of_b = best_a.get(a), best_b.get(b)
        a_to_b = of_a is not None and b in of_a.subjects
        b_to_a = of_b is not None and a in of_b.subjects
        ties_a = len(of_a.hits) if of_a else 0
        ties_b = len(of_b.hits) if of_b else 0
        hit_f, hit_r = fwd.get((a, b)), rev.get((a, b))
        reasons: list[str] = []
        if a_to_b and b_to_a:
            if ties_a == 1 and ties_b == 1:
                status = ReciprocalStatus.RECIPROCAL_UNIQUE
            else:
                status = ReciprocalStatus.RECIPROCAL_TIED
                reasons.append(f"tied best hits (A side {ties_a}, B side {ties_b}); not resolved")
        else:
            other = hit_r if a_to_b else hit_f
            status = (
                ReciprocalStatus.NO_RETURN_HIT if other is None else ReciprocalStatus.NOT_RECIPROCAL
            )
            reasons.append(f"best hit of {species_a if a_to_b else species_b} sequence only")
        margins = [m.margin for m in (of_a, of_b) if m is not None and m.margin is not None]
        result = RBHResult(
            species_a,
            species_b,
            a,
            b,
            status,
            Confidence.NOT_RBH,
            False,
            hit_f,
            hit_r,
            ties_a,
            ties_b,
            max(margins) if margins else None,
            reasons,
        )
        available = [h for h in (hit_f, hit_r) if h is not None]
        result.passes_thresholds = all(passes_thresholds(h, search) for h in available)
        result.confidence = _confidence(result, config)
        results.append(result)
    return results


def _confidence(result: RBHResult, config: RBHConfig) -> Confidence:
    """Assign the category and append every criterion that prevented a higher one."""
    if not result.is_reciprocal or result.forward is None or result.reverse is None:
        return Confidence.NOT_RBH
    if not result.passes_thresholds:
        result.reasons.append("identity or coverage below the search thresholds")
        return Confidence.BELOW_THRESHOLD
    if result.status is ReciprocalStatus.RECIPROCAL_TIED:
        return Confidence.LOW
    hits = (result.forward, result.reverse)
    failed = []
    if min(h.pident for h in hits) < config.high_min_identity:
        failed.append(f"identity < {config.high_min_identity:g}%")
    if min(min(h.query_coverage, h.subject_coverage) for h in hits) < config.high_min_coverage:
        failed.append(f"coverage < {config.high_min_coverage:g}%")
    if max(h.evalue for h in hits) > config.high_max_evalue:
        failed.append(f"E-value > {config.high_max_evalue:g}")
    if result.margin is not None and result.margin > config.high_max_margin:
        failed.append(f"close competitor (second/best bit score {result.margin:.2f})")
    result.reasons.extend(failed)
    return Confidence.MODERATE if failed else Confidence.HIGH
