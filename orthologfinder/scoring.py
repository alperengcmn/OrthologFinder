"""Transparent evidence scoring.

Each component maps a raw measurement to [0, 1]; the composite is a weighted mean over the
evidence that exists. The weights are configurable conventions, not biological constants,
and the composite is not a probability of orthology.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from orthologfinder.config import COMPONENTS, ScoringConfig
from orthologfinder.models import Candidate, ReciprocalStatus
from orthologfinder.phylogeny import DUPLICATION, SPECIATION
from orthologfinder.synteny import NOT_CONSERVED, SUPPORTED

RECIPROCITY = {
    ReciprocalStatus.RECIPROCAL_UNIQUE: 1.0,
    ReciprocalStatus.RECIPROCAL_TIED: 0.5,
}


def evalue_component(evalue: float, cap: float) -> float:
    """``min(1, max(0, -log10(E) / cap))``; an E-value reported as 0 gives 1."""
    if evalue <= 0:
        return 1.0
    return min(1.0, max(0.0, -math.log10(evalue) / cap))


def components(candidate: Candidate, config: ScoringConfig) -> dict[str, float | None]:
    """Component values; None marks missing evidence, which is never replaced by a guess."""
    hits = [h for h in (candidate.forward, candidate.reverse) if h is not None]
    coverage_a = [h.query_coverage if h is candidate.forward else h.subject_coverage for h in hits]
    coverage_b = [h.subject_coverage if h is candidate.forward else h.query_coverage for h in hits]

    def mean(values: list[float]) -> float | None:
        return min(1.0, sum(values) / len(values) / 100) if values else None

    return {
        "identity": mean([h.pident for h in hits]),
        "query_coverage": mean(coverage_a),
        "subject_coverage": mean(coverage_b),
        "evalue": (
            evalue_component(max(h.evalue for h in hits), config.evalue_cap) if hits else None
        ),
        "reciprocity": RECIPROCITY.get(candidate.status, 0.0) if candidate.status else 0.0,
        "alignment_quality": candidate.alignment_quality,
        "phylogeny": {SPECIATION: 1.0, DUPLICATION: 0.0}.get(candidate.phylogeny_status),
        "synteny": candidate.synteny_score,
    }


def composite(
    values: dict[str, float | None], weights: dict[str, float]
) -> tuple[float | None, float]:
    """Return ``(sum(w*x) / sum(w), sum(w) / sum(all w))`` over the available components.

    The second value is the evidence completeness: how much of the total weight is backed
    by actual evidence. Scores of very different completeness are not directly comparable.
    """
    total = sum(weights.values())
    available = [(weights[n], v) for n, v in values.items() if v is not None]
    used = sum(w for w, _ in available)
    if used <= 0:
        return None, 0.0
    return sum(w * v for w, v in available) / used, used / total


def score_band(score: float | None, config: ScoringConfig) -> str:
    if score is None:
        return "not_scored"
    if score >= config.strong_band:
        return "strong"
    return "moderate" if score >= config.moderate_band else "weak"


def evidence_level(candidate: Candidate) -> str:
    """Interpretation category, assigned from the kinds of evidence and not from the score."""
    if candidate.phylogeny_status == DUPLICATION:
        return "conflicting_evidence"
    if candidate.phylogeny_status == SPECIATION or candidate.synteny_status == SUPPORTED:
        return "candidate_with_additional_evidence"
    if candidate.role == "seed_rbh":
        return "rbh_candidate_only"
    return "similarity_based_candidate_only"


def summarize_evidence(candidate: Candidate) -> str:
    """One readable sentence fragment per kind of evidence, including what is missing."""
    parts = []
    if candidate.role == "seed_rbh":
        kind = "unique" if candidate.status is ReciprocalStatus.RECIPROCAL_UNIQUE else "tied"
        parts.append(f"{kind} RBH ({candidate.confidence.value} confidence)")
    else:
        parts.append("co-ortholog candidate through in-paralogy, not an RBH")
    if candidate.forward is None and candidate.reverse is None:
        parts.append("no direct hit between the two sequences")
    parts.append("gene tree: " + candidate.phylogeny_status.replace("_", " "))
    synteny = candidate.synteny_status.replace("_", " ")
    if candidate.synteny_status == NOT_CONSERVED:
        synteny += " (rearrangement cannot be excluded)"
    parts.append("synteny: " + synteny)
    if not candidate.inparalogs_assessed:
        parts.append("in-paralogs not assessed")
    return "; ".join(parts)


def score_candidates(candidates: Sequence[Candidate], config: ScoringConfig) -> None:
    """Fill in all score and interpretation fields in place."""
    for c in candidates:
        c.components = components(c, config)
        c.composite_score, c.evidence_completeness = composite(c.components, config.weights)
        c.score_band = score_band(c.composite_score, config)
        c.evidence_level = evidence_level(c)
        c.evidence_summary = summarize_evidence(c)


def sensitivity_analysis(candidates: Sequence[Candidate], config: ScoringConfig) -> pd.DataFrame:
    """How strongly do the results depend on the weights?

    Each weight is scaled by ``1 - p`` and ``1 + p`` in turn, and
    ``sensitivity_samples`` weight vectors are drawn uniformly from the simplex over the
    components with non-zero weight. Reported per scenario: Spearman correlation of the
    ranking with the baseline, largest absolute score change, and share of candidates whose
    band changes. The random scenario rows give the median and the worst case.
    """
    scored = [c for c in candidates if c.composite_score is not None]
    columns = ["scenario", "spearman", "max_abs_change", "band_change_percent"]
    if len(scored) < 3:
        return pd.DataFrame(columns=columns)
    baseline = np.array([c.composite_score for c in scored], dtype=float)
    bands = [c.score_band for c in scored]

    def evaluate(weights: dict[str, float]) -> tuple[float | None, float, float]:
        values = [composite(c.components, weights)[0] for c in scored]
        valid = [i for i, v in enumerate(values) if v is not None]
        if len(valid) < 3:
            return None, 0.0, 0.0
        new = np.array([values[i] for i in valid], dtype=float)
        old = baseline[valid]
        constant = np.ptp(new) == 0 or np.ptp(old) == 0
        rho = None if constant else float(spearmanr(new, old).statistic)
        changed = sum(score_band(values[i], config) != bands[i] for i in valid)
        return rho, float(np.abs(new - old).max()), 100 * changed / len(valid)

    rows: list[tuple[str, float | None, float, float]] = []
    active = [n for n in COMPONENTS if config.weights[n] > 0]
    p = config.sensitivity_perturbation
    for name in active:
        for factor in (1 - p, 1 + p):
            weights = {**config.weights, name: config.weights[name] * factor}
            if sum(weights.values()) > 0:
                rows.append((f"{name} x {factor:g}", *evaluate(weights)))
    if config.sensitivity_samples and len(active) > 1:
        rng = np.random.default_rng(config.seed)
        draws = [
            evaluate(dict.fromkeys(COMPONENTS, 0.0) | dict(zip(active, map(float, w), strict=True)))
            for w in rng.dirichlet(np.ones(len(active)), config.sensitivity_samples)
        ]
        rhos = [d[0] for d in draws if d[0] is not None]
        label = f"random weights (n={config.sensitivity_samples})"
        rows.append(
            (
                f"{label}, median",
                float(np.median(rhos)) if rhos else None,
                float(np.median([d[1] for d in draws])),
                float(np.median([d[2] for d in draws])),
            )
        )
        rows.append(
            (
                f"{label}, worst",
                min(rhos) if rhos else None,
                max(d[1] for d in draws),
                max(d[2] for d in draws),
            )
        )
    return pd.DataFrame(rows, columns=columns)
