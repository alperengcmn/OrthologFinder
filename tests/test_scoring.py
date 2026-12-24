import pytest
from conftest import hit

from orthologfinder.config import AnalysisConfig, ScoringConfig
from orthologfinder.models import Candidate, Confidence, ReciprocalStatus, Relationship
from orthologfinder.scoring import (
    components,
    composite,
    evalue_component,
    evidence_level,
    score_band,
    score_candidates,
    sensitivity_analysis,
)


def candidate(forward=None, reverse=None, **values):
    options = {
        "candidate_id": "C1", "group_id": "OG1", "species_a": "A", "species_b": "B",
        "seq_a": "a", "seq_b": "b", "relationship": Relationship.ONE_TO_ONE, "role": "seed_rbh",
        "status": ReciprocalStatus.RECIPROCAL_UNIQUE, "confidence": Confidence.HIGH,
        "inparalogs_assessed": True,
    }  # fmt: skip
    return Candidate(forward=forward, reverse=reverse, **{**options, **values})


CONFIG = AnalysisConfig().validate().scoring


@pytest.mark.parametrize(
    ("evalue", "expected"), [(1e-25, 0.5), (1e-50, 1), (1e-90, 1), (0, 1), (1, 0), (10, 0)]
)
def test_evalue_component(evalue, expected):
    assert evalue_component(evalue, 50) == pytest.approx(expected)


def test_components_keep_the_sides_apart():
    c = candidate(hit("a", "b", 100, pident=80, query_coverage=90, subject_coverage=60),
                  hit("b", "a", 100, pident=70, query_coverage=50, subject_coverage=80,
                      evalue=1e-25))  # fmt: skip
    values = components(c, CONFIG)
    assert values["identity"] == pytest.approx(0.75)
    assert values["query_coverage"] == pytest.approx(0.85)  # sequence a: 90 and 80
    assert values["subject_coverage"] == pytest.approx(0.55)  # sequence b: 60 and 50
    assert values["evalue"] == pytest.approx(0.5)  # the worse of both directions
    assert values["phylogeny"] is None and values["synteny"] is None


def test_composite_by_hand():
    score, completeness = composite({"identity": 0.5, "synteny": None, "phylogeny": 1.0},
                                    {"identity": 1, "synteny": 2, "phylogeny": 3})  # fmt: skip
    assert score == pytest.approx(3.5 / 4) and completeness == pytest.approx(4 / 6)
    assert composite({"identity": None}, {"identity": 1}) == (None, 0.0)


def test_missing_evidence_is_not_scored_as_zero():
    full = candidate(hit("a", "b", 100), hit("b", "a", 100))
    against = candidate(hit("a", "b", 100), hit("b", "a", 100), synteny_score=0.0,
                        synteny_status="not_conserved")  # fmt: skip
    score_candidates([full, against], CONFIG)
    assert full.composite_score > against.composite_score
    assert full.evidence_completeness < against.evidence_completeness


def test_bands():
    assert [score_band(s, CONFIG) for s in (0.8, 0.79, 0.6, 0.1, None)] == [
        "strong", "moderate", "moderate", "weak", "not_scored"]  # fmt: skip


def test_evidence_levels():
    assert evidence_level(candidate()) == "rbh_candidate_only"
    assert evidence_level(candidate(role="co_ortholog")) == "similarity_based_candidate_only"
    supported = candidate(synteny_status="supported")
    assert evidence_level(supported) == "candidate_with_additional_evidence"
    # A contradicting tree is reported even when synteny agrees.
    conflict = candidate(synteny_status="supported", phylogeny_status="duplication_consistent")
    assert evidence_level(conflict) == "conflicting_evidence"


def test_summary_names_missing_evidence():
    c = candidate(role="co_ortholog", status=None, inparalogs_assessed=False)
    score_candidates([c], CONFIG)
    assert "not an RBH" in c.evidence_summary and "no direct hit" in c.evidence_summary
    assert "synteny: not assessed" in c.evidence_summary
    assert "in-paralogs not assessed" in c.evidence_summary
    assert c.composite_score == 0  # only the reciprocity component exists
    tied = candidate(status=ReciprocalStatus.RECIPROCAL_TIED, synteny_status="not_conserved")
    score_candidates([tied], CONFIG)
    assert "tied RBH" in tied.evidence_summary and "rearrangement" in tied.evidence_summary


def make_set():
    items = [candidate(hit("a", "b", 100, pident=p, evalue=e), hit("b", "a", 100, pident=p))
             for p, e in ((40, 1e-6), (60, 1e-30), (90, 1e-90), (50, 1e-12))]  # fmt: skip
    score_candidates(items, CONFIG)
    return items


def test_sensitivity_is_reproducible_and_complete():
    items = make_set()
    first, second = (sensitivity_analysis(items, CONFIG) for _ in range(2))
    assert first.equals(second) and len(first) == 2 * 8 + 2
    assert first["spearman"].dropna().between(-1, 1).all()
    assert first["max_abs_change"].min() >= 0


def test_sensitivity_edge_cases():
    assert sensitivity_analysis(make_set()[:2], CONFIG).empty
    one = ScoringConfig(weights={**dict.fromkeys(CONFIG.weights, 0.0), "identity": 1.0},
                        sensitivity_perturbation=1.0)  # fmt: skip
    items = make_set()
    score_candidates(items, one)
    table = sensitivity_analysis(items, one)
    assert table["scenario"].tolist() == ["identity x 2"]
    assert table["max_abs_change"].iloc[0] == 0
    same = [candidate(hit("a", "b", 1), hit("b", "a", 1)) for _ in range(4)]
    score_candidates(same, CONFIG)
    assert sensitivity_analysis(same, CONFIG)["spearman"].isna().all()
