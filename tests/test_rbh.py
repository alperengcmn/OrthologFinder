import pytest
from conftest import hit

from orthologfinder.config import RBHConfig, SearchConfig
from orthologfinder.models import Confidence, ReciprocalStatus
from orthologfinder.rbh import best_hits, find_rbh


def run(forward, reverse, search=None, **rbh):
    results = find_rbh("A", "B", forward, reverse, search or SearchConfig(), RBHConfig(**rbh))
    return {(r.seq_a, r.seq_b): r for r in results}


def test_simple_reciprocal_pair():
    found = run([hit("a1", "b1", 200), hit("a1", "b2", 90)], [hit("b1", "a1", 198)])
    result = found["a1", "b1"]
    assert result.status is ReciprocalStatus.RECIPROCAL_UNIQUE and result.is_reciprocal
    assert result.confidence is Confidence.HIGH
    assert result.margin == pytest.approx(0.45)
    assert ("a1", "b2") not in found  # b2 has no best hit and is nobody's best hit


def test_missing_reciprocal_is_kept_and_explained():
    found = run(
        [hit("a1", "b1", 200), hit("a2", "b1", 150)], [hit("b1", "a1", 200), hit("b1", "a2", 150)]
    )
    other = found["a2", "b1"]
    assert other.status is ReciprocalStatus.NOT_RECIPROCAL
    assert other.confidence is Confidence.NOT_RBH and "best hit of A" in other.reasons[0]


def test_no_return_hit_in_both_orientations():
    assert run([hit("a1", "b1", 60)], [])["a1", "b1"].status is ReciprocalStatus.NO_RETURN_HIT
    only_reverse = run([], [hit("b1", "a1", 60)])["a1", "b1"]
    assert only_reverse.status is ReciprocalStatus.NO_RETURN_HIT
    assert "best hit of B" in only_reverse.reasons[0]


def test_ties_are_not_resolved():
    forward = [hit("a1", "b1", 200), hit("a1", "b2", 200)]
    reverse = [hit("b1", "a1", 200), hit("b2", "a1", 200)]
    for order in (forward, forward[::-1]):  # input order must not matter
        found = run(order, reverse)
        assert set(found) == {("a1", "b1"), ("a1", "b2")}
        for result in found.values():
            assert result.status is ReciprocalStatus.RECIPROCAL_TIED
            assert result.confidence is Confidence.LOW and result.n_ties_a == 2


def test_tie_tolerance():
    hits = [hit("a1", "b1", 200), hit("a1", "b2", 199), hit("a1", "b3", 100)]
    assert best_hits(hits)["a1"].subjects == {"b1"}
    tolerant = best_hits(hits, 1.0)["a1"]
    assert tolerant.subjects == {"b1", "b2"} and tolerant.margin == 0.5
    assert best_hits([hit("a", "b", 5)])["a"].margin is None


def test_failing_best_hit_is_not_replaced_by_the_second_best():
    forward = [hit("a1", "b1", 200, subject_coverage=20), hit("a1", "b2", 150)]
    reverse = [hit("b1", "a1", 200, query_coverage=20), hit("b2", "a1", 150)]
    found = run(forward, reverse)
    assert found["a1", "b1"].confidence is Confidence.BELOW_THRESHOLD
    assert not found["a1", "b2"].is_reciprocal
    assert found["a1", "b2"].status is ReciprocalStatus.NOT_RECIPROCAL


@pytest.mark.parametrize(
    ("values", "reason"),
    [
        ({"pident": 35.0}, "identity"),
        ({"query_coverage": 75.0}, "coverage"),
        ({"evalue": 1e-8}, "E-value"),
    ],
)
def test_moderate_confidence_names_the_failed_criterion(values, reason):
    result = run([hit("a1", "b1", 200, **values)], [hit("b1", "a1", 200)])["a1", "b1"]
    assert result.confidence is Confidence.MODERATE and reason in result.reasons[0]


def test_close_competitor_lowers_confidence():
    result = run([hit("a1", "b1", 200), hit("a1", "b2", 190)], [hit("b1", "a1", 200)])["a1", "b1"]
    assert result.confidence is Confidence.MODERATE and "close competitor" in result.reasons[0]
    relaxed = run([hit("a1", "b1", 200), hit("a1", "b2", 190)], [hit("b1", "a1", 200)],
                  high_max_margin=1.0)  # fmt: skip
    assert relaxed["a1", "b1"].confidence is Confidence.HIGH


def test_no_hits_at_all():
    assert run([], []) == {}
