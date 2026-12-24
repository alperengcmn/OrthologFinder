import math

import numpy as np
import pytest
from scipy.stats import entropy

from orthologfinder.alignment import Alignment
from orthologfinder.conservation import (
    column_conservation,
    conservation_profile,
    gap_distribution,
    identity_clusters,
    identity_matrix,
    mean_pairwise_identity,
    pair_alignment_quality,
)
from orthologfinder.models import MoleculeType

PROTEIN, DNA = MoleculeType.PROTEIN, MoleculeType.DNA


def test_column_score_limits():
    assert column_conservation(list("AAAA"), 4, 20) == 1
    assert column_conservation(list("ACDE"), 4, 20) == pytest.approx(0)
    assert column_conservation(list("AA"), 4, 20) == 0.5  # half of the rows are gaps
    assert column_conservation([], 4, 20) is None
    assert column_conservation(["A"], 1, 20) is None


@pytest.mark.parametrize(("column", "size"), [("AAAC", 20), ("ACGTAA", 4), ("AACCDD", 20)])
def test_column_score_against_scipy(column, size):
    counts = [column.count(c) for c in set(column)]
    expected = 1 - entropy(counts, base=2) / math.log2(min(size, len(column)))
    assert column_conservation(list(column), len(column), size) == pytest.approx(expected)


def test_profile_categories():
    #                                  123456
    aligned = Alignment(("a", "b", "c", "d"), ("MKAC-X", "MKAC-M", "MRC--M", "MRCD-M"))
    profile = conservation_profile(Alignment(aligned.ids, tuple(
        r[:4] + r[5:] for r in aligned.rows)), PROTEIN)  # fmt: skip
    assert profile.columns["category"].tolist() == [
        "conserved", "variable", "variable", "variable", "uninformative"]  # fmt: skip
    assert profile.columns["parsimony_informative"].tolist() == [False, True, True, False, False]
    summary = profile.summary
    assert summary["gap_percent"] == pytest.approx(100 / 20)
    assert (summary["conserved_positions"], summary["variable_positions"]) == (1, 3)


def test_identity_matrix_ignores_gaps_and_ambiguity():
    aligned = Alignment(("a", "b", "c"), ("ACGTN", "ACCT-", "-----".replace("-", "N")))
    matrix = identity_matrix(aligned, DNA)
    assert matrix[0, 1] == 0.75 and np.isnan(matrix[0, 2]) and matrix[2, 2] == 1
    assert mean_pairwise_identity(aligned, DNA) == 0.75
    assert mean_pairwise_identity(Alignment(("a",), ("AC",)), DNA) is None


def test_pair_quality_and_gaps():
    aligned = Alignment(("a", "b", "c"), ("MKV-L", "M-V-L", "MKVAL"))
    assert pair_alignment_quality(aligned, "a", "b") == 0.75  # the shared gap is not counted
    assert gap_distribution(aligned) == {"a": 20, "b": 40, "c": 0}


def test_identity_clusters():
    aligned = Alignment(("a", "b", "c"), ("MKVLAAGG", "MKVLAAGC", "WWWWCCHH"))
    clusters = identity_clusters(aligned, PROTEIN, 0.7)
    assert clusters["a"] == clusters["b"] != clusters["c"]
    assert identity_clusters(Alignment(("a",), ("MK",)), PROTEIN, 0.7) == {"a": 1}
