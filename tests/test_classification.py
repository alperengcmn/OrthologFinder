import pytest
from conftest import hit

from orthologfinder.classification import classify, gene_families
from orthologfinder.config import RBHConfig, SearchConfig
from orthologfinder.models import Relationship
from orthologfinder.rbh import find_rbh

SEARCH = SearchConfig()


def symmetric(scores):
    """{(x, y): bits} -> hits in both directions."""
    return [h for (x, y), bits in scores.items() for h in (hit(x, y, bits), hit(y, x, bits))]


def run(cross, within=None, assess=True, **settings):
    """Species are given by the first letter of each sequence name."""
    names = sorted({n for pair in [*cross, *(within or {})] for n in pair})
    species_of = {n: n[0].upper() for n in names}
    hits = {}
    for h in symmetric({**cross, **(within or {})}):
        hits.setdefault((species_of[h.query], species_of[h.subject]), []).append(h)
    species = sorted(set(species_of.values()))
    results = []
    for i, a in enumerate(species):
        for b in species[i + 1 :]:
            results += find_rbh(a, b, hits.get((a, b), []), hits.get((b, a), []), SEARCH,
                                RBHConfig())  # fmt: skip
    return classify(results, hits, species_of, SEARCH, assess)


def relations(result):
    return {(c.seq_a, c.seq_b): (c.relationship, c.role) for c in result.candidates}


def test_one_to_one():
    result = run({("a1", "b1"): 200}, {("a1", "a2"): 100})
    assert relations(result) == {("a1", "b1"): (Relationship.ONE_TO_ONE, "seed_rbh")}
    assert result.groups[0].consistency == 1
    assert result.candidates[0].candidate_id == "C000001"


def test_one_to_many_and_many_to_one():
    cross = {("a1", "b1"): 200, ("a1", "b2"): 180}
    found = relations(run(cross, {("b1", "b2"): 300}))
    assert found["a1", "b1"] == (Relationship.ONE_TO_MANY, "seed_rbh")
    assert found["a1", "b2"] == (Relationship.ONE_TO_MANY, "co_ortholog")
    cross = {("a1", "b1"): 200, ("a2", "b1"): 180}
    assert relations(run(cross, {("a1", "a2"): 300}))["a2", "b1"][0] is Relationship.MANY_TO_ONE


def test_many_to_many():
    cross = {("a1", "b1"): 200, ("a1", "b2"): 180, ("a2", "b1"): 180, ("a2", "b2"): 170}
    found = relations(run(cross, {("a1", "a2"): 300, ("b1", "b2"): 300}))
    assert len(found) == 4 and {r for r, _ in found.values()} == {Relationship.MANY_TO_MANY}


def test_older_duplicates_stay_separate():
    cross = {("a1", "b1"): 200, ("a2", "b2"): 210, ("a1", "b2"): 90, ("a2", "b1"): 90}
    result = run(cross, {("a1", "a2"): 95, ("b1", "b2"): 95})
    assert {r for r, _ in relations(result).values()} == {Relationship.ONE_TO_ONE}
    assert len(result.groups) == 2
    assert {p.category for p in result.paralogs} == {"out_paralog_candidate"}


def test_in_paralog_and_unresolved_paralogs():
    result = run({("a1", "b1"): 200, ("a2", "b1"): 190}, {("a1", "a2"): 300, ("a3", "a4"): 300})
    categories = {(p.seq_a, p.seq_b): (p.category, p.relative_to) for p in result.paralogs}
    assert categories["a1", "a2"] == ("in_paralog_candidate", ["B"])
    assert categories["a3", "a4"] == ("unresolved_paralog_candidate", [])


def test_without_within_species_search_nothing_is_claimed_about_inparalogs():
    result = run({("a1", "b1"): 200, ("a2", "b1"): 180}, assess=False)
    (candidate,) = result.candidates
    assert not candidate.inparalogs_assessed and result.paralogs == []


def test_equal_scores_do_not_make_an_inparalog():
    assert len(run({("a1", "b1"): 200, ("a2", "b1"): 150}, {("a1", "a2"): 200}).candidates) == 1


def test_reciprocal_loss_gives_an_inconsistent_group():
    # c keeps both ancient copies, a and b lost different ones: a1-b2 is a false RBH.
    cross = {("a1", "b2"): 90, ("a1", "c1"): 200, ("b2", "c2"): 200, ("a1", "c2"): 80,
             ("b2", "c1"): 80}  # fmt: skip
    result = run(cross, {("c1", "c2"): 85})
    (group,) = result.groups
    assert group.members == ["a1", "b2", "c1", "c2"]
    assert group.consistency == pytest.approx(3 / 5)


def test_three_species_group_is_complete():
    (group,) = run({("a1", "b1"): 200, ("a1", "c1"): 200, ("b1", "c1"): 200}).groups
    assert group.consistency == 1 and group.species == ["A", "B", "C"]


def test_no_candidates():
    result = classify([], {}, {}, SEARCH)
    assert result.candidates == [] and result.groups == []


def test_gene_families_use_thresholds():
    hits = [hit("a1", "b1", 200), hit("b1", "c1", 200), hit("x", "y", 90, query_coverage=10),
            hit("p", "q", 50), hit("a1", "a1", 400)]  # fmt: skip
    assert gene_families(hits, SEARCH) == [["a1", "b1", "c1"], ["p", "q"]]
