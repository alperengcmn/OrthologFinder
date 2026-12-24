import subprocess

import pytest

from orthologfinder import phylogeny as module
from orthologfinder.alignment import Alignment
from orthologfinder.errors import InputError, ToolExecutionError, ToolNotFoundError
from orthologfinder.models import MoleculeType
from orthologfinder.phylogeny import (
    DUPLICATION,
    SPECIATION,
    UNINFORMATIVE,
    UNRESOLVED,
    pair_evidence,
    parse_newick,
    prune_to,
    read_newick,
    rename_tips,
    run_fasttree,
    split_supports,
    tip_names,
    tree_summary,
)

# Ancient duplication: copies 1 and 2 in species A, B and C.
TWO_COPIES = "(((a1:1,b1:1)0.9:1,c1:2)0.95:3,((a2:1,b2:1)0.4:1,c2:2)0.95:3);"
SPECIES = {n: n[0].upper() for n in ("a1", "a2", "a3", "b1", "b2", "c1", "c2")}


def status(newick, *pair, **options):
    return pair_evidence(parse_newick(newick), [pair], SPECIES, **options)[pair]


@pytest.mark.parametrize("rooting", ["midpoint", "as_given"])
def test_species_overlap(rooting):
    assert status(TWO_COPIES, "a1", "b1", rooting=rooting).status == SPECIATION
    assert status(TWO_COPIES, "a1", "c1", rooting=rooting).status == SPECIATION
    across = status(TWO_COPIES, "a1", "b2", rooting=rooting)
    assert across.status == DUPLICATION and across.support == 0.95
    assert "root" in across.note


def test_low_support_is_unresolved():
    weak = status(TWO_COPIES, "a2", "b2")
    assert weak.status == UNRESOLVED and weak.support == 0.4
    assert status(TWO_COPIES, "a2", "b2", min_support=0.3).status == SPECIATION


def test_reciprocal_loss_is_recognised_through_a_third_species():
    tree = "((a1:1,c1:1)1:3,(b2:1,c2:1)1:3);"
    assert status(tree, "a1", "b2").status == DUPLICATION
    assert status(tree, "a1", "c1").status == SPECIATION


def test_inparalogs_are_coorthologs():
    tree = "((a1:0.2,a2:0.2)1:1,(b1:1,c1:1.5)1:0.5);"
    assert status(tree, "a1", "b1").status == SPECIATION
    assert status(tree, "a2", "c1").status == SPECIATION


def test_single_copy_trees_are_not_evidence():
    assert status("((a1:1,b1:1)1:1,c1:2);", "a1", "b1").status == UNINFORMATIVE


def test_trees_that_cannot_be_judged():
    assert status("(a1:0,a2:0,b1:0);", "a1", "b1").status == UNRESOLVED
    polytomy = status("(a1:1,a2:1,b1:1);", "a1", "b1", rooting="as_given")
    assert polytomy.status == UNRESOLVED and "multifurcating" in polytomy.note


def test_supports_do_not_depend_on_the_root():
    supports = split_supports(parse_newick("((a:1,b:1)90:1,(c:1,d:1)90:1,e:1);"))
    assert supports == {frozenset("cde"): 0.9, frozenset("cd"): 0.9}


@pytest.mark.parametrize("text", ["(a,b)", "((a,b);", "(a,a,b);", "(a,,b);"])
def test_bad_newick(text):
    with pytest.raises(InputError):
        parse_newick(text)


def test_tree_utilities(write, tmp_path):
    tree = read_newick(write("t.nwk", TWO_COPIES))
    assert sorted(tip_names(prune_to(tree, ["a1", "b1", "c2"]))) == ["a1", "b1", "c2"]
    assert len(tip_names(tree)) == 6  # the original is untouched
    renamed = rename_tips("(a:1,b:1,c:1);", {"a": "x|Homo sapiens (1)"})
    assert "x|Homo sapiens (1)" in tip_names(parse_newick(renamed))
    summary = tree_summary(tree, SPECIES)
    assert summary["copies_per_species"] == {"A": 2, "B": 2, "C": 2}
    assert summary["min_support"] == 0.4
    with pytest.raises(InputError, match="cannot read tree"):
        read_newick(tmp_path / "none.nwk")


ALIGNED = Alignment(("a1", "b1", "c1"), ("MKVL", "MKVI", "MRVI"))


def test_fasttree_wrapper(monkeypatch):
    seen = []

    def run(command, package):
        seen.append(command)
        return subprocess.CompletedProcess(command, 0, answer, "")

    monkeypatch.setattr(module, "require_tool", lambda names, package: "FastTree")
    monkeypatch.setattr(module, "run_tool", run)
    answer = "(a1:1,b1:1,c1:1);\n"
    assert run_fasttree(ALIGNED, MoleculeType.PROTEIN) == answer.strip()
    run_fasttree(ALIGNED, MoleculeType.DNA)
    assert "-lg" in seen[0] and "-gtr" in seen[1]
    answer = "(a1:1,b1:1);\n"
    with pytest.raises(ToolExecutionError, match="does not contain"):
        run_fasttree(ALIGNED, MoleculeType.PROTEIN)
    answer = "error"
    with pytest.raises(ToolExecutionError):
        run_fasttree(ALIGNED, MoleculeType.PROTEIN)


def test_fasttree_requirements(no_tools):
    with pytest.raises(InputError, match="at least three"):
        run_fasttree(Alignment(("a", "b"), ("MK", "MK")), MoleculeType.PROTEIN)
    with pytest.raises(ToolNotFoundError, match="FastTree is required"):
        run_fasttree(ALIGNED, MoleculeType.PROTEIN)
    assert not module.fasttree_available()


@pytest.mark.integration
def test_real_fasttree_recovers_a_clear_split():
    if not module.fasttree_available():
        pytest.skip("not installed: FastTree")
    one, two = "MKVLAAGIVGLLLAQPSFAADT" * 3, "MRILSSGLAGWWLDQASYKKDS" * 3
    rows = (one, one[:-3] + "EEE", two, two[:-3] + "HHH")
    newick = run_fasttree(Alignment(("a", "b", "c", "d"), rows), MoleculeType.PROTEIN)
    assert frozenset("cd") in split_supports(parse_newick(newick))
