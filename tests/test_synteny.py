import pytest
from conftest import record

from orthologfinder.config import SyntenyConfig
from orthologfinder.errors import InputError
from orthologfinder.synteny import (
    GeneOrder,
    Locus,
    assess_pair,
    parse_attributes,
    parse_gff,
)

GFF = """##gff-version 3
chr1\tx\tregion\t1\t9000\t.\t+\t.\tID=chr1
chr1\tx\tgene\t100\t500\t.\t+\t.\tID=gene-G1;Name=G1
chr1\tx\tmRNA\t100\t500\t.\t+\t.\tID=rna-1;Parent=gene-G1
chr1\tx\tCDS\t100\t200\t.\t+\t0\tID=cds-NP_1.1;Parent=rna-1;protein_id=NP_1.1
chr1\tx\tCDS\t300\t500\t.\t+\t0\tID=cds-NP_1.1;Parent=rna-1;protein_id=NP_1.1
chr1\tx\tCDS\t900\t950\t.\t-\t0\tID=solo;Note=a%3Bb
chr1\tx\tCDS\t700\t800\t.\t-\t0\tID=solo
"""


def test_gff_parsing(write):
    first, second = parse_gff(write("a.gff3", GFF))
    assert {"G1", "gene-G1", "NP_1.1", "rna-1"} <= first.aliases
    assert (first.start, first.end, first.strand) == (100, 500, "+")
    assert (second.start, second.end, second.strand) == (700, 950, "-")
    assert parse_attributes("ID=a%3Bb; Name=x;junk") == {"ID": "a;b", "Name": "x"}


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chr1\tx\tgene\n", "9 columns"),
        ("c\tx\tgene\tone\t5\t.\t+\t.\tID=a\n", "invalid coordinates"),
        ("c\tx\tgene\t9\t5\t.\t+\t.\tID=a\n", "invalid coordinates"),
        ("##FASTA\n>a\nAC\n", "no gene"),
        ("c\tx\tCDS\t1\t5\t.\t+\t.\tID=a;Parent=b\nc\tx\tmRNA\t1\t5\t.\t+\t.\tID=b;Parent=a\n",
         "circular"),
    ],
)  # fmt: skip
def test_gff_errors(write, text, message):
    with pytest.raises(InputError, match=message):
        parse_gff(write("a.gff3", text))


def test_missing_gff(tmp_path):
    with pytest.raises(InputError, match="cannot read annotation"):
        parse_gff(tmp_path / "none.gff3")


def order(names, strand="+", contig="c1"):
    loci = [Locus(contig, 100 * i + 1, 100 * i + 50, strand, {n}) for i, n in enumerate(names)]
    return GeneOrder(loci, [record("M", n) for n in names])


def names(loci):
    return [locus.keys[0] for locus in loci]


def test_neighbours_follow_the_strand():
    up, down = order(list("abcde")).neighbors("c", 5)
    assert (names(up), names(down)) == (["b", "a"], ["d", "e"])
    up, down = order(list("abcde"), "-").neighbors("c", 1)
    assert (names(up), names(down)) == (["d"], ["b"])


def test_ambiguous_or_absent_genes_stay_unmapped():
    loci = [Locus("c", 1, 5, "+", {"x"}), Locus("c", 9, 12, "+", {"x"})]
    genes = GeneOrder(loci, [record("M", "x"), record("M", "y")])
    assert genes.unmapped == ["x", "y"] and genes.locus("x") is None


def pairs(*letters):
    return {(f"a{x}", f"b{x}") for x in letters}


A = [f"a{x}" for x in "12345"]
B = [f"b{x}" for x in "12345"]


def assess(order_a, order_b, candidates, families=None, **config):
    return assess_pair("a3", "b3", order_a, order_b, candidates, families or {},
                       SyntenyConfig(**config))  # fmt: skip


def test_conserved_neighbourhood():
    found = assess(order(A), order(B), pairs(*"12345"))
    assert (found.status, found.score, found.shared, found.shared_same_side) == (
        "supported", 1.0, 4, 4)  # fmt: skip


def test_inversion_keeps_sides_relative_to_the_gene():
    found = assess(order(A), order(B[::-1], "-"), pairs(*"12345"))
    assert found.shared_same_side == 4
    assert assess(order(A), order(B[::-1]), pairs(*"12345")).shared_same_side == 0


def test_partial_and_absent_conservation():
    assert assess(order(A), order(B), pairs("3", "1")).status == "partial"
    none = assess(order(A), order(B), pairs("3"))
    assert (none.status, none.score) == ("not_conserved", 0)


def test_one_gene_cannot_be_matched_twice():
    candidates = {("a1", "b1"), ("a2", "b1"), ("a4", "b1"), ("a5", "b1")}
    assert assess(order(A), order(B), candidates).shared == 1


def test_missing_information_is_never_called_unconserved():
    assert assess(None, order(B), pairs(*"123")).status == "not_assessable"
    assert assess(order(["a1"]), order(B), set()).status == "not_assessable"
    alone = assess(order(["a3"]), order(B), pairs(*"12345"))
    assert alone.status == "not_assessable" and alone.score is None


def test_tandem_copies_do_not_support_themselves():
    families = dict.fromkeys(["a2", "a3", "a4", "b2", "b3", "b4"], "F1")
    found = assess(order(A), order(B), pairs(*"12345"), families)
    assert (found.shared, found.assessable_a) == (2, 2)
