import pytest
from conftest import record

from orthologfinder.models import MoleculeType
from orthologfinder.preprocessing import normalize_records, select_longest_isoforms
from orthologfinder.sequence_stats import (
    ambiguous_percent,
    amino_acid_composition,
    composition_table,
    gc_percent,
    sequence_table,
    species_summary,
)
from orthologfinder.validation import detect_molecule, validate_record, validate_records

DNA, RNA, PROTEIN = MoleculeType.DNA, MoleculeType.RNA, MoleculeType.PROTEIN


def codes(issues, severity=None):
    return {i.code for i in issues if severity in (None, i.severity)}


@pytest.mark.parametrize(
    ("sequence", "molecule", "expected"),
    [
        ("ACGT", DNA, set()),
        ("acgt", DNA, set()),
        ("ACGU", RNA, set()),
        ("ACGU", DNA, {"invalid_characters"}),
        ("ACGT", RNA, {"invalid_characters"}),
        ("ACGTRYN", DNA, {"ambiguous_residues"}),
        ("MKVUO", PROTEIN, set()),
        ("MKVBJZX", PROTEIN, {"ambiguous_residues"}),
        ("MKV*", PROTEIN, set()),
        ("MK*V", PROTEIN, {"invalid_characters"}),
        ("MK-V", PROTEIN, {"invalid_characters"}),
        ("MK1", PROTEIN, {"invalid_characters"}),
        ("", DNA, {"empty_sequence"}),
        ("*", PROTEIN, {"empty_sequence"}),
    ],
)
def test_alphabets(sequence, molecule, expected):
    assert codes(validate_record(record(sequence), molecule)) == expected


def test_messages_locate_the_problem():
    (issue,) = validate_record(record("MKV*LL*A", "p9"), PROTEIN)
    assert "'*' x2" in issue.message and "position 4" in issue.message
    assert "internal stop" in issue.message
    assert "p9" in str(issue) and str(issue).startswith("[error]")


def test_molecule_detection():
    assert detect_molecule([record("ACGTACGT"), record("ACGTNNAC")]) is DNA
    assert detect_molecule([record("ACGUACGU")]) is RNA
    assert detect_molecule([record("MKVLAWGG"), record("")]) is PROTEIN
    assert detect_molecule([]) is PROTEIN


def test_duplicate_ids_are_errors_only_within_a_species():
    same = [record("MKV", "x", key="1"), record("MKL", "x", key="2")]
    report = validate_records(same, PROTEIN)
    assert not report.is_valid and report.invalid_keys == {"2"}
    different = [record("MKV", "x", "Aus bus", "1"), record("MKL", "x", "Cus dus", "2")]
    report = validate_records(different, PROTEIN)
    assert report.is_valid and "shared_id" in codes(report.issues, "warning")


def test_duplicate_sequences_are_reported():
    report = validate_records([record("MKV", "a", key="1"), record("mkv", "b", key="2")])
    assert "duplicate_sequence" in codes(report.issues, "warning")
    assert "molecule_detected" in codes(report.issues, "info")
    assert report.to_dict()["n_warnings"] == 1


def test_normalisation_is_logged_and_original_kept():
    protein = record("mkVL*", "a")
    log = normalize_records([protein], PROTEIN)
    assert (protein.sequence, protein.original_sequence) == ("MKVL", "mkVL*")
    assert [s.operation for s in log] == ["uppercase", "strip_terminal_stop"]
    rna = record("ACGU", "r")
    log = normalize_records([rna], RNA)
    assert rna.sequence == "ACGT" and log[0].operation == "rna_to_dna"
    assert normalize_records([record("ACGT")], DNA) == []


def test_longest_isoform_selection():
    records = [record("MK", "a", key="1"), record("MKV", "b", key="2"), record("M", "c", key="3"),
               record("MKL", "d", key="4")]  # fmt: skip
    for r in (records[0], records[1], records[3]):
        r.gene_id = "g1"
    kept, log = select_longest_isoforms(records)
    assert [r.original_id for r in kept] == ["b", "c"]  # the tie b/d keeps the first
    assert {s.sequence_id for s in log} == {"a", "d"}


def test_statistics_by_hand():
    assert gc_percent("GGCCAT") == pytest.approx(100 * 4 / 6)
    assert gc_percent("GCNN") == 100  # ambiguity codes are excluded
    assert gc_percent("NNN") is None
    assert ambiguous_percent("ACNN", DNA) == 50
    assert ambiguous_percent("MKXV", PROTEIN) == 25
    assert ambiguous_percent("", DNA) == 0
    composition = amino_acid_composition("AAKX")
    assert composition["A"] == pytest.approx(200 / 3)
    assert sum(composition.values()) == pytest.approx(100)
    assert sum(amino_acid_composition("XX").values()) == 0


def test_tables():
    records = [record("ACGT", "a"), record("GGGGCC", "b"), record("NN", "c", "Cus dus")]
    table = sequence_table(records, DNA)
    assert table["length"].tolist() == [4, 6, 2]
    assert table["gc_percent"].iloc[0] == 50
    summary = species_summary(records, DNA).set_index("species")
    assert summary.loc["Aus bus", "length_mean"] == 5
    assert summary.loc["Aus bus", "gc_percent"] == 80
    assert summary["n_sequences"].sum() == 3
    assert composition_table([record("AAKK")]).loc[0, "K"] == 50
