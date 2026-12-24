import pytest
from conftest import record

from orthologfinder.errors import InputError
from orthologfinder.metadata import (
    assign_species,
    load_metadata,
    normalize_species,
    species_from_header,
)


def test_file_and_sequence_mapping_with_extras(write):
    path = write("m.csv", "File,Species,sequence_id,gene_id,gff,clade\n"
                          "a.fa,Homo_sapiens,,,h.gff3,primates\n"
                          ",Mus  musculus,p7,g7,,\n,,,,,\n")  # fmt: skip
    meta = load_metadata(path)
    assert meta.by_file == {"a.fa": "Homo sapiens"}
    assert meta.by_sequence == {"p7": "Mus musculus"} and meta.gene_ids == {"p7": "g7"}
    assert meta.gff_files["Homo sapiens"] == (path.parent / "h.gff3").resolve()
    assert meta.species_info["Homo sapiens"] == {"clade": "primates"}
    records = [record("M", "p1"), record("M", "p7")]
    issues = assign_species(records, meta)
    assert [r.species for r in records] == ["Homo sapiens", "Mus musculus"]
    assert records[1].gene_id == "g7" and issues == []


def test_tsv(write):
    assert load_metadata(write("m.tsv", "file\tspecies\nx.fa\tA b\n")).by_file == {"x.fa": "A b"}


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("name,x\n1,2\n", "needs a 'species' column"),
        ("file,species\na.fa,\n", "species is empty"),
        ("file,species\n,Aus\n", "neither file nor sequence_id"),
        ("file,species\na.fa,Aus\na.fa,Bus\n", "assigned to both"),
        ("", "cannot read metadata"),
    ],
)
def test_metadata_errors(write, text, message):
    with pytest.raises(InputError, match=message):
        load_metadata(write("m.csv", text))


def test_missing_metadata_file(tmp_path):
    with pytest.raises(InputError, match="does not exist"):
        load_metadata(tmp_path / "none.csv")


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("NP_1.1 kinase [Homo sapiens]", "Homo sapiens"),
        ("x [Mycoplasma genitalium G37]", "Mycoplasma genitalium G37"),
        ("x [gene=TP53] [organism=Mus musculus]", "Mus musculus"),
        ("lcl|x [gene=TP53] [locus_tag=A_1]", None),
        ("TP53_HUMAN", None),
        ("human_tp53 [fragment]", None),
    ],
)
def test_species_only_from_explicit_header_tags(text, expected):
    assert species_from_header(text) == expected


def test_unassigned_species_is_an_error_not_a_guess():
    item = record("M", "TP53_HUMAN", file="human.fa")
    (issue,) = assign_species([item])
    assert issue.severity == "error" and item.species == ""


def test_inferred_species_is_always_reported():
    from_header = record("M", "x", file="h.fa")
    from_header.description = "[Homo sapiens]"
    from_file = record("M", "y", file="Mus_musculus.fa.gz")
    issues = assign_species([from_header, from_file], allow_filename=True)
    assert from_file.species == "Mus musculus" and from_file.species_source == "file name"
    assert {i.code for i in issues} == {"species_from_header", "species_from_filename"}


def test_unused_metadata_is_reported(write):
    meta = load_metadata(write("m.csv", "file,sequence_id,species\nz.fa,,Aus\n,q9,Aus\n,p1,Aus\n"))
    issues = assign_species([record("M", "p1")], meta)
    assert [i.code for i in issues] == ["metadata_unused"] * 2


def test_species_normalisation():
    assert normalize_species("  Homo__sapiens ") == "Homo sapiens"
