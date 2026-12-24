import gzip

import pytest

from orthologfinder.errors import InputError
from orthologfinder.parser import discover_fasta, parse_fasta, parse_many, write_fasta


def test_multi_fasta_preserves_ids_descriptions_and_case(write):
    path = write("x.faa", ">sp|P1|A_B some text [Aus bus]\nMKV\nlla\n\n>two\nM K\n")
    first, second = parse_fasta(path)
    assert (first.original_id, first.description) == ("sp|P1|A_B", "some text [Aus bus]")
    assert first.original_sequence == "MKVlla"
    assert second.sequence == "MK"
    assert first.key != second.key


def test_gzip_is_detected_from_content(tmp_path):
    path = tmp_path / "x.fna.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(">a\nACGT\n")
    assert parse_fasta(path)[0].sequence == "ACGT"


def test_empty_sequence_is_kept_for_validation(write):
    records = parse_fasta(write("x.fa", ">a\n>b\nACGT\n"))
    assert [len(r) for r in records] == [0, 4]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("ACGT\n>a\nAC\n", "line 1"),
        (">\nACGT\n", "no identifier"),
        ("\n", "no FASTA records"),
    ],
)
def test_malformed_files_raise_clear_errors(write, text, message):
    with pytest.raises(InputError, match=message):
        parse_fasta(write("x.fa", text))


def test_corrupt_gzip(tmp_path):
    path = tmp_path / "x.fa.gz"
    path.write_bytes(b"\x1f\x8bbroken")
    with pytest.raises(InputError, match="cannot read"):
        parse_fasta(path)


def test_discovery_filters_and_sorts(write, tmp_path):
    for name in ("b.fasta", "a.faa", "notes.txt", "sub/c.fna", ".hidden/d.fa"):
        write(f"in/{name}", ">x\nA\n")
    assert [p.name for p in discover_fasta(tmp_path / "in")] == ["a.faa", "b.fasta", "c.fna"]


def test_discovery_errors(write, tmp_path):
    with pytest.raises(InputError, match="extension"):
        discover_fasta(write("x.txt", ""))
    with pytest.raises(InputError, match="does not exist"):
        discover_fasta(tmp_path / "missing")
    (tmp_path / "empty").mkdir()
    with pytest.raises(InputError, match="no FASTA files"):
        discover_fasta(tmp_path / "empty")


def test_keys_are_unique_across_files_and_roundtrip(write, tmp_path):
    a, b = write("a.fa", ">x\n" + "ACGT" * 40 + "\n"), write("b.fa", ">x\nGG\n")
    records = parse_many([a, b])
    assert len({r.key for r in records}) == 2
    out = tmp_path / "out.fa"
    write_fasta(records, out, use_keys=True)
    again = parse_fasta(out)
    assert [r.original_id for r in again] == [r.key for r in records]
    assert [r.sequence for r in again] == [r.sequence for r in records]
