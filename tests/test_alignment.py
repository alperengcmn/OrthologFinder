import subprocess

import pytest
from conftest import needs, record

from orthologfinder import alignment as module
from orthologfinder.alignment import Alignment, read_alignment, run_mafft, validate_alignment
from orthologfinder.errors import InputError, ToolExecutionError, ToolNotFoundError
from orthologfinder.models import MoleculeType

PROTEIN = MoleculeType.PROTEIN


def test_alignment_properties():
    aligned = Alignment(("a", "b", "c"), ("MK-VL", "M--VL", "MKAVL"))
    assert aligned.length == 5 and aligned.matrix.shape == (3, 5)
    reduced = aligned.subset(["a", "b"])
    assert reduced.rows == ("MKVL", "M-VL")  # the column that became all-gap is gone
    assert aligned.relabel({"a": "x", "b": "y", "c": "z"}).ids == ("x", "y", "z")


@pytest.mark.parametrize(
    ("ids", "rows", "message"),
    [
        ((), (), "one identifier"),
        (("a", "a"), ("M", "M"), "not unique"),
        (("a", "b"), ("MK", "M"), "differ in length"),
        (("a",), ("",), "no columns"),
    ],
)
def test_invalid_alignments(ids, rows, message):
    with pytest.raises(InputError, match=message):
        Alignment(ids, rows)


def test_read_and_write(write):
    aligned = read_alignment(write("x.fa", ">a\nmk.v\n>b\nMKAV\n"))
    assert aligned.rows == ("MK-V", "MKAV")
    long = Alignment(("a",), ("M" * 150,))
    assert read_alignment(write("y.fa", long.to_fasta())) == long


def test_validation_detects_changed_or_lost_sequences():
    records = [record("MKV", "a"), record("MV", "b")]
    validate_alignment(Alignment(("a", "b"), ("MKV", "M-V")), records)
    with pytest.raises(ToolExecutionError, match="changed the residues"):
        validate_alignment(Alignment(("a", "b"), ("MKV", "MKV")), records)
    with pytest.raises(ToolExecutionError, match="different sequence identifiers"):
        validate_alignment(Alignment(("a",), ("MKV",)), records)


@pytest.fixture
def fake_mafft(monkeypatch):
    state = {"stdout": ">a\nMKV\n>b\nM-V\n", "command": []}

    def run(command, package):
        state["command"] = list(command)
        return subprocess.CompletedProcess(command, 0, state["stdout"], "")

    monkeypatch.setattr(module, "require_tool", lambda names, package: names[0])
    monkeypatch.setattr(module, "run_tool", run)
    return state


def test_mafft_wrapper(fake_mafft):
    records = [record("MKV", "a"), record("MV", "b")]
    assert run_mafft(records, PROTEIN, "linsi", 2).rows == ("MKV", "M-V")
    command = fake_mafft["command"]
    assert "--localpair" in command and "--amino" in command
    assert command[command.index("--thread") + 1] == "2"
    fake_mafft["stdout"] = ""
    with pytest.raises(ToolExecutionError, match="no alignment"):
        run_mafft(records, MoleculeType.DNA)
    fake_mafft["stdout"] = "garbage"
    with pytest.raises(ToolExecutionError, match="not a valid alignment"):
        run_mafft(records, PROTEIN)


def test_mafft_needs_two_sequences_and_the_program(no_tools):
    with pytest.raises(InputError, match="at least two"):
        run_mafft([record("MKV")], PROTEIN)
    with pytest.raises(ToolNotFoundError, match="MAFFT is required"):
        run_mafft([record("MKV", "a"), record("MKV", "b")], PROTEIN)


@pytest.mark.integration
@needs("mafft")
@pytest.mark.parametrize("strategy", ["auto", "linsi", "ginsi", "einsi"])
def test_real_mafft(strategy):
    base = "MKVLAAGIVGLLLAQPSFAADTPWWCHHEEKKDDRRSTNNYYFF"
    records = [record(base, "a"), record(base[:10] + base[14:], "b"), record(base + "UX", "c")]
    aligned = run_mafft(records, PROTEIN, strategy)  # validates residues itself
    assert set(aligned.ids) == {"a", "b", "c"}
    assert aligned.rows[aligned.ids.index("b")].count("-") >= 4


@pytest.mark.integration
@needs("mafft")
def test_real_mafft_nucleotides():
    records = [record("ACGTACGTTTGACA", "a"), record("ACGTACGTGACA", "b")]
    assert run_mafft(records, MoleculeType.DNA).length == 14
