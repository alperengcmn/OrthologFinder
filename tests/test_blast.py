import subprocess
from pathlib import Path

import pytest
from conftest import hsp, needs, record

from orthologfinder import blast as blast_module
from orthologfinder.blast import BlastBackend, parse_tabular
from orthologfinder.config import SearchConfig
from orthologfinder.errors import ConfigError, InputError, ToolExecutionError, ToolNotFoundError
from orthologfinder.models import MoleculeType
from orthologfinder.similarity import (
    BuiltinBackend,
    interval_union,
    passes_thresholds,
    summarize_hsps,
)

LINE = "q1\ts1\t87.5\t80\t10\t1\t11\t90\t21\t100\t1e-30\t120.5\n"


def test_parse_standard_line_and_comments():
    (item,) = parse_tabular(["# BLASTP 2.12.0+\n", "\n", LINE])
    assert (item.query, item.subject, item.pident, item.length) == ("q1", "s1", 87.5, 80)
    assert (item.mismatch, item.gapopen, item.qstart, item.qend) == (10, 1, 11, 90)
    assert (item.sstart, item.send, item.evalue, item.bitscore) == (21, 100, 1e-30, 120.5)


def test_parse_custom_column_order():
    fields = ("bitscore", "qlen", *[f for f in blast_module.TABULAR_FIELDS if f != "bitscore"])
    values = LINE.strip().split("\t")
    (item,) = parse_tabular(["\t".join(["120.5", "200", *values[:-1]])], fields)
    assert item.bitscore == 120.5 and item.query == "q1"


@pytest.mark.parametrize(
    "line",
    ["a\tb\n", LINE.replace("87.5", "high"), LINE.replace("120.5", "nan"),
     LINE.replace("\t80\t", "\t0\t")],
)  # fmt: skip
def test_malformed_lines_name_the_line(line):
    with pytest.raises(ToolExecutionError, match="line 2"):
        parse_tabular([LINE, line])


def test_missing_fields():
    with pytest.raises(ConfigError, match="bitscore"):
        parse_tabular([], blast_module.TABULAR_FIELDS[:-1])


@pytest.mark.parametrize(
    ("intervals", "expected"),
    [([(1, 10)], 10), ([(1, 10), (5, 15)], 15), ([(1, 10), (21, 30)], 20), ([(10, 1)], 10),
     ([(1, 30), (5, 9)], 30), ([(1, 5), (6, 10)], 10), ([], 0)],
)  # fmt: skip
def test_interval_union(intervals, expected):
    assert interval_union(intervals) == expected
    positions = {p for a, b in intervals for p in range(min(a, b), max(a, b) + 1)}
    assert len(positions) == expected  # independent definition


def test_query_and_subject_coverage_are_independent():
    (item,) = summarize_hsps([hsp(qstart=1, qend=50, sstart=1, send=50)], {"q": 50, "s": 200})
    assert item.query_coverage == 100 and item.subject_coverage == 25


def test_coverage_is_not_alignment_length():
    # 60 alignment columns, but only 50 query residues are aligned (10 gap columns)
    (item,) = summarize_hsps([hsp(length=60, qend=50, send=60)], {"q": 100, "s": 100})
    assert item.alignment_length == 60
    assert item.query_coverage == 50 and item.subject_coverage == 60


def test_multiple_hsps_are_merged():
    parts = [
        hsp(qstart=1, qend=50, sstart=1, send=50, pident=100, bitscore=100, evalue=1e-30),
        hsp(qstart=41, qend=90, sstart=61, send=110, pident=50, bitscore=60, evalue=1e-10),
    ]
    (item,) = summarize_hsps(parts, {"q": 100, "s": 200})
    assert item.query_coverage == 90 and item.subject_coverage == 50
    assert item.pident == 75 and item.n_hsps == 2
    assert (item.bitscore, item.evalue) == (100, 1e-30)


def test_only_the_strand_of_the_best_hsp_counts():
    parts = [hsp(sstart=50, send=1, bitscore=90), hsp(qstart=51, qend=100, bitscore=80)]
    (item,) = summarize_hsps(parts, {"q": 100, "s": 100})
    assert item.n_hsps == 1 and item.query_coverage == 50 and item.sstart == 50


def test_unknown_sequence_is_an_error():
    with pytest.raises(InputError, match="unknown sequence"):
        summarize_hsps([hsp()], {"q": 10})


def test_thresholds():
    config = SearchConfig(min_identity=80, min_query_coverage=50, min_subject_coverage=50)
    (item,) = summarize_hsps([hsp()], {"q": 100, "s": 100})
    assert passes_thresholds(item, config)
    config.min_subject_coverage = 51
    assert not passes_thresholds(item, config)


@pytest.fixture
def fake_blast(monkeypatch):
    """Replace the external programs by a deterministic stand-in."""
    calls: list[list[str]] = []

    def run(command, package):
        calls.append(list(command))
        if "-query" in command:
            query = Path(command[command.index("-query") + 1])
            keys = [x[1:] for x in query.read_text().split() if x.startswith(">")]
            line = f"{keys[0]}\t{keys[0]}\t100\t4\t0\t0\t1\t4\t1\t4\t1e-9\t50\n"
            Path(command[command.index("-out") + 1]).write_text(line)
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast_module, "require_tool", lambda names, package: names[0])
    monkeypatch.setattr(blast_module, "tool_version", lambda names, args: "fake 1.0")
    monkeypatch.setattr(blast_module, "run_tool", run)
    return calls


def test_backend_commands(fake_blast, tmp_path):
    config = SearchConfig(threads=3, max_target_seqs=7, evalue=1e-8, outfmt=7)
    backend = BlastBackend("blastp", config, tmp_path)
    records = [record("MKVL", "gi|1|x", key="SEQ1")]
    (item,) = backend.search(records, records)
    backend.search(records, records)
    assert item.query == "SEQ1"
    assert sum(c[0] == "makeblastdb" for c in fake_blast) == 1  # database is reused
    search = fake_blast[1]
    for option, value in {"-evalue": "1e-08", "-max_target_seqs": "7", "-num_threads": "1",
                          "-seg": "yes", "-soft_masking": "true"}.items():  # fmt: skip
        assert search[search.index(option) + 1] == value
    assert "-use_sw_tback" in search
    assert search[search.index("-outfmt") + 1].startswith("7 qseqid sseqid")


def test_queries_are_shared_between_processes(fake_blast, tmp_path):
    backend = BlastBackend("blastp", SearchConfig(threads=2), tmp_path)
    records = [record("MKVL", f"s{i}") for i in range(5)]
    hsps = backend.search(records, records, "x")
    assert [h.query for h in hsps] == ["s0", "s2"]  # the stand-in reports one hit per process
    assert len(fake_blast) == 3 and (tmp_path / "x.tsv").is_file()
    assert not list(tmp_path.glob("x.part*.tsv"))
    without = BlastBackend(
        "blastp", SearchConfig(threads=2, smith_waterman_traceback=False), tmp_path / "b"
    )
    assert without.options()[without.options().index("-num_threads") + 1] == "2"


@pytest.mark.integration
@needs("blastp", "makeblastdb")
def test_real_blastp_does_not_depend_on_threads(tmp_path):
    from generate_example_data import simulate

    proteins, _ = simulate(5)
    queries = [record(s, n) for n, s in proteins["alpha"].items()]
    subjects = [record(s, n) for n, s in proteins["gamma"].items()]
    found = [
        BlastBackend("blastp", SearchConfig(threads=n), tmp_path / str(n)).search(queries, subjects)
        for n in (1, 2, 3)
    ]
    assert found[0] == found[1] == found[2] and len(found[0]) > 25


def test_blastn_options(fake_blast, tmp_path):
    backend = BlastBackend("blastn", SearchConfig(soft_masking=False), tmp_path)
    options = backend.options()
    assert options[-4:] == ["-task", "blastn", "-dust", "no"] and "-use_sw_tback" not in options
    backend.make_database([record("ACGT")])
    assert fake_blast[0][fake_blast[0].index("-dbtype") + 1] == "nucl"


def test_missing_output_file_is_an_error(fake_blast, tmp_path, monkeypatch):
    backend = BlastBackend("blastp", SearchConfig(), tmp_path)
    monkeypatch.setattr(blast_module, "run_tool", lambda c, p: None)
    with pytest.raises(ToolExecutionError, match="without writing"):
        backend.search([record("MKVL")], [record("MKVL")])


def test_missing_program_gives_install_hint(no_tools, tmp_path):
    with pytest.raises(ToolNotFoundError, match="conda install"):
        BlastBackend("blastp", SearchConfig(), tmp_path)
    with pytest.raises(ConfigError, match="unsupported"):
        BlastBackend("tblastx", SearchConfig(), tmp_path)


# --- builtin engine --------------------------------------------------------------------

PROTEIN = "MKVLAAGIVGLLLAQPSFAADTPWWCHHEEKKDDRRSTNNYYFFGGPPLLMMVVQRSTAKLE"


def test_builtin_identical_protein():
    backend = BuiltinBackend(MoleculeType.PROTEIN, SearchConfig())
    (item,) = backend.search([record(PROTEIN, "q")], [record(PROTEIN, "s")])
    assert item.pident == 100 and (item.qstart, item.qend) == (1, len(PROTEIN))
    assert item.gapopen == item.mismatch == 0


def test_builtin_counts_mismatches_and_gaps():
    changed = PROTEIN[:20] + PROTEIN[23:40] + "W" + PROTEIN[41:]
    backend = BuiltinBackend(MoleculeType.PROTEIN, SearchConfig())
    (item,) = backend.search([record(PROTEIN, "q")], [record(changed, "s")])
    assert (item.length, item.mismatch, item.gapopen) == (len(PROTEIN), 1, 1)
    assert item.pident == pytest.approx(100 * (len(PROTEIN) - 4) / len(PROTEIN))


def test_builtin_minus_strand_coordinates():
    dna = "ACGATCGATTTAGCGCGATATATCGCGGCTATTCGAGGACTTACGACTATTATCG"
    from Bio.Seq import reverse_complement

    subject = "TTTTT" + str(reverse_complement(dna))
    backend = BuiltinBackend(MoleculeType.DNA, SearchConfig())
    (item,) = backend.search([record(dna, "q")], [record(subject, "s")])
    assert (item.sstart, item.send) == (len(subject), 6) and item.pident == 100


def test_builtin_filters_and_limits(monkeypatch):
    backend = BuiltinBackend(MoleculeType.PROTEIN, SearchConfig(max_target_seqs=1))
    subjects = [record(PROTEIN, "s1"), record(PROTEIN[:50], "s2"), record("WWWW", "s3")]
    assert [h.subject for h in backend.search([record(PROTEIN, "q")], subjects)] == ["s1"]
    monkeypatch.setattr(BuiltinBackend, "MAX_CELLS", 10)
    with pytest.raises(InputError, match="too large"):
        backend.search(subjects, subjects)


@pytest.mark.integration
@needs("blastp", "makeblastdb")
def test_real_blastp_agrees_with_builtin(tmp_path):
    changed = PROTEIN[:20] + PROTEIN[23:]
    queries, subjects = [record(PROTEIN, "q|1", key="K1")], [record(changed, "s", key="K2")]
    config = SearchConfig(soft_masking=False)
    (real,) = BlastBackend("blastp", config, tmp_path).search(queries, subjects)
    (own,) = BuiltinBackend(MoleculeType.PROTEIN, config).search(queries, subjects)
    assert (real.query, real.subject) == ("K1", "K2")
    assert (real.length, real.gapopen, real.qstart, real.qend) == (
        own.length, own.gapopen, own.qstart, own.qend)  # fmt: skip
    assert real.pident == pytest.approx(own.pident, abs=0.01)


@pytest.mark.integration
@needs("blastn", "blastx", "makeblastdb")
def test_real_blastn_and_blastx(tmp_path):
    dna = "ATGAAAGTTCTGGCTGCTGGTATTGTTGGTCTGCTGCTGGCTCAGCCGTCTTTCGCTGCTGATACCCCGTGGTGG"
    protein = "MKVLAAGIVGLLLAQPSFAADTPWW"
    (nucleotide,) = BlastBackend("blastn", SearchConfig(), tmp_path / "n").search(
        [record(dna, "q")], [record(dna, "s")]
    )
    assert nucleotide.pident == 100 and nucleotide.length == len(dna)
    hits = BlastBackend("blastx", SearchConfig(soft_masking=False), tmp_path / "x").search(
        [record(dna, "q")], [record(protein, "s")]
    )
    (item,) = summarize_hsps(hits, {"q": len(dna), "s": len(protein)})
    assert item.query_coverage == pytest.approx(100) and item.subject_coverage == 100
