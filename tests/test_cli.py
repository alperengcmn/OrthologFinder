import json
import shutil

import pandas as pd
import pytest
from conftest import ROOT, needs
from typer.testing import CliRunner

from orthologfinder import __version__, cli
from orthologfinder.errors import InputError

FIXTURE = ROOT / "tests" / "fixtures" / "results.json"
ONE = "MKVLAAGIVGLLLAQPSFAADTPWWCHHEEKKDDRRSTNNYYFFGGPPLLMMVVQRSTAKLE"
runner = CliRunner()


def invoke(*args, code=0):
    result = runner.invoke(cli.app, [str(a) for a in args])
    if result.exception and not isinstance(result.exception, SystemExit):
        raise result.exception
    assert result.exit_code == code, result.output
    return result.output


@pytest.fixture
def data(write, tmp_path):
    write("in/a.faa", f">a1\n{ONE}\n>a2\n{ONE[::-1]}\n")
    write("in/b.faa", f">b1\n{ONE.replace('GG', 'GA')}\n")
    write("meta.csv", "file,species\na.faa,Aus bus\nb.faa,Cus dus\n")
    return tmp_path


def test_help_and_version():
    assert __version__ in invoke("--version")
    text = invoke("--help")
    for command in ("analyze", "validate", "blast", "rbh", "align", "tree", "report"):
        assert command in text
    assert "do not prove orthology" in " ".join(text.replace("│", " ").split())


def test_config_and_tools(no_tools, write):
    from orthologfinder.config import load_config

    load_config(write("c.yaml", invoke("config")))
    assert "not installed" in invoke("tools")


def test_validate(data, write):
    out = data / "v"
    text = invoke("validate", "-i", data / "in", "-m", data / "meta.csv", "-o", out)
    assert "3 protein sequences" in text and (out / "sequences.tsv").is_file()
    bad = write("bad/x.faa", ">a\nMK1\n>a\n\n")
    text = invoke("validate", "-i", bad, "--species-from-filename", code=3)
    assert "invalid protein characters" in text and "empty" in text and "occurs 2 times" in text


def test_analyze_and_report(data, no_tools):
    out = data / "out"
    text = invoke("analyze", "-i", data / "in", "-m", data / "meta.csv", "-o", out, "--identity",
                  40, "--coverage", 60, "--subject-coverage", 50, "--evalue", 1e-6, "--threads", 2,
                  "--no-figures", "--method", "rbh")  # fmt: skip
    assert "computational candidates" in " ".join(text.split())
    result = json.loads((out / "results.json").read_text())
    search = result["config"]["search"]
    assert (search["min_identity"], search["min_query_coverage"]) == (40, 60)
    assert (search["min_subject_coverage"], search["evalue"]) == (50, 1e-6)
    assert "disabled with --no-figures" in (out / "report.html").read_text(encoding="utf-8")
    stale = out / "tables" / "old.tsv"
    stale.write_text("x")
    invoke("analyze", "-i", data / "in", "-m", data / "meta.csv", "-o", out, "--no-figures",
           "--method", "rbh-only")  # fmt: skip
    assert not stale.exists()
    assert "not assessed" in (out / "report.html").read_text(encoding="utf-8")


def test_report_command(tmp_path):
    shutil.copy(FIXTURE, tmp_path / "results.json")
    invoke("report", "-i", tmp_path, "-o", tmp_path / "new")
    assert (tmp_path / "new" / "report.html").is_file()
    assert (tmp_path / "new" / "figures" / "gene_tree.svg").is_file()


def test_rbh_command(data, no_tools):
    out = data / "rbh.tsv"
    assert "1 reciprocal best hit" in invoke("rbh", "-i", data / "in", "-m", data / "meta.csv",
                                             "-o", out)  # fmt: skip
    assert pd.read_csv(out, sep="\t").loc[0, "status"] == "reciprocal_unique"
    with pytest.raises(InputError, match="two species"):
        invoke("rbh", "-i", data / "in" / "a.faa", "-m", data / "meta.csv", "-o", out)


def test_align_existing_alignment(write, tmp_path, no_tools):
    path = write("x.fa", ">a\nMK-VL\n>b\nMRAVL\n")
    assert "alignment length" in invoke("align", "-i", path, "--aligned", "-o", tmp_path / "al")
    sites = pd.read_csv(tmp_path / "al" / "variable_sites.tsv", sep="\t")
    assert sites["position"].tolist() == [2]


def test_tree_from_newick(write, tmp_path):
    path = write("t.nwk", "((a:1,b:1)90:1,(c:1,d:4)80:1);")
    out = tmp_path / "rooted.nwk"
    text = invoke("tree", "--newick", path, "-o", out)
    assert "0.80" in text and "not a species tree" in text and out.is_file()
    for args in ([], ["--newick", path, "-i", path]):
        with pytest.raises(InputError, match="either"):
            invoke("tree", *args)


def test_blast_command_input_checks(write, tmp_path):
    dna, protein = write("n.fna", ">n\nACGTACGTACGT\n"), write("p.faa", f">p\n{ONE}\n")
    for program, query, subject, message in (
        ("tblastn", protein, dna, "unknown program"),
        ("blastn", protein, dna, "needs nucleotide"),
        ("blastp", dna, protein, "needs protein"),
        ("blastp", protein, write("bad.faa", f">p\n{ONE}1\n"), "invalid protein"),
    ):
        with pytest.raises(InputError, match=message):
            invoke("blast", "-q", query, "-s", subject, "-p", program, "-o", tmp_path / "x.tsv")


def test_gff_option_format():
    with pytest.raises(InputError, match="Species name=file"):
        cli._parse_gff_options(["nonsense"])
    assert list(cli._parse_gff_options(["Aus_bus=x.gff"])) == ["Aus bus"]


@pytest.mark.parametrize(
    ("args", "code"),
    [
        (["analyze", "-i", "/nonexistent"], 3),
        (["align", "-i", "PATH", "-o", "OUT"], 4),
        (["analyze", "--nope"], 2),
        (["tools"], 0),
    ],
)
def test_exit_codes(monkeypatch, write, no_tools, tmp_path, args, code, capsys):
    path = write("x.fa", ">a\nMKVLW\n>b\nMKVLL\n")
    names = {"PATH": str(path), "OUT": str(tmp_path / "o")}
    monkeypatch.setattr("sys.argv", ["orthologfinder", *(names.get(a, a) for a in args)])
    with pytest.raises(SystemExit) as info:
        cli.main()
    assert (info.value.code or 0) == code


@pytest.mark.integration
@needs("blastp", "blastx", "makeblastdb")
def test_real_blast_command(data, write):
    out = data / "hits.tsv"
    text = invoke("--verbose", "blast", "-q", data / "in" / "a.faa", "-s", data / "in" / "b.faa",
                  "-o", out)  # fmt: skip
    assert "1 of 1" in text
    table = pd.read_csv(out, sep="\t")
    assert (table.loc[0, "query"], table.loc[0, "subject"]) == ("a1", "b1")


@pytest.mark.integration
@needs("mafft", "fasttree")
def test_real_align_and_tree(write, tmp_path):
    path = write("x.faa", f">a|1\n{ONE}\n>b\n{ONE[:20]}{ONE[24:]}\n>c\n{ONE[:-5]}WWWWW\n")
    invoke("align", "-i", path, "-o", tmp_path / "al", "--strategy", "linsi")
    out = tmp_path / "t.nwk"
    invoke("tree", "-i", tmp_path / "al" / "alignment.fasta", "-o", out)
    assert "a|1" in out.read_text()
