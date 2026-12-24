import copy
import json
import xml.etree.ElementTree as ET
from html.parser import HTMLParser

import pandas as pd
import pytest
from conftest import ROOT
from test_pipeline import basic  # noqa: F401  (module-scoped fixture)

from orthologfinder.errors import InputError
from orthologfinder.reporting import (
    interpretation,
    load_results,
    write_html,
    write_json,
    write_markdown,
    write_tables,
)
from orthologfinder.visualization import FIGURES, render_figures

FIXTURE = ROOT / "tests" / "fixtures" / "results.json"


@pytest.fixture(scope="module")
def result():
    """Stored result of the full example run (BLAST+, MAFFT, FastTree and GFF3)."""
    data = load_results(FIXTURE)
    data["config"]["visualization"]["dpi"] = 60
    return data


@pytest.fixture(scope="module")
def rendered(result, tmp_path_factory):
    folder = tmp_path_factory.mktemp("report")
    figures = render_figures(result, folder / "figures")
    write_html(result, figures, folder / "report.html")
    write_markdown(result, figures, folder / "report.md")
    return folder, figures


class Checker(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.links, self.stack, self.images = set(), [], [], 0

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        self.ids.add(values.get("id"))
        if tag == "a" and values["href"].startswith("#"):
            self.links.append(values["href"][1:])
        self.images += tag == "img"
        if tag not in ("meta", "img", "input", "br"):
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag


def test_all_figures_exist(rendered):
    folder, figures = rendered
    assert len(figures) == len(FIGURES) == 10
    for figure in figures:
        assert figure.unavailable == ""
        assert (folder / figure.png).read_bytes().startswith(b"\x89PNG")
        assert ET.parse(folder / figure.svg).getroot().tag.endswith("svg")


def test_html_is_complete_and_well_formed(rendered, result):
    text = (rendered[0] / "report.html").read_text(encoding="utf-8")
    checker = Checker()
    checker.feed(text)
    assert checker.stack == [] and checker.images == 10
    assert set(checker.links) <= checker.ids
    for expected in ("Reciprocal best hits", "Limitations", "do not prove", "alp_F16a",
                     result["analysis"]["timestamp"], "conflicting evidence",
                     result["analysis"]["input_files"][0]["sha256"]):  # fmt: skip
        assert expected in text


def test_html_escapes_input(rendered, result):
    folder, figures = rendered
    data = copy.deepcopy(result)
    data["candidates"][0]["query_id"] = "<script>alert(1)</script>"
    write_html(data, figures, folder / "escaped.html")
    text = (folder / "escaped.html").read_text(encoding="utf-8")
    assert "<script>alert(1)" not in text and "&lt;script&gt;alert(1)" in text


def test_markdown(rendered):
    text = (rendered[0] / "report.md").read_text(encoding="utf-8")
    for heading in ("Executive summary", "Methods", "Results", "Candidate table", "Interpretation",
                    "Limitations", "References"):  # fmt: skip
        assert f"{heading}\n" in text
    rows = [line for line in text.splitlines() if line.startswith("| OG")]
    assert len(rows) == 25
    assert {line.replace("\\|", "").count("|") for line in rows} == {11}


def test_json_roundtrip(result, tmp_path):
    write_json({**result, "extra": float("inf")}, tmp_path / "results.json")
    loaded = load_results(tmp_path)
    assert loaded.pop("extra") is None and loaded == result


def test_unreadable_results(write, tmp_path):
    for text, message in (("{", "not valid JSON"), ("[]", "compatible"), ("{}", "compatible")):
        with pytest.raises(InputError, match=message):
            load_results(write("r.json", text))
    with pytest.raises(InputError, match="cannot read"):
        load_results(tmp_path / "none")


def test_tables(result, tmp_path):
    names = {p.stem for p in write_tables(result, tmp_path)}
    assert {"ortholog_candidates", "gene_families", "paralog_candidates", "hits"} <= names
    table = pd.read_csv(tmp_path / "ortholog_candidates.tsv", sep="\t")
    assert len(table) == len(result["candidates"])
    required = {"query_species", "subject_species", "query_id", "subject_id", "identity",
                "query_coverage", "subject_coverage", "evalue", "bitscore", "reciprocal_status",
                "relationship", "evidence_summary"}  # fmt: skip
    assert required <= set(table.columns)


def test_reports_without_optional_evidence(basic, tmp_path):  # noqa: F811
    data = copy.deepcopy(basic)
    data["config"]["visualization"]["dpi"] = 60
    figures = render_figures(data, tmp_path / "figures")
    missing = {f.name: f.unavailable for f in figures if f.unavailable}
    assert set(missing) == {"conservation_profile", "gene_tree"}
    write_html(data, figures, tmp_path / "r.html")
    write_markdown(data, figures, tmp_path / "r.md")
    text = (tmp_path / "r.html").read_text(encoding="utf-8")
    assert "no statement about synteny is possible" in text and "MAFFT missing" in text


def test_empty_results(result, tmp_path):
    data = copy.deepcopy(result)
    for key in ("candidates", "hits", "rbh", "relationship_groups", "ortholog_groups", "paralogs",
                "gene_families", "alignments", "trees", "synteny"):  # fmt: skip
        data[key] = []
    data["scoring"]["sensitivity"] = []
    data["config"]["rbh"]["method"] = "rbh-only"
    figures = render_figures(data, tmp_path)
    assert all(f.unavailable for f in figures)
    write_html(data, figures, tmp_path / "r.html")
    write_markdown(data, figures, tmp_path / "r.md")
    assert "does not show that the species share no orthologs" in interpretation(data)[0]


def test_many_species_and_zero_evalues(result, tmp_path):
    data = copy.deepcopy(result)
    data["species"] += [{**data["species"][0], "species": f"Extra species{i}"} for i in range(9)]
    for f in data["gene_families"]:
        f["copies"] |= {f"Extra species{i}": 0 for i in range(9)}
    for h in data["hits"]:
        h["evalue"] = 0.0
    data["config"]["visualization"].update(max_labels=2, max_network_nodes=8)
    figures = {f.name: f for f in render_figures(data, tmp_path)}
    assert figures["evalue_distribution"].unavailable == "all E-values are reported as 0"
    assert figures["candidate_network"].png and figures["species_matrix"].png


def test_fixture_is_strict_json():
    def reject(value):
        raise AssertionError(value)

    json.loads(FIXTURE.read_text(encoding="utf-8"), parse_constant=reject)
