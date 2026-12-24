"""Whole-workflow tests against the synthetic data set, whose true history is known."""

import csv
import json

import pytest
from conftest import ROOT, needs
from generate_example_data import simulate, write_all

from orthologfinder.config import load_config
from orthologfinder.errors import InputError, ToolNotFoundError
from orthologfinder.pipeline import analyze, load_dataset

DATA = ROOT / "data"


@pytest.fixture(scope="module")
def truth():
    with (DATA / "example_metadata" / "true_relationships.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {frozenset((r["gene_a"], r["gene_b"])): r["relation"] for r in rows}


def predicted(result):
    return {frozenset((c["query_id"], c["subject_id"])) for c in result["candidates"]}


def find(result, a, b):
    return next(c for c in result["candidates"] if {c["query_id"], c["subject_id"]} == {a, b})


def test_generator_reproduces_the_shipped_files(tmp_path):
    write_all(tmp_path)
    shipped = {p.relative_to(DATA): p.read_bytes() for p in DATA.rglob("*") if p.is_file()}
    created = {p.relative_to(tmp_path): p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()}
    assert created == shipped


def test_simulation_truth_is_consistent():
    proteins, truth = simulate(1)
    genes = {g for found in proteins.values() for g in found}
    assert {g for a, b, _, _ in truth for g in (a, b)} == genes - {"alp_F19"}
    relation = {frozenset((a, b)): r for a, b, _, r in truth}
    assert relation[frozenset(("alp_F16a", "bet_F16b"))] == "paralog"
    assert relation[frozenset(("alp_F13p1", "bet_F13"))] == "ortholog"


@pytest.fixture(scope="module")
def basic(tmp_path_factory):
    """Without external programs: builtin aligner, two species, no optional evidence."""
    folder = tmp_path_factory.mktemp("basic")
    source = folder / "in"
    source.mkdir()
    for name in ("alpha", "beta"):
        (source / f"{name}.faa").write_text((DATA / f"example_sequences/{name}.faa").read_text())
    patch = pytest.MonkeyPatch()
    patch.setenv("PATH", str(folder / "nothing"))
    try:
        result = analyze(
            source, folder / "out",
            config=load_config(None, {"preprocessing": {"species_from_filename": True}}),
        )  # fmt: skip
    finally:
        patch.undo()
    return result


def test_basic_run_without_external_programs(basic, truth):
    found = predicted(basic)
    true = {p for p, r in truth.items() if r == "ortholog" and {g[:3] for g in p} == {"alp", "bet"}}
    assert true - found == {frozenset(("alp_F18", "bet_F18"))}  # the truncated gene
    assert found - true == {frozenset(("alp_F16a", "bet_F16b"))}  # reciprocal loss
    assert "builtin" in basic["search"]["engine"]
    assert len(basic["notices"]) == 4
    assert basic["alignments"] == basic["trees"] == basic["synteny"] == []
    assert {c["synteny_status"] for c in basic["candidates"]} == {"not_assessed"}


def test_basic_relationships(basic):
    assert find(basic, "alp_F01", "bet_F01")["relationship"] == "one-to-one"
    assert find(basic, "alp_F13p1", "bet_F13")["relationship"] == "many-to-one"
    assert find(basic, "alp_F14p1", "bet_F14p2")["relationship"] == "many-to-many"
    tied = find(basic, "alp_F17", "bet_F17p1")
    assert (tied["relationship"], tied["reciprocal_status"]) == ("one-to-many", "reciprocal_tied")
    assert {"species": "alpha", "sequence_id": "alp_F19", "no_best_hit_in": ["beta"]} in (
        basic["unmatched"]
    )


def test_result_is_strict_json_and_deterministic(basic):
    text = json.dumps(basic, allow_nan=False)
    assert json.loads(text) == basic


FULL = {"alignment": {"enabled": "true"}, "phylogeny": {"enabled": "true"}}


@pytest.fixture(scope="module")
def full(tmp_path_factory):
    folder = tmp_path_factory.mktemp("full")
    result = analyze(
        DATA / "example_sequences", folder, DATA / "example_metadata/species_metadata.csv",
        load_config(None, {**FULL, "search": {"engine": "blast"}}),
    )  # fmt: skip
    return result, folder


@pytest.mark.integration
@needs("blastp", "makeblastdb", "mafft", "fasttree")
class TestFullWorkflow:
    def test_candidates_match_the_known_history(self, full, truth):
        result, _ = full
        found = predicted(result)
        true = {p for p, r in truth.items()
                if r == "ortholog" and len({g[:3] for g in p}) == 2}  # fmt: skip
        assert found - true == {frozenset(("alp_F16a", "bet_F16b"))}
        assert all(any("bet_F18" in g for g in p) for p in true - found)
        assert len(true - found) == 3

    def test_false_rbh_is_exposed_by_independent_evidence(self, full):
        false = find(full[0], "alp_F16a", "bet_F16b")
        assert false["rbh_confidence"] == "high"  # RBH alone does not notice it
        assert false["phylogeny_status"] == "duplication_consistent"
        assert false["synteny_status"] == "not_conserved"
        assert false["evidence_level"] == "conflicting_evidence"
        assert false["score_band"] == "weak"
        inconsistent = [g for g in full[0]["ortholog_groups"] if g["consistency"] < 1]
        assert [g["group_id"] for g in inconsistent] == [false["group_id"]]

    def test_translocation_loses_synteny_but_stays_a_candidate(self, full):
        moved = find(full[0], "alp_F07", "gam_F07")
        assert moved["synteny_status"] == "not_conserved"
        assert moved["evidence_level"] == "rbh_candidate_only"

    def test_paralog_categories(self, full):
        found = {frozenset((p["seq_a"], p["seq_b"])): p["category"] for p in full[0]["paralogs"]}
        assert found[frozenset(("alp_F13p1", "alp_F13p2"))] == "in_paralog_candidate"
        assert found[frozenset(("gam_F16a", "gam_F16b"))] == "out_paralog_candidate"

    def test_files(self, full):
        result, folder = full
        assert (folder / "alignments" / "OG00001.aln.fasta").is_file()
        assert (folder / "trees" / "FAM00001.nwk").is_file()
        assert not list((folder / "blast").glob("db*"))
        assert all(str(folder) not in c for c in result["search"]["commands"])


@pytest.mark.integration
@needs("blastn", "makeblastdb")
def test_nucleotide_workflow(tmp_path, truth):
    off = {"alignment": {"enabled": "false"}, "phylogeny": {"enabled": "false"}}
    result = analyze(DATA / "example_cds", tmp_path, DATA / "example_metadata/cds_metadata.csv",
                     load_config(None, {**off, "search": {"engine": "blast"}}))  # fmt: skip
    assert result["analysis"]["molecule"] == "dna"
    assert result["species"][0]["gc_percent"] is not None
    found = predicted(result)
    assert len(found) > 140 and all(truth[p] == "ortholog" for p in found)


# --- small inputs and errors -----------------------------------------------------------

ONE = "MKVLAAGIVGLLLAQPSFAADTPWWCHHEEKKDDRRSTNNYYFFGGPPLLMMVVQRSTAKLE"


@pytest.fixture
def small(write, tmp_path):
    other = ONE.replace("GG", "GA")
    write("in/a.faa", f">a1 [Aus bus]\n{ONE}\n>a2 [Aus bus]\n{ONE[::-1]}\n")
    write("in/b.faa", f">b1 [Cus dus]\n{other}\n>b2 [Cus dus]\nM1K\n")
    return tmp_path / "in"


def test_invalid_sequences_stop_or_are_excluded(small, tmp_path, no_tools):
    with pytest.raises(InputError, match="--skip-invalid"):
        analyze(small, tmp_path / "out")
    config = load_config(None, {"preprocessing": {"skip_invalid": True}})
    result = analyze(small, tmp_path / "out", config=config)
    assert result["analysis"]["excluded_sequences"] == ["b2"]
    assert len(result["candidates"]) == 1
    codes = {i["code"] for i in result["validation"]["issues"]}
    assert {"species_from_header", "invalid_characters", "records_excluded"} <= codes


def test_user_gene_tree(write, tmp_path, no_tools):
    write("in/a.faa", f">a1\n{ONE}\n>a2\n{ONE[:-4]}WWWW\n")
    write("in/b.faa", f">b1\n{ONE[:-2]}WW\n")
    write("in/c.faa", f">c1\n{ONE[2:]}\n")
    config = load_config(None, {"preprocessing": {"species_from_filename": True}})
    tree = write("t.nwk", "((a1:1,b1:1)1:3,('a2|a':1,c1:1)1:3,zz:9);")
    result = analyze(tmp_path / "in", tmp_path / "out", config=config, gene_trees=[tree])
    assert result["trees"][0]["source"] == "user tree t.nwk"
    assert find(result, "a1", "c1")["phylogeny_status"] == "duplication_consistent"
    bad = write("u.nwk", "(x:1,y:1,z:1);")
    with pytest.raises(InputError, match="fewer than three tips"):
        analyze(tmp_path / "in", tmp_path / "out", config=config, gene_trees=[bad])


def test_shared_ids_need_qualified_tips(write, tmp_path, no_tools):
    write("in/a.faa", f">x\n{ONE}\n")
    write("in/b.faa", f">x\n{ONE}\n")
    config = load_config(None, {"preprocessing": {"species_from_filename": True}})
    result = analyze(tmp_path / "in", tmp_path / "out", config=config)
    assert result["candidates"][0]["query_id"] == result["candidates"][0]["subject_id"] == "x"
    tree = write("t.nwk", "(x:1,y:1,z:1);")
    with pytest.raises(InputError, match="several species"):
        analyze(tmp_path / "in", tmp_path / "out", config=config, gene_trees=[tree])


@pytest.mark.parametrize("section", ["alignment", "phylogeny"])
def test_required_but_missing_tools(small, tmp_path, no_tools, section):
    with pytest.raises(ToolNotFoundError):
        analyze(small, tmp_path / "out", config=load_config(None, {section: {"enabled": "true"}}))


def test_input_errors(write, small, tmp_path, no_tools):
    skip = {"preprocessing": {"skip_invalid": True}}
    config = load_config(None, skip)
    with pytest.raises(InputError, match="at least two species"):
        analyze(small / "a.faa", tmp_path / "out")
    gff = write("a.gff3", "c\tx\tgene\t1\t5\t.\t+\t.\tID=a1\n")
    with pytest.raises(InputError, match="species without sequences"):
        analyze(small, tmp_path / "out", config=config, gff={"Nobody": gff})
    with pytest.raises(InputError, match="no GFF3 file"):
        analyze(small, tmp_path / "out",
                config=load_config(None, {**skip, "synteny": {"enabled": "true"}}))  # fmt: skip
    write("in/sub/a.faa", ">z\nMK\n")
    with pytest.raises(InputError, match="unique names"):
        analyze(small, tmp_path / "out")


def test_unassigned_species_cannot_be_skipped(write, tmp_path):
    write("in/a.faa", ">a\nMKV\n")
    with pytest.raises(InputError, match="no species"):
        load_dataset(tmp_path / "in", None,
                     load_config(None, {"preprocessing": {"skip_invalid": True}}))  # fmt: skip


def test_isoform_handling(write, tmp_path):
    write("in/a.faa", f">a1\n{ONE}\n>a2\n{ONE[:30]}\n")
    meta = write("m.csv", "sequence_id,species,gene_id\na1,Aus,g\na2,Aus,g\n")
    plain = load_dataset(tmp_path / "in", meta, load_config())
    assert "multiple_isoforms" in {i.code for i in plain.validation.issues}
    config = load_config(None, {"preprocessing": {"longest_isoform": True}})
    assert [r.original_id for r in load_dataset(tmp_path / "in", meta, config).records] == ["a1"]
    bare = write("n.csv", "sequence_id,species\na1,Aus\na2,Aus\n")
    codes = {i.code for i in load_dataset(tmp_path / "in", bare, config).validation.issues}
    assert "no_gene_ids" in codes


def test_target_limit_is_reported(small, tmp_path, no_tools):
    config = load_config(None, {"preprocessing": {"skip_invalid": True},
                                "search": {"max_target_seqs": 1}})  # fmt: skip
    assert "max_target_seqs" in " ".join(analyze(small, tmp_path / "o", config=config)["notices"])
