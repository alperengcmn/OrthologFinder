"""HTML, Markdown, JSON and TSV output, generated from the result dictionary only."""

from __future__ import annotations

import base64
import json
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
from jinja2 import Environment, PackageLoader, StrictUndefined

from orthologfinder.errors import InputError
from orthologfinder.models import SCHEMA_VERSION
from orthologfinder.utils import json_safe
from orthologfinder.visualization import FigureInfo

HTML_ROW_LIMIT = 1000
MARKDOWN_ROW_LIMIT = 25

REFERENCES = [
    (
        "Fitch WM (1970) Distinguishing homologous from analogous proteins. "
        "Systematic Zoology 19:99-113.",
        "10.2307/2412448",
    ),
    (
        "Koonin EV (2005) Orthologs, paralogs, and evolutionary genomics. "
        "Annual Review of Genetics 39:309-338.",
        "10.1146/annurev.genet.39.073003.114725",
    ),
    (
        "Camacho C et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421.",
        "10.1186/1471-2105-10-421",
    ),
    (
        "Moreno-Hagelsieb G, Latimer K (2008) Choosing BLAST options for better detection of "
        "orthologs as reciprocal best hits. Bioinformatics 24:319-324.",
        "10.1093/bioinformatics/btm585",
    ),
    (
        "Dalquen DA, Dessimoz C (2013) Bidirectional best hits miss many orthologs in "
        "duplication-rich clades such as plants and animals. Genome Biology and Evolution "
        "5:1800-1806.",
        "10.1093/gbe/evt132",
    ),
    (
        "Remm M, Storm CEV, Sonnhammer ELL (2001) Automatic clustering of orthologs and "
        "in-paralogs from pairwise species comparisons. Journal of Molecular Biology "
        "314:1041-1052.",
        "10.1006/jmbi.2000.5197",
    ),
    (
        "Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7. "
        "Molecular Biology and Evolution 30:772-780.",
        "10.1093/molbev/mst010",
    ),
    (
        "Capra JA, Singh M (2007) Predicting functionally important residues from sequence "
        "conservation. Bioinformatics 23:1875-1882.",
        "10.1093/bioinformatics/btm270",
    ),
    (
        "Price MN, Dehal PS, Arkin AP (2010) FastTree 2 - approximately maximum-likelihood trees "
        "for large alignments. PLoS ONE 5:e9490.",
        "10.1371/journal.pone.0009490",
    ),
    (
        "Huerta-Cepas J et al. (2007) The human phylome. Genome Biology 8:R109.",
        "10.1186/gb-2007-8-6-r109",
    ),
    (
        "Cock PJA et al. (2009) Biopython: freely available Python tools for computational "
        "molecular biology and bioinformatics. Bioinformatics 25:1422-1423.",
        "10.1093/bioinformatics/btp163",
    ),
]

LIMITATIONS = [
    "Reciprocal best hits are a heuristic. Reciprocal loss of different gene copies makes "
    "paralogs look like one-to-one orthologs, and recent duplications hide true co-orthologs.",
    "Genes missing from an assembly or annotation cannot be found. The absence of a hit is not "
    "evidence of gene loss.",
    "Unequal evolutionary rates can make a paralog the best hit instead of the true ortholog.",
    "Fragmented gene models and proteins with shared domains can pass or fail the coverage "
    "thresholds for reasons unrelated to orthology.",
    "Several isoforms per gene mimic recent duplications. Supply one sequence per gene, or "
    "gene_id metadata together with the longest-isoform option.",
    "Gene trees depend on the alignment, the model, the sampled copies and the root position. "
    "A gene tree is not a species tree.",
    "Synteny decays with divergence. Missing synteny does not refute orthology, and synteny "
    "support uses neighbouring candidates that come from the same similarity search.",
    "Score weights and thresholds are configurable conventions. The composite score is not a "
    "probability, and identity, E-value and coverage are correlated.",
]

LEVELS = {
    "candidate_with_additional_evidence": (
        "candidate supported by a gene tree node or by conserved synteny, in addition to similarity"
    ),
    "rbh_candidate_only": "reciprocal best hit without additional evolutionary evidence",
    "similarity_based_candidate_only": (
        "co-ortholog candidate derived from similarity scores, without additional evidence"
    ),
    "conflicting_evidence": "the gene tree suggests that the pair is paralogous",
}

COMPONENT_FORMULAS = {
    "identity": "mean of both search directions: percent identity / 100",
    "query_coverage": "mean over directions: covered fraction of the first sequence",
    "subject_coverage": "mean over directions: covered fraction of the second sequence",
    "evalue": "min(1, max(0, -log10(E) / evalue_cap)), larger E of both directions; 1 if E = 0",
    "reciprocity": "1 for a unique RBH, 0.5 for a tied RBH, 0 otherwise",
    "alignment_quality": "alignment columns with both residues / columns with at least one residue",
    "phylogeny": "1 speciation-consistent, 0 duplication-consistent, otherwise missing",
    "synteny": "matched neighbours / smaller number of examined neighbours, otherwise missing",
}


def load_results(path: Path) -> dict[str, Any]:
    """Load ``results.json`` (or a directory that contains it)."""
    file = path / "results.json" if path.is_dir() else path
    try:
        data = json.loads(file.read_text(encoding="utf-8"))
    except OSError as exc:
        raise InputError(f"cannot read results {file}: {exc}") from exc
    except ValueError as exc:
        raise InputError(f"{file} is not valid JSON: {exc}") from exc
    if not isinstance(data, dict) or data.get("schema_version") != SCHEMA_VERSION:
        raise InputError(f"{file} was not written by a compatible OrthologFinder version")
    return data


def write_json(result: dict[str, Any], path: Path) -> None:
    """Strict JSON: NaN and infinity are rejected, missing values are null."""
    path.write_text(
        json.dumps(json_safe(result), indent=1, allow_nan=False, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def write_tables(result: dict[str, Any], folder: Path) -> list[Path]:
    """Write the main tables as TSV."""
    folder.mkdir(parents=True, exist_ok=True)

    def members(items: list[dict[str, str]]) -> str:
        return ",".join(f"{m['sequence_id']}|{m['species'].replace(' ', '_')}" for m in items)

    candidates = [
        {k: v for k, v in c.items() if k != "score_components"}
        | {f"component_{k}": v for k, v in c["score_components"].items()}
        for c in result["candidates"]
    ]
    listed = (
        "gap_percent_by_sequence",
        "identity_clusters",
        "variable_sites",
        "conservation",
        "gap_fraction",
    )
    tables: dict[str, list[dict[str, Any]]] = {
        "sequences": result["sequences"],
        "species_summary": [
            {k: v for k, v in s.items() if k != "metadata"} for s in result["species"]
        ],
        "validation_issues": result["validation"]["issues"],
        "normalization_log": result["normalization"],
        "hits": result["hits"],
        "reciprocal_best_hits": result["rbh"],
        "ortholog_candidates": candidates,
        "relationship_groups": [
            {**g, "members_a": ",".join(g["members_a"]), "members_b": ",".join(g["members_b"])}
            for g in result["relationship_groups"]
        ],
        "ortholog_groups": [
            {**g, "members": members(g["members"])} for g in result["ortholog_groups"]
        ],
        "paralog_candidates": [
            {**p, "relative_to": ",".join(p["relative_to"])} for p in result["paralogs"]
        ],
        "gene_families": [
            {
                "family_id": f["family_id"],
                "n_members": f["n_members"],
                **f["copies"],
                "members": members(f["members"]),
            }
            for f in result["gene_families"]
        ],
        "unmatched_sequences": [
            {**u, "no_best_hit_in": ",".join(u["no_best_hit_in"])} for u in result["unmatched"]
        ],
        "alignment_statistics": [
            {k: v for k, v in a.items() if k not in listed} for a in result["alignments"]
        ],
        "score_sensitivity": result["scoring"]["sensitivity"],
    }
    paths = []
    for name, rows in tables.items():
        if rows:
            path = folder / f"{name}.tsv"
            pd.DataFrame(rows).to_csv(path, sep="\t", index=False, float_format="%.6g")
            paths.append(path)
    return paths


def _count(n: int, noun: str) -> str:
    return f"{n:,} {noun}{'' if n == 1 else 's'}"


def interpretation(result: dict[str, Any]) -> list[str]:
    """Plain statements derived from the counts in the results."""
    candidates = result["candidates"]
    if not candidates:
        return [
            "No candidate pair passed the thresholds. This does not show that the species "
            "share no orthologs; consider the thresholds, divergence and completeness."
        ]
    levels = Counter(c["evidence_level"] for c in candidates)
    groups = result["ortholog_groups"]
    split = sum(g["consistency"] < 1 for g in groups)
    lines = [
        f"{len(candidates):,} cross-species candidate pairs form {len(groups):,} groups. "
        "All of them are computational candidates; none is experimentally validated."
    ]
    lines += [f"{_count(levels[k], 'pair')}: {text}." for k, text in LEVELS.items() if levels[k]]
    if split:
        lines.append(
            f"{_count(split, 'group')} with internal inconsistency: some members are not "
            "candidates of each other. Hidden paralogy, fragments or fast evolution are "
            "possible reasons; inspect such groups before using them."
        )
    ties = sum(r["status"] == "reciprocal_tied" for r in result["rbh"])
    if ties:
        lines.append(
            f"{_count(ties, 'reciprocal best hit pair')} with tied scores. All tied partners "
            "are listed, because the scores cannot decide between them."
        )
    below = sum(r["confidence"] == "below_threshold" for r in result["rbh"])
    if below:
        lines.append(
            f"{_count(below, 'reciprocal best hit')} not accepted, because identity or "
            "coverage is below the thresholds."
        )
    return lines


def _context(result: dict[str, Any], figures: list[FigureInfo]) -> dict[str, Any]:
    ranked = sorted(
        result["candidates"], key=lambda c: (-(c["composite_score"] or 0), c["candidate_id"])
    )
    rbh = Counter(r["status"] for r in result["rbh"])
    return {
        "r": result,
        "a": result["analysis"],
        "cfg": result["config"],
        "figures": figures,
        "ranked": ranked,
        "conflicts": [c for c in ranked if c["evidence_level"] == "conflicting_evidence"],
        "relationship_counts": Counter(g["relationship"] for g in result["relationship_groups"]),
        "level_counts": Counter(c["evidence_level"] for c in result["candidates"]),
        "levels": LEVELS,
        "rbh_counts": rbh,
        "n_rbh": sum(
            r["status"].startswith("reciprocal") and r["passes_thresholds"] for r in result["rbh"]
        ),
        "confidence_counts": Counter(r["confidence"] for r in result["rbh"]),
        "phylogeny_counts": Counter(c["phylogeny_status"] for c in result["candidates"]),
        "synteny_counts": Counter(c["synteny_status"] for c in result["candidates"]),
        "paralog_counts": Counter(p["category"] for p in result["paralogs"]),
        "normalization_counts": Counter(n["operation"] for n in result["normalization"]),
        "interpretation": interpretation(result),
        "limitations": LIMITATIONS,
        "references": REFERENCES,
        "formulas": COMPONENT_FORMULAS,
    }


def _number(value: Any, digits: int = 1) -> str:
    return "n/a" if value is None else f"{value:,.{digits}f}"


def _evalue(value: Any) -> str:
    return "n/a" if value is None else ("0" if value == 0 else f"{value:.1e}")


def _words(value: str) -> str:
    return value.replace("_", " ")


def _cell(value: Any) -> str:
    """Escape text for a Markdown table cell."""
    return str(value).replace("\\", "\\\\").replace("|", "\\|").replace("\n", " ")


def _render(template: str, html: bool, **context: Any) -> str:
    env = Environment(
        loader=PackageLoader("orthologfinder", "templates"),
        autoescape=html,
        undefined=StrictUndefined,
        trim_blocks=True,
        lstrip_blocks=True,
        keep_trailing_newline=True,
    )
    env.filters.update(num=_number, evalue=_evalue, words=_words, cell=_cell)
    return env.get_template(template).render(**context)


def write_html(result: dict[str, Any], figures: list[FigureInfo], path: Path) -> None:
    """Write a self-contained report; figures are embedded as PNG and linked as SVG."""
    images = {
        f.name: base64.b64encode((path.parent / f.png).read_bytes()).decode("ascii")
        for f in figures
        if f.png
    }
    path.write_text(
        _render(
            "report.html", True, images=images, limit=HTML_ROW_LIMIT, **_context(result, figures)
        ),
        encoding="utf-8",
    )


def write_markdown(result: dict[str, Any], figures: list[FigureInfo], path: Path) -> None:
    path.write_text(
        _render("report.md", False, limit=MARKDOWN_ROW_LIMIT, **_context(result, figures)),
        encoding="utf-8",
    )
