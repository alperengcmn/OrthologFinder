"""Analysis workflow. Produces one plain dictionary that every output is generated from."""

from __future__ import annotations

import os
import platform
import shutil
import sys
from collections import defaultdict
from collections.abc import Callable, Mapping
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

from orthologfinder import __version__
from orthologfinder.alignment import Alignment, run_mafft
from orthologfinder.blast import BlastBackend
from orthologfinder.classification import Classification, classify, gene_families
from orthologfinder.config import AnalysisConfig, SearchConfig
from orthologfinder.conservation import (
    conservation_profile,
    gap_distribution,
    identity_clusters,
    pair_alignment_quality,
)
from orthologfinder.errors import InputError
from orthologfinder.metadata import Metadata, assign_species, load_metadata
from orthologfinder.models import (
    SCHEMA_VERSION,
    Candidate,
    Hit,
    MoleculeType,
    RBHResult,
    SequenceRecord,
)
from orthologfinder.parser import discover_fasta, parse_many
from orthologfinder.phylogeny import (
    FASTTREE_NAMES,
    TreeEvidence,
    fasttree_available,
    pair_evidence,
    parse_newick,
    prune_to,
    read_newick,
    rename_tips,
    run_fasttree,
    tip_names,
    to_newick,
    tree_summary,
)
from orthologfinder.preprocessing import (
    NormalizationStep,
    normalize_records,
    select_longest_isoforms,
)
from orthologfinder.rbh import find_rbh
from orthologfinder.scoring import score_candidates, sensitivity_analysis
from orthologfinder.sequence_stats import composition_table, sequence_table, species_summary
from orthologfinder.similarity import (
    BuiltinBackend,
    SimilarityBackend,
    passes_thresholds,
    summarize_hsps,
)
from orthologfinder.synteny import GeneOrder, assess_pair, parse_gff
from orthologfinder.utils import external_tool_status, find_tool, json_safe, require_tool, sha256
from orthologfinder.validation import Issue, ValidationReport, validate_records

Progress = Callable[[str], None]
HitsByPair = dict[tuple[str, str], list[Hit]]


def _silent(_: str) -> None:
    return None


@dataclass
class Dataset:
    """Validated, normalised input."""

    records: list[SequenceRecord]
    molecule: MoleculeType
    validation: ValidationReport
    normalization: list[NormalizationStep]
    metadata: Metadata
    files: list[Path]
    excluded: list[str] = field(default_factory=list)

    @property
    def species(self) -> list[str]:
        return sorted({r.species for r in self.records})

    def of_species(self, name: str) -> list[SequenceRecord]:
        return [r for r in self.records if r.species == name]


def load_dataset(
    input_path: Path, metadata_path: Path | None, config: AnalysisConfig, strict: bool = True
) -> Dataset:
    """Read, validate and normalise the input.

    With ``strict``, validation errors raise :class:`InputError` listing the problems,
    unless ``preprocessing.skip_invalid`` allows excluding the affected records.
    """
    files = discover_fasta(input_path)
    names = [f.name for f in files]
    repeated = sorted({n for n in names if names.count(n) > 1})
    if repeated:
        raise InputError(f"input files must have unique names; repeated: {', '.join(repeated)}")
    records = parse_many(files)
    metadata = load_metadata(metadata_path) if metadata_path else Metadata()
    prep = config.preprocessing
    species_issues = assign_species(records, metadata, prep.species_from_filename)
    molecule = None if prep.molecule == "auto" else MoleculeType(prep.molecule)
    report = validate_records(records, molecule)
    report.issues = species_issues + report.issues
    excluded: list[str] = []
    if not report.is_valid:
        fatal = [i for i in report.errors if not i.key]
        if strict and (fatal or not prep.skip_invalid):
            shown = "\n".join(f"  {i}" for i in report.errors[:20])
            more = len(report.errors) - 20
            raise InputError(
                f"input validation found {len(report.errors)} error(s):\n{shown}"
                + (f"\n  ... and {more} more" if more > 0 else "")
                + ("" if fatal else "\nUse --skip-invalid to exclude the affected sequences.")
            )
        invalid = report.invalid_keys
        excluded = [r.original_id for r in records if r.key in invalid]
        records = [r for r in records if r.key not in invalid]
        report.issues.append(
            Issue("info", "records_excluded", f"{len(excluded)} invalid sequence(s) excluded")
        )
    log = normalize_records(records, report.molecule)
    if prep.longest_isoform:
        if not any(r.gene_id for r in records):
            report.issues.append(
                Issue(
                    "warning",
                    "no_gene_ids",
                    "longest_isoform is set, but the metadata has no gene_id for any sequence",
                )
            )
        records, isoform_log = select_longest_isoforms(records)
        log.extend(isoform_log)
    else:
        per_gene: dict[tuple[str, str], int] = defaultdict(int)
        for r in records:
            if r.gene_id:
                per_gene[r.species, r.gene_id] += 1
        several = sum(n > 1 for n in per_gene.values())
        if several:
            report.issues.append(
                Issue(
                    "warning",
                    "multiple_isoforms",
                    f"{several} gene(s) have several sequences; isoforms can look like "
                    "in-paralogs (consider --longest-isoform)",
                )
            )
    return Dataset(records, report.molecule, report, log, metadata, files, excluded)


def make_backend(molecule: MoleculeType, config: SearchConfig, workdir: Path) -> SimilarityBackend:
    """Select the search engine. ``auto`` prefers BLAST+ and falls back to the builtin one."""
    program = "blastn" if molecule.is_nucleotide else "blastp"
    installed = find_tool([program]) and find_tool(["makeblastdb"])
    if config.engine == "blast" or (config.engine == "auto" and installed):
        return BlastBackend(program, config, workdir)
    return BuiltinBackend(molecule, config)


def search_all(
    dataset: Dataset,
    backend: SimilarityBackend,
    include_within: bool,
    progress: Progress = _silent,
) -> HitsByPair:
    """Search every ordered species pair and, optionally, each species against itself."""
    lengths = {r.key: len(r) for r in dataset.records}
    hits: HitsByPair = {}
    for i, a in enumerate(dataset.species, start=1):
        for j, b in enumerate(dataset.species, start=1):
            if a == b and not include_within:
                continue
            progress(f"Searching {a} against {b}")
            hsps = backend.search(dataset.of_species(a), dataset.of_species(b), f"{i}_vs_{j}")
            hits[a, b] = summarize_hsps(hsps, lengths)
    return hits


def run_rbh(dataset: Dataset, hits: HitsByPair, config: AnalysisConfig) -> list[RBHResult]:
    results = []
    names = dataset.species
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            results.extend(find_rbh(a, b, hits[a, b], hits[b, a], config.search, config.rbh))
    return results


def _wanted(setting: str, available: bool) -> bool:
    return setting == "true" or (setting == "auto" and available)


def _prepare_output(output: Path) -> None:
    """Create the output directory, clearing generated files of a previous run only."""
    output.mkdir(parents=True, exist_ok=True)
    if (output / "results.json").is_file():
        for name in ("blast", "tables", "figures", "alignments", "trees"):
            shutil.rmtree(output / name, ignore_errors=True)


def analyze(
    input_path: Path,
    output: Path,
    metadata_path: Path | None = None,
    config: AnalysisConfig | None = None,
    gff: Mapping[str, Path] | None = None,
    gene_trees: list[Path] | None = None,
    progress: Progress = _silent,
) -> dict[str, Any]:
    """Run the complete workflow and return the result dictionary (also the JSON content).

    Alignments, trees and raw BLAST output are written below ``output``; tables, figures
    and reports are generated from the returned dictionary by other modules.
    """
    config = (config or AnalysisConfig()).validate()
    align = _wanted(config.alignment.enabled, find_tool(["mafft"]) is not None)
    build_trees = _wanted(config.phylogeny.enabled, fasttree_available())
    if align:
        require_tool(["mafft"], "MAFFT")
    if config.phylogeny.enabled == "true" and not gene_trees:
        require_tool(FASTTREE_NAMES, "FastTree")
        if not align:
            raise InputError("phylogeny needs alignments; enable the alignment step (MAFFT)")

    progress("Reading and validating sequences")
    dataset = load_dataset(input_path, metadata_path, config)
    if len(dataset.species) < 2:
        raise InputError(
            f"ortholog detection needs at least two species; found: {', '.join(dataset.species)}"
        )
    annotations = {**dataset.metadata.gff_files, **(gff or {})}
    unknown = sorted(set(annotations) - set(dataset.species))
    if unknown:
        raise InputError(f"GFF given for species without sequences: {', '.join(unknown)}")
    synteny_on = _wanted(config.synteny.enabled, bool(annotations))
    if synteny_on and not annotations:
        raise InputError("synteny is enabled but no GFF3 file was given")
    loci = {s: parse_gff(p) for s, p in annotations.items()} if synteny_on else {}

    _prepare_output(output)
    notices: list[str] = []
    backend = make_backend(dataset.molecule, config.search, output / "blast")
    if isinstance(backend, BuiltinBackend):
        notices.append(
            "The builtin aligner was used instead of BLAST+. E-values are approximate and not "
            "comparable with BLAST+ E-values."
        )
    include_within = config.rbh.method == "rbh"
    hits = search_all(dataset, backend, include_within, progress)
    notices.extend(_truncation_notice(hits, config.search))
    for database in (output / "blast").glob("db*"):
        database.unlink()

    progress("Identifying reciprocal best hits")
    rbh_results = run_rbh(dataset, hits, config)
    species_of = {r.key: r.species for r in dataset.records}
    classes = classify(rbh_results, hits, species_of, config.search, include_within)
    families = gene_families((h for group in hits.values() for h in group), config.search)
    family_of = {m: f"FAM{n:05d}" for n, fam in enumerate(families, start=1) for m in fam}

    labels = _labels(dataset.records)
    user_trees = [_load_user_tree(p, dataset.records) for p in gene_trees or []]
    alignments: dict[str, Alignment] = {}
    if align:
        alignments, skipped = _align_families(families, dataset, config, progress)
        if skipped:
            notices.append(
                f"{skipped} gene families were not aligned because of alignment.max_families or "
                "alignment.max_sequences."
            )
    else:
        notices.append("No multiple sequence alignments: MAFFT is not installed or disabled.")
    trees = _tree_evidence(
        classes.candidates,
        families,
        alignments,
        user_trees,
        build_trees,
        species_of,
        labels,
        dataset.molecule,
        config,
        output,
        progress,
    )
    if not trees:
        notices.append("No gene tree evidence: no family could be assessed with a tree.")
    synteny = _synteny_evidence(classes.candidates, loci, dataset, family_of, config)
    if not synteny_on:
        notices.append("No synteny evidence: no GFF3 annotation was given or the step is disabled.")
    alignment_results = _alignment_results(
        classes, alignments, family_of, dataset, labels, config, output
    )
    score_candidates(classes.candidates, config.scoring)
    sensitivity = sensitivity_analysis(classes.candidates, config.scoring)

    progress("Collecting results")
    by_key = {r.key: r for r in dataset.records}
    ident = {k: r.original_id for k, r in by_key.items()}
    result = {
        "schema_version": SCHEMA_VERSION,
        "software": {"name": "OrthologFinder", "version": __version__},
        "analysis": _analysis_metadata(dataset, input_path, metadata_path, annotations, gene_trees),
        "config": config.to_dict(),
        "notices": notices,
        "species": _species_rows(dataset),
        "validation": dataset.validation.to_dict(),
        "normalization": [s.to_dict() for s in dataset.normalization],
        "sequences": [
            {"internal_key": r.key, **row}
            for r, row in zip(
                dataset.records,
                sequence_table(dataset.records, dataset.molecule).to_dict("records"),
                strict=True,
            )
        ],
        "composition": (
            []
            if dataset.molecule.is_nucleotide
            else composition_table(dataset.records).to_dict("records")
        ),
        "search": {
            "engine": backend.name,
            "engine_version": backend.version,
            "commands": [
                c.replace(str(output) + os.sep, "") for c in getattr(backend, "commands", [])
            ],
            "runs": [
                {
                    "query_species": a,
                    "subject_species": b,
                    "hits": len(group),
                    "hits_passing_thresholds": sum(
                        passes_thresholds(h, config.search) for h in group
                    ),
                }
                for (a, b), group in hits.items()
            ],
        },
        "hits": [
            _hit_row(h, a, b, ident, config.search)
            for (a, b), group in hits.items()
            for h in group
            if h.query != h.subject
        ],
        "rbh": [rbh_row(r, ident) for r in rbh_results],
        "unmatched": _unmatched(dataset, rbh_results),
        "candidates": [_candidate_row(c, ident) for c in classes.candidates],
        "relationship_groups": [
            {
                "species_a": g.species_a,
                "species_b": g.species_b,
                "relationship": g.relationship.value,
                "members_a": [ident[m] for m in g.members_a],
                "members_b": [ident[m] for m in g.members_b],
            }
            for g in classes.pair_groups
        ],
        "ortholog_groups": [
            {
                "group_id": g.group_id,
                "family_id": family_of[g.members[0]],
                "n_members": len(g.members),
                "n_species": len(g.species),
                "consistency": g.consistency,
                "members": [{"species": species_of[m], "sequence_id": ident[m]} for m in g.members],
            }
            for g in classes.groups
        ],
        "paralogs": [
            {**asdict(p), "seq_a": ident[p.seq_a], "seq_b": ident[p.seq_b]}
            for p in classes.paralogs
        ],
        "gene_families": [
            {
                "family_id": family_of[fam[0]],
                "n_members": len(fam),
                "copies": {s: sum(species_of[m] == s for m in fam) for s in dataset.species},
                "members": [{"species": species_of[m], "sequence_id": ident[m]} for m in fam],
            }
            for fam in families
        ],
        "alignments": alignment_results,
        "trees": trees,
        "synteny": synteny,
        "scoring": {"sensitivity": sensitivity.astype(object).to_dict("records")},
    }
    return dict(json_safe(result))


# --- steps ---------------------------------------------------------------------------


def _truncation_notice(hits: HitsByPair, config: SearchConfig) -> list[str]:
    counts: dict[tuple[str, str], int] = defaultdict(int)
    for (_, subject_species), group in hits.items():
        for hit in group:
            counts[hit.query, subject_species] += 1
    full = sum(n >= config.max_target_seqs for n in counts.values())
    if not full:
        return []
    return [
        f"{full} searches reached max_target_seqs ({config.max_target_seqs}); hits may be "
        "missing for large gene families. Increase search.max_target_seqs."
    ]


def _labels(records: list[SequenceRecord]) -> dict[str, str]:
    """Readable unique names for alignment and tree files."""
    return {r.key: f"{r.original_id}|{r.species.replace(' ', '_')}" for r in records}


def _load_user_tree(path: Path, records: list[SequenceRecord]) -> tuple[str, Any]:
    """Read a Newick tree and translate its tip names to internal keys."""
    tree = read_newick(path)
    lookup: dict[str, list[str]] = defaultdict(list)
    for record, label in zip(records, _labels(records).values(), strict=True):
        lookup[record.original_id].append(record.key)
        if label != record.original_id:
            lookup[label].append(record.key)
    matched = 0
    for tip in tree.get_terminals():
        keys = lookup.get(tip.name, [])
        if len(keys) > 1:
            raise InputError(
                f"{path}: tip {tip.name!r} matches sequences of several species; "
                "name it 'sequence_id|Species_name'"
            )
        if keys:
            tip.name = keys[0]
            matched += 1
    if matched < 3:
        raise InputError(f"{path}: fewer than three tips match input sequence identifiers")
    return path.name, tree


def _align_families(
    families: list[list[str]], dataset: Dataset, config: AnalysisConfig, progress: Progress
) -> tuple[dict[str, Alignment], int]:
    by_key = {r.key: r for r in dataset.records}
    eligible = [f for f in families if len(f) <= config.alignment.max_sequences]
    chosen = eligible[: config.alignment.max_families]
    result = {}
    for number, family in enumerate(chosen, start=1):
        if number == 1 or number % 10 == 0 or number == len(chosen):
            progress(f"Aligning gene families with MAFFT ({number}/{len(chosen)})")
        alignment = run_mafft(
            [by_key[m] for m in family],
            dataset.molecule,
            config.alignment.strategy,
            config.search.threads,
        )
        result.update(dict.fromkeys(family, alignment))
    return result, len(families) - len(chosen)


def _tree_evidence(
    candidates: list[Candidate],
    families: list[list[str]],
    alignments: dict[str, Alignment],
    user_trees: list[tuple[str, Any]],
    build_trees: bool,
    species_of: dict[str, str],
    labels: dict[str, str],
    molecule: MoleculeType,
    config: AnalysisConfig,
    output: Path,
    progress: Progress,
) -> list[dict[str, Any]]:
    pairs_of: dict[str, list[Candidate]] = defaultdict(list)
    for c in candidates:
        pairs_of[c.seq_a].append(c)
    rows: list[dict[str, Any]] = []
    for number, family in enumerate(families, start=1):
        if len(family) < 3:
            for c in (c for m in family for c in pairs_of[m]):
                c.phylogeny_note = "fewer than three sequences"
            continue
        source, newick = "", None
        for name, tree in user_trees:
            if set(family) <= set(tip_names(tree)):
                source, newick = f"user tree {name}", to_newick(prune_to(tree, family))
                break
        if newick is None and build_trees and family[0] in alignments:
            if not rows:
                progress("Building gene trees with FastTree")
            source, newick = "FastTree", run_fasttree(alignments[family[0]], molecule)
        if newick is None:
            continue
        rooting = config.phylogeny.rooting
        family_candidates = [c for m in family for c in pairs_of[m]]
        evidence: dict[tuple[str, str], TreeEvidence] = pair_evidence(
            parse_newick(newick),
            [(c.seq_a, c.seq_b) for c in family_candidates],
            species_of,
            rooting,
            config.phylogeny.min_support,
        )
        for c in family_candidates:
            found = evidence[c.seq_a, c.seq_b]
            c.phylogeny_status, c.phylogeny_support = found.status, found.support
            c.phylogeny_note = found.note
        named = rename_tips(newick, labels)
        family_id = f"FAM{number:05d}"
        folder = output / "trees"
        folder.mkdir(exist_ok=True)
        (folder / f"{family_id}.nwk").write_text(named + "\n", encoding="utf-8")
        rows.append(
            {
                "family_id": family_id,
                "source": source,
                "rooting_for_evidence": rooting,
                "newick": named,
                "tip_species": {labels[m]: species_of[m] for m in family},
                **tree_summary(parse_newick(newick), species_of),
            }
        )
    return rows


def _synteny_evidence(
    candidates: list[Candidate],
    loci: Mapping[str, Any],
    dataset: Dataset,
    family_of: dict[str, str],
    config: AnalysisConfig,
) -> list[dict[str, Any]]:
    if not loci:
        return []
    orders = {s: GeneOrder(found, dataset.of_species(s)) for s, found in loci.items()}
    pairs = {(c.seq_a, c.seq_b) for c in candidates}
    for c in candidates:
        evidence = assess_pair(
            c.seq_a,
            c.seq_b,
            orders.get(c.species_a),
            orders.get(c.species_b),
            pairs,
            family_of,
            config.synteny,
        )
        c.synteny_status, c.synteny_score = evidence.status, evidence.score
        c.synteny_note = evidence.note
        if evidence.shared:
            c.synteny_note += f"; {evidence.shared_same_side} on the same side"
    return [
        {
            "species": s,
            "genes_mapped": len(o.position),
            "genes_unmapped": len(o.unmapped),
            "unmapped_examples": o.unmapped[:5],
            "contigs": len(o.contigs),
        }
        for s, o in sorted(orders.items())
    ]


def _alignment_results(
    classes: Classification,
    alignments: dict[str, Alignment],
    family_of: dict[str, str],
    dataset: Dataset,
    labels: dict[str, str],
    config: AnalysisConfig,
    output: Path,
) -> list[dict[str, Any]]:
    """Conservation of every ortholog group, taken from the alignment of its gene family."""
    for c in classes.candidates:
        if c.seq_a in alignments:
            c.alignment_quality = pair_alignment_quality(alignments[c.seq_a], c.seq_a, c.seq_b)
    rows: list[dict[str, Any]] = []
    folder = output / "alignments"
    for group in classes.groups:
        if group.members[0] not in alignments:
            continue
        folder.mkdir(exist_ok=True)
        aligned = alignments[group.members[0]].subset(group.members)
        profile = conservation_profile(aligned, dataset.molecule)
        named = aligned.relabel(labels)
        (folder / f"{group.group_id}.aln.fasta").write_text(named.to_fasta(), encoding="utf-8")
        profile.columns.to_csv(
            folder / f"{group.group_id}.conservation.tsv",
            sep="\t",
            index=False,
            float_format="%.6g",
        )
        variable = profile.columns[profile.columns["category"] == "variable"]
        rows.append(
            {
                "group_id": group.group_id,
                "family_id": family_of[group.members[0]],
                **profile.summary,
                "gap_percent_by_sequence": gap_distribution(named),
                "identity_clusters": identity_clusters(
                    named, dataset.molecule, config.alignment.cluster_identity
                ),
                "variable_sites": [int(p) for p in variable["position"]],
                "conservation": [
                    None if v != v else round(float(v), 4)
                    for v in profile.columns["conservation"].astype(float)
                ],
                "gap_fraction": [round(float(v), 4) for v in profile.columns["gap_fraction"]],
            }
        )
    return rows


# --- serialisation -------------------------------------------------------------------


def _hit_row(h: Hit, a: str, b: str, ident: Mapping[str, str], cfg: SearchConfig) -> dict[str, Any]:
    row = asdict(h)
    row["query"], row["subject"] = ident[h.query], ident[h.subject]
    return {
        "query_species": a,
        "subject_species": b,
        **row,
        "passes_thresholds": passes_thresholds(h, cfg),
    }


def _direction(prefix: str, hit: Hit | None) -> dict[str, Any]:
    fields = ("pident", "query_coverage", "subject_coverage", "evalue", "bitscore")
    return {f"{prefix}_{f}": getattr(hit, f) if hit else None for f in fields}


def rbh_row(r: RBHResult, ident: Mapping[str, str]) -> dict[str, Any]:
    return {
        "species_a": r.species_a, "species_b": r.species_b,
        "sequence_a": ident[r.seq_a], "sequence_b": ident[r.seq_b],
        "status": r.status.value, "confidence": r.confidence.value,
        "passes_thresholds": r.passes_thresholds,
        "ties_a": r.n_ties_a, "ties_b": r.n_ties_b, "margin": r.margin,
        **_direction("forward", r.forward), **_direction("reverse", r.reverse),
        "notes": "; ".join(r.reasons),
    }  # fmt: skip


def _candidate_row(c: Candidate, ident: Mapping[str, str]) -> dict[str, Any]:
    """Raw measurements come from the A->B hit, or from B->A (swapped) if that is missing."""
    if c.forward is not None:
        h = c.forward
        raw = (h.pident, h.query_coverage, h.subject_coverage, h.evalue, h.bitscore)
    elif c.reverse is not None:
        h = c.reverse
        raw = (h.pident, h.subject_coverage, h.query_coverage, h.evalue, h.bitscore)
    else:
        raw = (None, None, None, None, None)  # type: ignore[assignment]
    measured = dict(
        zip(
            ("identity", "query_coverage", "subject_coverage", "evalue", "bitscore"),
            raw,
            strict=True,
        )
    )
    return {
        "candidate_id": c.candidate_id, "group_id": c.group_id,
        "query_species": c.species_a, "subject_species": c.species_b,
        "query_id": ident[c.seq_a], "subject_id": ident[c.seq_b],
        **measured,
        "reciprocal_status": c.status.value if c.status else "not_rbh",
        "rbh_confidence": c.confidence.value,
        "relationship": c.relationship.value, "role": c.role,
        "alignment_quality": c.alignment_quality,
        "phylogeny_status": c.phylogeny_status, "phylogeny_support": c.phylogeny_support,
        "phylogeny_note": c.phylogeny_note,
        "synteny_status": c.synteny_status, "synteny_score": c.synteny_score,
        "synteny_note": c.synteny_note,
        "score_components": c.components,
        "composite_score": c.composite_score, "evidence_completeness": c.evidence_completeness,
        "score_band": c.score_band, "evidence_level": c.evidence_level,
        "evidence_summary": c.evidence_summary,
    }  # fmt: skip


def _unmatched(dataset: Dataset, results: list[RBHResult]) -> list[dict[str, Any]]:
    """Sequences without any hit in a compared species. Absence of a hit is not gene loss."""
    seen: dict[str, set[str]] = defaultdict(set)
    for r in results:
        if r.forward is not None or r.reverse is not None:
            seen[r.seq_a].add(r.species_b)
            seen[r.seq_b].add(r.species_a)
    rows = []
    for record in dataset.records:
        absent = [s for s in dataset.species if s != record.species and s not in seen[record.key]]
        if absent:
            rows.append(
                {
                    "species": record.species,
                    "sequence_id": record.original_id,
                    "no_best_hit_in": absent,
                }
            )
    return rows


def _species_rows(dataset: Dataset) -> list[dict[Any, Any]]:
    rows = species_summary(dataset.records, dataset.molecule).to_dict("records")
    result = []
    for row in rows:
        name = str(row["species"])
        sources = sorted({r.species_source for r in dataset.of_species(name)})
        result.append(
            {
                **row,
                "assigned_from": ", ".join(sources),
                "metadata": dataset.metadata.species_info.get(name, {}),
            }
        )
    return result


def _analysis_metadata(
    dataset: Dataset,
    input_path: Path,
    metadata_path: Path | None,
    annotations: Mapping[str, Path],
    gene_trees: list[Path] | None,
) -> dict[str, Any]:
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    now = datetime.fromtimestamp(int(epoch), UTC) if epoch else datetime.now(UTC)
    packages = {}
    for name in ("biopython", "numpy", "pandas", "scipy", "networkx", "matplotlib", "seaborn"):
        try:
            packages[name] = version(name)
        except PackageNotFoundError:
            packages[name] = "unknown"
    inputs = [("sequences", p) for p in dataset.files]
    inputs += [("metadata", metadata_path)] if metadata_path else []
    inputs += [("annotation", p) for p in annotations.values()]
    inputs += [("gene tree", p) for p in gene_trees or []]
    return {
        "timestamp": now.isoformat(timespec="seconds"),
        "input": str(input_path),
        "molecule": dataset.molecule.value,
        "n_sequences": len(dataset.records),
        "excluded_sequences": dataset.excluded,
        "input_files": [
            {"kind": kind, "file": path.name, "sha256": sha256(path)} for kind, path in inputs
        ],
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "packages": packages,
        "external_tools": external_tool_status(),
    }
