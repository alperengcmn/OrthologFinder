"""Command line interface.

Exit codes: 0 success, 1 unexpected failure, 2 wrong usage, 3 invalid input or
configuration, 4 external program not installed, 5 external program failed.
"""

from __future__ import annotations

import logging
import tempfile
from pathlib import Path
from typing import Annotated, Any

import pandas as pd
import typer
from rich.console import Console
from rich.markup import escape
from rich.table import Table

from orthologfinder import __version__
from orthologfinder.config import AnalysisConfig, default_config_text, load_config
from orthologfinder.errors import InputError, OrthologFinderError

app = typer.Typer(
    name="orthologfinder",
    help="Find and characterise ortholog candidates across species. Results are computational "
    "candidates: similarity and reciprocal best hits do not prove orthology.",
    no_args_is_help=True,
    add_completion=False,
    pretty_exceptions_enable=False,
)
out = Console()
err = Console(stderr=True)

InputOption = Annotated[Path, typer.Option("--input", "-i", help="FASTA file or directory.")]
MetadataOption = Annotated[
    Path | None, typer.Option("--metadata", "-m", help="CSV/TSV mapping files or IDs to species.")
]
OutputOption = Annotated[Path, typer.Option("--output", "-o", help="Output directory.")]
ConfigOption = Annotated[Path | None, typer.Option("--config", "-c", help="YAML configuration.")]
MethodOption = Annotated[
    str | None,
    typer.Option("--method", help="rbh (with in-paralog assessment) or rbh-only."),
]
EngineOption = Annotated[str | None, typer.Option("--engine", help="auto, blast or builtin.")]
IdentityOption = Annotated[float | None, typer.Option("--identity", help="Minimum identity, %.")]
CoverageOption = Annotated[
    float | None, typer.Option("--coverage", help="Minimum query and subject coverage, %.")
]
QueryCoverageOption = Annotated[
    float | None, typer.Option("--query-coverage", help="Overrides --coverage for the query.")
]
SubjectCoverageOption = Annotated[
    float | None, typer.Option("--subject-coverage", help="Overrides --coverage for the subject.")
]
EvalueOption = Annotated[float | None, typer.Option("--evalue", help="Maximum E-value.")]
ThreadsOption = Annotated[int | None, typer.Option("--threads", "-t", help="CPU threads.")]
TargetsOption = Annotated[
    int | None, typer.Option("--max-target-seqs", help="Maximum hits kept per query.")
]
MoleculeOption = Annotated[
    str | None, typer.Option("--molecule", help="auto, dna, rna or protein.")
]
SkipInvalidOption = Annotated[
    bool, typer.Option("--skip-invalid", help="Exclude invalid sequences instead of stopping.")
]
FilenameOption = Annotated[
    bool,
    typer.Option("--species-from-filename", help="Accept file names as species names."),
]
IsoformOption = Annotated[
    bool, typer.Option("--longest-isoform", help="Keep the longest sequence per gene_id.")
]


def _version(value: bool) -> None:
    if value:
        out.print(f"orthologfinder {__version__}", highlight=False)
        raise typer.Exit()


@app.callback()
def _global_options(
    version: Annotated[
        bool,
        typer.Option("--version", callback=_version, is_eager=True, help="Show the version."),
    ] = False,
    verbose: Annotated[
        bool, typer.Option("--verbose", "-v", help="Show external commands.")
    ] = False,
) -> None:
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.WARNING,
        format="%(name)s: %(message)s",
        force=True,
    )
    for noisy in ("matplotlib", "PIL"):
        logging.getLogger(noisy).setLevel(logging.WARNING)


def _config(path: Path | None, **values: Any) -> AnalysisConfig:
    """Merge command line values (named ``section__option``) over the file and defaults."""
    overrides: dict[str, dict[str, Any]] = {}
    for name, value in values.items():
        if value is None or value is False:
            continue
        section, _, option = name.partition("__")
        overrides.setdefault(section, {})[option] = value
    return load_config(path, overrides)


def _progress(message: str) -> None:
    out.print(f"[dim]>[/dim] {escape(message)}", highlight=False)


def _table(title: str, rows: list[tuple[str, object]]) -> None:
    table = Table(title=title, title_justify="left", show_header=False, box=None, pad_edge=False)
    for name, value in rows:
        table.add_row(name, str(value))
    out.print(table)


def _write_reports(result: dict[str, Any], output: Path, figures: bool = True) -> None:
    from orthologfinder.reporting import write_html, write_markdown
    from orthologfinder.visualization import FIGURES, FigureInfo, render_figures

    if figures:
        _progress("Drawing figures")
        infos = render_figures(result, output / "figures")
    else:
        infos = [
            FigureInfo(n, t, c, unavailable="figures were disabled with --no-figures")
            for n, t, c, _ in FIGURES
        ]
    _progress("Writing reports")
    write_html(result, infos, output / "report.html")
    write_markdown(result, infos, output / "report.md")


def _parse_gff_options(values: list[str]) -> dict[str, Path]:
    from orthologfinder.metadata import normalize_species

    result = {}
    for value in values:
        species, separator, path = value.partition("=")
        if not separator or not species.strip() or not path:
            raise InputError(f"--gff needs the form 'Species name=file.gff3', got: {value}")
        result[normalize_species(species)] = Path(path)
    return result


@app.command()
def analyze(
    input_path: InputOption,
    output: OutputOption = Path("results"),
    metadata: MetadataOption = None,
    config: ConfigOption = None,
    method: MethodOption = None,
    engine: EngineOption = None,
    identity: IdentityOption = None,
    coverage: CoverageOption = None,
    query_coverage: QueryCoverageOption = None,
    subject_coverage: SubjectCoverageOption = None,
    evalue: EvalueOption = None,
    max_target_seqs: TargetsOption = None,
    threads: ThreadsOption = None,
    molecule: MoleculeOption = None,
    gff: Annotated[
        list[str] | None, typer.Option("--gff", help="'Species name=file.gff3'; repeatable.")
    ] = None,
    gene_tree: Annotated[
        list[Path] | None, typer.Option("--gene-tree", help="Newick gene tree; repeatable.")
    ] = None,
    skip_invalid: SkipInvalidOption = False,
    species_from_filename: FilenameOption = False,
    longest_isoform: IsoformOption = False,
    no_figures: Annotated[bool, typer.Option("--no-figures", help="Skip all figures.")] = False,
) -> None:
    """Run the complete workflow and write tables, figures and reports."""
    from orthologfinder.pipeline import analyze as run
    from orthologfinder.reporting import interpretation, write_json, write_tables

    settings = _config(
        config,
        rbh__method=method,
        search__engine=engine,
        search__min_identity=identity,
        search__min_query_coverage=query_coverage if query_coverage is not None else coverage,
        search__min_subject_coverage=subject_coverage if subject_coverage is not None else coverage,
        search__evalue=evalue,
        search__max_target_seqs=max_target_seqs,
        search__threads=threads,
        preprocessing__molecule=molecule,
        preprocessing__skip_invalid=skip_invalid,
        preprocessing__species_from_filename=species_from_filename,
        preprocessing__longest_isoform=longest_isoform,
    )
    result = run(
        input_path, output, metadata, settings, _parse_gff_options(gff or []), gene_tree, _progress
    )
    write_json(result, output / "results.json")
    write_tables(result, output / "tables")
    _write_reports(result, output, not no_figures)
    for issue in result["validation"]["issues"]:
        if issue["severity"] == "warning" and issue["code"].startswith("species_"):
            err.print(
                f"[yellow]Warning:[/yellow] {escape(issue['source_file'])}: "
                + escape(issue["message"])
            )
    for notice in result["notices"]:
        err.print(f"[yellow]Note:[/yellow] {escape(notice)}", highlight=False)
    out.print()
    for line in interpretation(result):
        out.print(f"- {line}", markup=False, highlight=False)
    out.print(f"\nReport: {output / 'report.html'}", highlight=False, soft_wrap=True)


@app.command()
def validate(
    input_path: InputOption,
    metadata: MetadataOption = None,
    config: ConfigOption = None,
    molecule: MoleculeOption = None,
    species_from_filename: FilenameOption = False,
    output: Annotated[
        Path | None, typer.Option("--output", "-o", help="Directory for the validation tables.")
    ] = None,
) -> None:
    """Check sequences, identifiers and species metadata. Exits with 3 if errors are found."""
    from orthologfinder.pipeline import load_dataset
    from orthologfinder.sequence_stats import sequence_table, species_summary

    settings = _config(
        config,
        preprocessing__molecule=molecule,
        preprocessing__species_from_filename=species_from_filename,
    )
    dataset = load_dataset(input_path, metadata, settings, strict=False)
    report = dataset.validation
    for issue in report.issues:
        color = {"error": "red", "warning": "yellow"}.get(issue.severity, "dim")
        out.print(
            f"[{color}]{issue.severity}[/{color}] "
            + " ".join(filter(None, [issue.source_file, issue.sequence_id])),
            escape(issue.message),
            highlight=False,
            soft_wrap=True,
        )
    if dataset.records:
        summary = species_summary(dataset.records, dataset.molecule)
        table = Table(title="Species summary of valid sequences", title_justify="left")
        for column in ("species", "n_sequences", "length_min", "length_median", "length_max"):
            table.add_column(column.replace("_", " "))
        for row in summary.to_dict("records"):
            table.add_row(
                *(
                    str(row[c]) or "(unassigned)"
                    for c in ("species", "n_sequences", "length_min", "length_median", "length_max")
                )
            )
        out.print(table)
        if output is not None:
            output.mkdir(parents=True, exist_ok=True)
            summary.to_csv(output / "species_summary.tsv", sep="\t", index=False)
            sequence_table(dataset.records, dataset.molecule).to_csv(
                output / "sequences.tsv", sep="\t", index=False
            )
            pd.DataFrame([vars(i) for i in report.issues]).to_csv(
                output / "validation_issues.tsv", sep="\t", index=False
            )
    if not report.is_valid:
        err.print(f"[red]Validation failed:[/red] {len(report.errors)} error(s)")
        raise typer.Exit(InputError.exit_code)
    out.print(f"[green]Valid:[/green] {report.n_records} {report.molecule.value} sequences")


@app.command()
def blast(
    query: Annotated[Path, typer.Option("--query", "-q", help="Query FASTA file.")],
    subject: Annotated[Path, typer.Option("--subject", "-s", help="Subject FASTA file.")],
    output: Annotated[Path, typer.Option("--output", "-o", help="TSV file.")] = Path("hits.tsv"),
    program: Annotated[
        str, typer.Option("--program", "-p", help="blastp, blastn or blastx.")
    ] = "blastp",
    config: ConfigOption = None,
    identity: IdentityOption = None,
    coverage: CoverageOption = None,
    query_coverage: QueryCoverageOption = None,
    subject_coverage: SubjectCoverageOption = None,
    evalue: EvalueOption = None,
    max_target_seqs: TargetsOption = None,
    threads: ThreadsOption = None,
    all_hits: Annotated[
        bool, typer.Option("--all-hits", help="Also write hits below the thresholds.")
    ] = False,
) -> None:
    """Search one FASTA file against another with BLAST+ (similarity only)."""
    from orthologfinder.blast import PROGRAMS, BlastBackend
    from orthologfinder.models import MoleculeType
    from orthologfinder.parser import parse_fasta
    from orthologfinder.preprocessing import normalize_records
    from orthologfinder.similarity import passes_thresholds, summarize_hsps
    from orthologfinder.validation import detect_molecule, validate_records

    settings = _config(
        config,
        search__min_identity=identity,
        search__min_query_coverage=query_coverage if query_coverage is not None else coverage,
        search__min_subject_coverage=subject_coverage if subject_coverage is not None else coverage,
        search__evalue=evalue,
        search__max_target_seqs=max_target_seqs,
        search__threads=threads,
    )
    if program not in PROGRAMS:
        raise InputError(f"unknown program {program}; use {', '.join(PROGRAMS)}")
    queries = parse_fasta(query)
    subjects = parse_fasta(subject, start_index=len(queries) + 1)
    for path, records, protein in (
        (query, queries, PROGRAMS[program][0]),
        (subject, subjects, PROGRAMS[program][1]),
    ):
        kind = MoleculeType.PROTEIN
        if not protein:
            kind = detect_molecule(records)
            if kind is MoleculeType.PROTEIN:
                raise InputError(f"{program} needs nucleotide sequences in {path}")
        elif detect_molecule(records).is_nucleotide:
            raise InputError(f"{program} needs protein sequences in {path}")
        report = validate_records(records, kind)
        if not report.is_valid:
            raise InputError(f"{path}: " + "; ".join(str(i) for i in report.errors[:10]))
        normalize_records(records, kind)
    names = {r.key: r.original_id for r in queries + subjects}
    lengths = {r.key: len(r) for r in queries + subjects}
    with tempfile.TemporaryDirectory(prefix="orthologfinder_") as tmp:
        backend = BlastBackend(program, settings.search, Path(tmp))
        hits = summarize_hsps(backend.search(queries, subjects), lengths)
    kept = [h for h in hits if all_hits or passes_thresholds(h, settings.search)]
    columns = [
        "query",
        "subject",
        "pident",
        "alignment_length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
        "query_length",
        "subject_length",
        "query_coverage",
        "subject_coverage",
        "n_hsps",
    ]
    rows = [{**vars(h), "query": names[h.query], "subject": names[h.subject]} for h in kept]
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=columns).to_csv(output, sep="\t", index=False, float_format="%.6g")
    out.print(
        f"{len(kept)} of {len(hits)} query-subject pairs written to {output}",
        highlight=False,
        soft_wrap=True,
    )


@app.command()
def rbh(
    input_path: InputOption,
    output: Annotated[Path, typer.Option("--output", "-o", help="TSV file.")] = Path("rbh.tsv"),
    metadata: MetadataOption = None,
    config: ConfigOption = None,
    engine: EngineOption = None,
    identity: IdentityOption = None,
    coverage: CoverageOption = None,
    evalue: EvalueOption = None,
    max_target_seqs: TargetsOption = None,
    threads: ThreadsOption = None,
    species_from_filename: FilenameOption = False,
) -> None:
    """Reciprocal best hits only, without classification or further evidence."""
    from orthologfinder.pipeline import load_dataset, make_backend, rbh_row, run_rbh, search_all

    settings = _config(
        config,
        search__engine=engine,
        search__min_identity=identity,
        search__min_query_coverage=coverage,
        search__min_subject_coverage=coverage,
        search__evalue=evalue,
        search__max_target_seqs=max_target_seqs,
        search__threads=threads,
        preprocessing__species_from_filename=species_from_filename,
    )
    dataset = load_dataset(input_path, metadata, settings)
    if len(dataset.species) < 2:
        raise InputError("reciprocal best hits need at least two species")
    with tempfile.TemporaryDirectory(prefix="orthologfinder_") as tmp:
        backend = make_backend(dataset.molecule, settings.search, Path(tmp))
        out.print(f"Engine: {backend.name}", highlight=False)
        results = run_rbh(dataset, search_all(dataset, backend, False, _progress), settings)
    names = {r.key: r.original_id for r in dataset.records}
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([rbh_row(r, names) for r in results]).to_csv(
        output, sep="\t", index=False, float_format="%.6g"
    )
    accepted = sum(r.is_reciprocal and r.passes_thresholds for r in results)
    out.print(
        f"{accepted} reciprocal best hit candidates; all {len(results)} best-hit pairs "
        f"written to {output}",
        highlight=False,
        soft_wrap=True,
    )


@app.command()
def align(
    input_path: InputOption,
    output: OutputOption = Path("alignment"),
    config: ConfigOption = None,
    strategy: Annotated[
        str | None, typer.Option("--strategy", help="auto, linsi, ginsi or einsi.")
    ] = None,
    molecule: MoleculeOption = None,
    threads: ThreadsOption = None,
    aligned: Annotated[
        bool, typer.Option("--aligned", help="Input is already aligned; MAFFT is not needed.")
    ] = False,
) -> None:
    """Align one FASTA file with MAFFT and describe its conservation."""
    from orthologfinder.alignment import read_alignment, run_mafft
    from orthologfinder.conservation import conservation_profile, gap_distribution
    from orthologfinder.models import MoleculeType
    from orthologfinder.parser import parse_fasta
    from orthologfinder.preprocessing import normalize_records
    from orthologfinder.validation import detect_molecule, validate_records

    settings = _config(
        config,
        alignment__strategy=strategy,
        preprocessing__molecule=molecule,
        search__threads=threads,
    )
    choice = settings.preprocessing.molecule
    given = None if choice == "auto" else MoleculeType(choice)
    records = parse_fasta(input_path)
    if aligned:
        alignment = read_alignment(input_path)
        for record in records:
            record.sequence = record.sequence.replace("-", "").replace(".", "")
        kind = given or detect_molecule(records)
    else:
        report = validate_records(records, given)
        if not report.is_valid:
            raise InputError("; ".join(str(i) for i in report.errors[:10]))
        kind = report.molecule
        normalize_records(records, kind)
        alignment = run_mafft(records, kind, settings.alignment.strategy, settings.search.threads)
        alignment = alignment.relabel({r.key: r.original_id for r in records})
    profile = conservation_profile(alignment, kind)
    output.mkdir(parents=True, exist_ok=True)
    (output / "alignment.fasta").write_text(alignment.to_fasta(), encoding="utf-8")
    profile.columns.to_csv(output / "conservation.tsv", sep="\t", index=False, float_format="%.6g")
    profile.columns[profile.columns["category"] == "variable"].to_csv(
        output / "variable_sites.tsv", sep="\t", index=False, float_format="%.6g"
    )
    pd.DataFrame(
        sorted(gap_distribution(alignment).items()), columns=["sequence", "gap_percent"]
    ).to_csv(output / "gap_distribution.tsv", sep="\t", index=False, float_format="%.6g")
    _table(
        "Alignment",
        [
            (k.replace("_", " "), f"{v:.3f}" if isinstance(v, float) else v)
            for k, v in profile.summary.items()
        ],
    )
    out.print(f"Files written to {output}", highlight=False, soft_wrap=True)


@app.command()
def tree(
    input_path: Annotated[
        Path | None, typer.Option("--input", "-i", help="Aligned FASTA file for FastTree.")
    ] = None,
    newick: Annotated[
        Path | None, typer.Option("--newick", help="Use an existing Newick tree instead.")
    ] = None,
    output: Annotated[Path, typer.Option("--output", "-o", help="Newick file.")] = Path("tree.nwk"),
    rooting: Annotated[str, typer.Option("--rooting", help="midpoint or as_given.")] = "midpoint",
    molecule: MoleculeOption = None,
) -> None:
    """Build a gene tree with FastTree, or check and root an existing one."""
    from orthologfinder.alignment import Alignment, read_alignment
    from orthologfinder.models import MoleculeType
    from orthologfinder.parser import parse_fasta
    from orthologfinder.phylogeny import (
        parse_newick,
        read_newick,
        rename_tips,
        root_tree,
        run_fasttree,
        split_supports,
        tip_names,
        to_newick,
    )
    from orthologfinder.validation import detect_molecule

    settings = _config(None, phylogeny__rooting=rooting, preprocessing__molecule=molecule)
    if (input_path is None) == (newick is None):
        raise InputError("give either --input (alignment) or --newick (tree)")
    if input_path is not None:
        alignment = read_alignment(input_path)
        records = parse_fasta(input_path)
        for record in records:
            record.sequence = record.sequence.replace("-", "").replace(".", "")
        choice = settings.preprocessing.molecule
        kind = detect_molecule(records) if choice == "auto" else MoleculeType(choice)
        keys = {f"T{i}": name for i, name in enumerate(alignment.ids)}
        built = run_fasttree(Alignment(tuple(keys), alignment.rows), kind)
        result = parse_newick(rename_tips(built, keys))
    else:
        assert newick is not None
        result = read_newick(newick)
    supports = split_supports(result)
    root_tree(result, rooting)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(to_newick(result) + "\n", encoding="utf-8")
    from Bio import Phylo

    Phylo.draw_ascii(result, file=out.file)
    _table(
        "Gene tree",
        [
            ("tips", len(tip_names(result))),
            ("rooting", rooting.replace("_", " ")),
            (
                "lowest branch support",
                f"{min(supports.values()):.2f}" if supports else "none given",
            ),
            ("written to", output),
        ],
    )
    out.print("A gene tree is not a species tree and does not prove orthology by itself.")


@app.command()
def report(
    input_path: Annotated[
        Path, typer.Option("--input", "-i", help="results.json or the directory containing it.")
    ],
    output: Annotated[
        Path | None, typer.Option("--output", "-o", help="Default: next to results.json.")
    ] = None,
) -> None:
    """Regenerate tables, figures and reports from an existing results.json."""
    from orthologfinder.reporting import load_results, write_tables

    result = load_results(input_path)
    target = output or (input_path if input_path.is_dir() else input_path.parent)
    target.mkdir(parents=True, exist_ok=True)
    write_tables(result, target / "tables")
    _write_reports(result, target)
    out.print(f"Report: {target / 'report.html'}", highlight=False, soft_wrap=True)


@app.command("config")
def show_config() -> None:
    """Print the commented default configuration (redirect it to a file to customise)."""
    typer.echo(default_config_text(), nl=False)


@app.command()
def tools() -> None:
    """Show which optional external programs are installed."""
    from orthologfinder.utils import external_tool_status

    _table(
        "Optional external programs",
        [(name, version or "not installed") for name, version in external_tool_status().items()],
    )


def main() -> None:
    """Entry point that turns expected errors into short messages and exit codes."""
    try:
        app()
    except OrthologFinderError as exc:
        err.print(f"[bold red]Error:[/bold red] {type(exc).__name__}", highlight=False)
        err.print(str(exc), markup=False, highlight=False, soft_wrap=True)
        raise SystemExit(exc.exit_code) from None


if __name__ == "__main__":
    main()
