"""Species metadata: an explicit mapping from files or sequence identifiers to species."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from orthologfinder.errors import InputError
from orthologfinder.models import SequenceRecord
from orthologfinder.validation import Issue

# NCBI protein headers end in "[Genus species]"; "[organism=Genus species]" is also explicit.
_ORGANISM_TAG = re.compile(r"\[organism=([^\]=]+)\]")
_BRACKET_NAME = re.compile(r"\[([A-Z][a-z]+ [a-z][^\[\]=]*)\]\s*$")


@dataclass
class Metadata:
    """``by_file`` and ``by_sequence`` map to species; extras hold optional columns."""

    by_file: dict[str, str] = field(default_factory=dict)
    by_sequence: dict[str, str] = field(default_factory=dict)
    gene_ids: dict[str, str] = field(default_factory=dict)
    gff_files: dict[str, Path] = field(default_factory=dict)
    species_info: dict[str, dict[str, str]] = field(default_factory=dict)


def normalize_species(name: str) -> str:
    """Collapse whitespace and underscores. Spelling and case are left alone."""
    return " ".join(name.replace("_", " ").split())


def load_metadata(path: Path) -> Metadata:
    """Read a CSV or TSV table.

    Each row needs ``species`` and either ``file`` (all sequences of that FASTA file) or
    ``sequence_id``. Optional: ``gene_id``, ``gff`` (relative to the table); any other
    column is kept as descriptive species information.
    """
    if not path.is_file():
        raise InputError(f"metadata file does not exist: {path}")
    separator = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    try:
        table = pd.read_csv(
            path, sep=separator, dtype=str, keep_default_na=False, encoding="utf-8-sig"
        )
    except (OSError, ValueError) as exc:
        raise InputError(f"cannot read metadata {path}: {exc}") from exc
    table.columns = pd.Index([str(c).strip().lower() for c in table.columns])
    columns = set(table.columns)
    if "species" not in columns or not columns & {"file", "sequence_id"}:
        raise InputError(
            f"{path} needs a 'species' column and a 'file' or 'sequence_id' column; "
            f"found: {', '.join(table.columns)}"
        )
    meta = Metadata()
    reserved = {"species", "file", "sequence_id", "gene_id", "gff"}
    for number, raw in enumerate(table.to_dict("records"), start=2):
        row = {str(k): str(v).strip() for k, v in raw.items()}
        if not any(row.values()):
            continue
        species = normalize_species(row["species"])
        file_name, sequence_id = row.get("file", ""), row.get("sequence_id", "")
        if not species:
            raise InputError(f"{path}, line {number}: species is empty")
        if not file_name and not sequence_id:
            raise InputError(f"{path}, line {number}: neither file nor sequence_id is given")
        if sequence_id:
            _insert(meta.by_sequence, sequence_id, species, path, number)
            if row.get("gene_id"):
                meta.gene_ids[sequence_id] = row["gene_id"]
        else:
            _insert(meta.by_file, Path(file_name).name, species, path, number)
        if row.get("gff"):
            meta.gff_files[species] = (path.parent / row["gff"]).resolve()
        info = meta.species_info.setdefault(species, {})
        for key, value in row.items():
            if key not in reserved and value:
                info.setdefault(key, value)
    return meta


def _insert(mapping: dict[str, str], key: str, species: str, path: Path, line: int) -> None:
    if mapping.get(key, species) != species:
        raise InputError(
            f"{path}, line {line}: {key} is assigned to both {mapping[key]!r} and {species!r}"
        )
    mapping[key] = species


def species_from_header(description: str) -> str | None:
    """Species named explicitly in an NCBI-style header, or None."""
    match = _ORGANISM_TAG.search(description) or _BRACKET_NAME.search(description)
    return normalize_species(match.group(1)) if match else None


def assign_species(
    records: list[SequenceRecord],
    metadata: Metadata | None = None,
    allow_filename: bool = False,
) -> list[Issue]:
    """Set ``record.species`` in place and report how each assignment was made.

    Order: metadata by sequence, metadata by file, organism named in the header and, only
    when explicitly allowed, the file name. Anything else stays unassigned and is an error;
    identifiers themselves are never interpreted.
    """
    meta = metadata or Metadata()
    issues: list[Issue] = []
    from_header: dict[str, set[str]] = {}
    from_file: dict[str, str] = {}
    unassigned: dict[str, int] = {}
    for record in records:
        record.gene_id = meta.gene_ids.get(record.original_id, "")
        header_species = species_from_header(f"{record.original_id} {record.description}")
        if record.original_id in meta.by_sequence:
            record.species = meta.by_sequence[record.original_id]
            record.species_source = "metadata (sequence)"
        elif record.source_file in meta.by_file:
            record.species = meta.by_file[record.source_file]
            record.species_source = "metadata (file)"
        elif header_species:
            record.species = header_species
            record.species_source = "FASTA header"
            from_header.setdefault(record.source_file, set()).add(header_species)
        elif allow_filename:
            record.species = normalize_species(
                record.source_file.removesuffix(".gz").rsplit(".", 1)[0]
            )
            record.species_source = "file name"
            from_file[record.source_file] = record.species
        else:
            record.species = ""
            unassigned[record.source_file] = unassigned.get(record.source_file, 0) + 1
    for file_name, names in sorted(from_header.items()):
        issues.append(
            Issue(
                "warning",
                "species_from_header",
                f"species not in metadata; taken from FASTA headers: {', '.join(sorted(names))}",
                source_file=file_name,
            )
        )
    for file_name, name in sorted(from_file.items()):
        issues.append(
            Issue(
                "warning",
                "species_from_filename",
                f"species name {name!r} was inferred from the file name",
                source_file=file_name,
            )
        )
    for file_name, count in sorted(unassigned.items()):
        issues.append(
            Issue(
                "error",
                "missing_species",
                f"no species for {count} sequence(s); add the file or sequence identifiers to "
                "the metadata table, or accept file names with --species-from-filename",
                source_file=file_name,
            )
        )
    present_files = {r.source_file for r in records}
    present_ids = {r.original_id for r in records}
    for name in sorted(set(meta.by_file) - present_files):
        issues.append(
            Issue(
                "warning",
                "metadata_unused",
                f"metadata names file {name}, which is not in the input",
            )
        )
    missing = sorted(set(meta.by_sequence) - present_ids)
    if missing:
        shown = ", ".join(missing[:5]) + (" ..." if len(missing) > 5 else "")
        issues.append(
            Issue(
                "warning",
                "metadata_unused",
                f"{len(missing)} metadata sequence_id(s) not in the input: {shown}",
            )
        )
    return issues
