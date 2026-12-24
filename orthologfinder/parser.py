"""FASTA reading (plain or gzip). Parsing only: content checks live in ``validation``."""

from __future__ import annotations

from pathlib import Path

from orthologfinder.errors import InputError
from orthologfinder.models import SequenceRecord
from orthologfinder.utils import open_text

FASTA_SUFFIXES = (".fasta", ".fa", ".faa", ".fna")


def is_fasta(path: Path) -> bool:
    name = path.name.lower().removesuffix(".gz")
    return name.endswith(FASTA_SUFFIXES)


def discover_fasta(path: Path) -> list[Path]:
    """Return ``path`` itself, or every FASTA file below it, sorted by path."""
    if path.is_file():
        if not is_fasta(path):
            raise InputError(
                f"{path} does not have a supported FASTA extension "
                f"({', '.join(FASTA_SUFFIXES)}, optionally .gz)"
            )
        return [path]
    if not path.is_dir():
        raise InputError(f"input path does not exist: {path}")
    files = sorted(
        p
        for p in path.rglob("*")
        if p.is_file()
        and is_fasta(p)
        and not any(part.startswith(".") for part in p.relative_to(path).parts)
    )
    if not files:
        raise InputError(f"no FASTA files ({', '.join(FASTA_SUFFIXES)}, .gz) found in {path}")
    return files


def parse_fasta(path: Path, start_index: int = 1) -> list[SequenceRecord]:
    """Parse one FASTA file.

    Residues keep their original case in ``original_sequence``. Empty sequences are
    returned as such, so that validation can report all of them together.
    """
    records: list[SequenceRecord] = []
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        identifier, _, description = header.partition(" ")
        sequence = "".join(chunks)
        records.append(
            SequenceRecord(
                key=f"SEQ{start_index + len(records):07d}",
                original_id=identifier,
                description=description.strip(),
                sequence=sequence,
                original_sequence=sequence,
                source_file=path.name,
            )
        )

    try:
        with open_text(path) as handle:
            for number, raw in enumerate(handle, start=1):
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    flush()
                    header = line[1:].strip().replace("\t", " ")
                    chunks = []
                    if not header:
                        raise InputError(f"{path}, line {number}: FASTA header has no identifier")
                elif header is None:
                    raise InputError(
                        f"{path}, line {number}: expected a '>' header before sequence data"
                    )
                else:
                    chunks.append("".join(line.split()))
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        raise InputError(f"cannot read {path}: {exc}") from exc
    flush()
    if not records:
        raise InputError(f"{path} contains no FASTA records")
    return records


def parse_many(paths: list[Path]) -> list[SequenceRecord]:
    """Parse several files, numbering records consecutively."""
    records: list[SequenceRecord] = []
    for path in paths:
        records.extend(parse_fasta(path, start_index=len(records) + 1))
    return records


def write_fasta(records: list[SequenceRecord], path: Path, use_keys: bool = False) -> None:
    """Write normalised sequences. ``use_keys`` selects tool-safe internal identifiers."""
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(f">{record.key if use_keys else record.original_id}\n")
            for start in range(0, len(record.sequence), 70):
                handle.write(record.sequence[start : start + 70] + "\n")
