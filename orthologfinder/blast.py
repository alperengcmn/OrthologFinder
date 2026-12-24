"""NCBI BLAST+ integration: database creation, searches and tabular output parsing."""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path

from orthologfinder.config import SearchConfig
from orthologfinder.errors import ConfigError, ToolExecutionError
from orthologfinder.models import HSP, SequenceRecord
from orthologfinder.parser import write_fasta
from orthologfinder.utils import require_tool, run_tool, tool_version

TABULAR_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
)
# program -> (query is protein, database is protein)
PROGRAMS = {"blastp": (True, True), "blastn": (False, False), "blastx": (False, True)}


def parse_tabular(lines: Iterable[str], fields: Sequence[str] = TABULAR_FIELDS) -> list[HSP]:
    """Parse BLAST ``-outfmt 6`` or ``7`` lines.

    ``fields`` gives the column order; extra columns are ignored, but the twelve standard
    ones must be present. Malformed lines raise an error that names the line number.
    """
    missing = set(TABULAR_FIELDS) - set(fields)
    if missing:
        raise ConfigError(f"BLAST output lacks required fields: {', '.join(sorted(missing))}")
    position = {name: i for i, name in enumerate(fields)}
    hsps = []
    for number, line in enumerate(lines, start=1):
        line = line.rstrip("\r\n")
        if not line.strip() or line.startswith("#"):
            continue
        values = line.split("\t")
        if len(values) != len(fields):
            raise ToolExecutionError(
                f"BLAST output line {number}: expected {len(fields)} columns, found {len(values)}"
            )
        row = {name: values[i].strip() for name, i in position.items()}
        try:
            hsp = HSP(
                row["qseqid"],
                row["sseqid"],
                float(row["pident"]),
                int(row["length"]),
                int(row["mismatch"]),
                int(row["gapopen"]),
                int(row["qstart"]),
                int(row["qend"]),
                int(row["sstart"]),
                int(row["send"]),
                float(row["evalue"]),
                float(row["bitscore"]),
            )
        except ValueError as exc:
            raise ToolExecutionError(f"BLAST output line {number}: {exc}") from exc
        if hsp.length < 1 or not math.isfinite(hsp.evalue + hsp.bitscore + hsp.pident):
            raise ToolExecutionError(f"BLAST output line {number}: value out of range")
        hsps.append(hsp)
    return hsps


class BlastBackend:
    """Runs one BLAST+ program. Files are kept in ``workdir`` for inspection.

    Sequences are written with internal keys, so identifiers containing ``|`` or other
    characters that BLAST+ interprets survive unchanged.
    """

    def __init__(self, program: str, config: SearchConfig, workdir: Path) -> None:
        if program not in PROGRAMS:
            raise ConfigError(f"unsupported BLAST program {program}; use {', '.join(PROGRAMS)}")
        self.program = program
        self.config = config
        self.workdir = workdir
        self.executable = require_tool([program], "BLAST+")
        self.makeblastdb = require_tool(["makeblastdb"], "BLAST+")
        self.name = f"NCBI BLAST+ {program}"
        self.version = tool_version([program], ["-version"]) or "unknown"
        self.commands: list[str] = []
        self._databases: dict[tuple[str, ...], Path] = {}
        workdir.mkdir(parents=True, exist_ok=True)

    def make_database(self, subjects: list[SequenceRecord]) -> Path:
        """Create (once per set of subjects) a local BLAST database."""
        cache_key = tuple(r.key for r in subjects)
        if cache_key not in self._databases:
            base = self.workdir / f"db{len(self._databases) + 1:03d}"
            fasta = base.with_suffix(".fasta")
            write_fasta(subjects, fasta, use_keys=True)
            kind = "prot" if PROGRAMS[self.program][1] else "nucl"
            command = [self.makeblastdb, "-in", str(fasta), "-dbtype", kind, "-out", str(base)]
            self._run(command)
            self.commands.append(" ".join(command))
            self._databases[cache_key] = base
        return self._databases[cache_key]

    @property
    def _split_queries(self) -> bool:
        """Parallelise over processes instead of BLAST threads for ``-use_sw_tback``.

        BLAST+ 2.12.0 returns different results from run to run, and loses some HSPs, when
        ``-use_sw_tback`` is combined with ``-num_threads`` above 1. Single-threaded
        processes that share the queries give the same output for every thread count.
        """
        return self.program == "blastp" and self.config.smith_waterman_traceback

    def options(self) -> list[str]:
        """Search options shared by all runs of this backend."""
        c = self.config
        args = [
            "-evalue", f"{c.evalue:g}",
            "-max_target_seqs", str(c.max_target_seqs),
            "-num_threads", "1" if self._split_queries else str(c.threads),
            "-outfmt", f"{c.outfmt} {' '.join(TABULAR_FIELDS)}",
        ]  # fmt: skip
        if self.program == "blastn":
            args += ["-task", c.blastn_task]
            args += ["-dust", "yes", "-soft_masking", "true"] if c.soft_masking else ["-dust", "no"]
        else:
            args += ["-seg", "yes", "-soft_masking", "true"] if c.soft_masking else ["-seg", "no"]
            if self.program == "blastp" and c.smith_waterman_traceback:
                args.append("-use_sw_tback")
        return args

    def search(
        self, queries: list[SequenceRecord], subjects: list[SequenceRecord], label: str = "search"
    ) -> list[HSP]:
        database = self.make_database(subjects)
        output = self.workdir / f"{label}.tsv"
        # Contiguous chunks, so that joining the parts restores the order of the queries.
        n_parts = min(self.config.threads, len(queries)) if self._split_queries else 1
        bounds = [len(queries) * i // n_parts for i in range(n_parts + 1)]
        commands, parts = [], []
        for number, (start, end) in enumerate(pairwise(bounds), start=1):
            suffix = f".part{number}" if n_parts > 1 else ""
            query_file = self.workdir / f"{label}{suffix}.query.fasta"
            part = self.workdir / f"{label}{suffix}.tsv"
            write_fasta(queries[start:end], query_file, use_keys=True)
            parts.append(part)
            commands.append(
                [
                    self.executable, "-query", str(query_file), "-db", str(database),
                    "-out", str(part), *self.options(),
                ]
            )  # fmt: skip
        with ThreadPoolExecutor(n_parts) as pool:
            list(pool.map(self._run, commands))
        self.commands.extend(" ".join(c) for c in commands)
        for part in parts:
            if not part.is_file():
                raise ToolExecutionError(f"{self.program} finished without writing {part}")
        if n_parts > 1:
            output.write_text("".join(p.read_text(encoding="utf-8") for p in parts), "utf-8")
            for part in parts:
                part.unlink()
        with output.open(encoding="utf-8") as handle:
            return parse_tabular(handle)

    def _run(self, command: list[str]) -> None:
        run_tool(command, "BLAST+")
