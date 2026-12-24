"""Shared fixtures. Unit tests never call external programs; integration tests do."""

from __future__ import annotations

import shutil
import sys
from collections.abc import Callable
from pathlib import Path

import pytest

from orthologfinder.models import HSP, Hit, SequenceRecord

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


def record(
    sequence: str, name: str = "s1", species: str = "Aus bus", key: str = "", file: str = "a.fa"
) -> SequenceRecord:
    return SequenceRecord(key or name, name, "", sequence, sequence, file, species)


def hit(query: str, subject: str, bits: float, **values: float) -> Hit:
    options: dict = {
        "pident": 80.0, "alignment_length": 100, "mismatch": 20, "gapopen": 0, "qstart": 1,
        "qend": 100, "sstart": 1, "send": 100, "evalue": 1e-50, "query_length": 100,
        "subject_length": 100, "query_coverage": 100.0, "subject_coverage": 100.0,
    }  # fmt: skip
    return Hit(query=query, subject=subject, bitscore=bits, **{**options, **values})


def hsp(query: str = "q", subject: str = "s", **values: float) -> HSP:
    options: dict = {
        "pident": 90.0, "length": 50, "mismatch": 5, "gapopen": 0, "qstart": 1, "qend": 50,
        "sstart": 1, "send": 50, "evalue": 1e-20, "bitscore": 100.0,
    }  # fmt: skip
    return HSP(query=query, subject=subject, **{**options, **values})


@pytest.fixture
def no_tools(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Simulate a computer without any optional external program."""
    empty = tmp_path / "empty_path"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))


@pytest.fixture
def write(tmp_path: Path) -> Callable[[str, str], Path]:
    def _write(name: str, text: str) -> Path:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    return _write


def needs(*programs: str) -> pytest.MarkDecorator:
    missing = [p for p in programs if shutil.which(p) is None]
    return pytest.mark.skipif(bool(missing), reason=f"not installed: {', '.join(missing)}")
