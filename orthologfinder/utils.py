"""Small helpers: external program lookup and execution, file opening, checksums."""

from __future__ import annotations

import gzip
import hashlib
import logging
import math
import shutil
import subprocess
from collections.abc import Sequence
from pathlib import Path
from typing import IO, Any, cast

from orthologfinder.errors import ToolExecutionError, ToolNotFoundError

logger = logging.getLogger("orthologfinder")

INSTALL_HINTS = {
    "BLAST+": "conda install -c conda-forge -c bioconda blast | brew install blast | "
    "apt install ncbi-blast+",
    "MAFFT": "conda install -c conda-forge -c bioconda mafft | brew install mafft | "
    "apt install mafft",
    "FastTree": "conda install -c conda-forge -c bioconda fasttree | brew install fasttree | "
    "apt install fasttree",
}


def find_tool(names: Sequence[str]) -> str | None:
    """Return the path of the first executable in ``names`` found on PATH."""
    for name in names:
        path = shutil.which(name)
        if path:
            return path
    return None


def require_tool(names: Sequence[str], package: str) -> str:
    """Like :func:`find_tool`, raising an actionable error when nothing is found."""
    path = find_tool(names)
    if path is None:
        hint = INSTALL_HINTS.get(package, "see the installation section of the README")
        raise ToolNotFoundError(
            f"{package} is required for this step but '{names[0]}' was not found on PATH. "
            f"Install it with one of: {hint}"
        )
    return path


def run_tool(command: Sequence[str], package: str) -> subprocess.CompletedProcess[str]:
    """Run an external program without a shell, raising on a non-zero exit status."""
    logger.debug("running: %s", " ".join(command))
    try:
        result = subprocess.run(list(command), capture_output=True, text=True, check=False)
    except OSError as exc:
        raise ToolExecutionError(f"{package} could not be started: {exc}") from exc
    if result.returncode != 0:
        detail = (result.stderr or result.stdout or "no error output").strip()[-1500:]
        raise ToolExecutionError(f"{package} failed (exit {result.returncode}): {detail}")
    return result


def tool_version(names: Sequence[str], args: Sequence[str]) -> str | None:
    """Return the first informative line printed by a tool, or None if unavailable."""
    path = find_tool(names)
    if path is None:
        return None
    try:
        result = subprocess.run(
            [path, *args], capture_output=True, text=True, check=False, timeout=30
        )
    except (OSError, subprocess.TimeoutExpired):
        return "installed (version unknown)"
    lines = (result.stdout + "\n" + result.stderr).strip().splitlines()
    return lines[0].strip() if lines else "installed (version unknown)"


def external_tool_status() -> dict[str, str | None]:
    """Versions of all optional external programs (None means not installed)."""
    return {
        "BLAST+": tool_version(["blastp"], ["-version"]),
        "MAFFT": tool_version(["mafft"], ["--version"]),
        "FastTree": tool_version(["FastTree", "fasttree", "FastTreeMP"], ["-expert"]),
    }


def open_text(path: Path) -> IO[str]:
    """Open a plain or gzip-compressed text file; compression is detected from content."""
    with path.open("rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return cast(IO[str], gzip.open(path, "rt", encoding="utf-8"))
    return path.open(encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def json_safe(value: Any) -> Any:
    """Convert numpy scalars and non-finite floats so that strict JSON can be written."""
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        items = sorted(value) if isinstance(value, (set, frozenset)) else value
        return [json_safe(v) for v in items]
    if hasattr(value, "item") and not isinstance(value, (str, bytes)):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, Path):
        return str(value)
    return value
