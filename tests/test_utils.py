import subprocess
import sys

import numpy as np
import pytest

from orthologfinder import utils
from orthologfinder.errors import ToolExecutionError, ToolNotFoundError


def test_run_tool():
    assert utils.run_tool([sys.executable, "-c", "print('ok')"], "X").stdout.strip() == "ok"
    with pytest.raises(ToolExecutionError, match=r"exit 3.*bad"):
        utils.run_tool(
            [sys.executable, "-c", "import sys; sys.stderr.write('bad'); sys.exit(3)"], "X"
        )
    with pytest.raises(ToolExecutionError, match="could not be started"):
        utils.run_tool(["/nonexistent/program"], "X")


def test_tools_are_optional(no_tools):
    assert set(utils.external_tool_status().values()) == {None}
    with pytest.raises(ToolNotFoundError, match="README"):
        utils.require_tool(["abc"], "Unknown")


def test_tool_version(monkeypatch):
    monkeypatch.setattr(utils, "find_tool", lambda names: sys.executable)
    assert utils.tool_version(["x"], ["--version"]).startswith("Python")
    assert utils.tool_version(["x"], ["-c", ""]) == "installed (version unknown)"

    def hang(*args, **kwargs):
        raise subprocess.TimeoutExpired("x", 1)

    monkeypatch.setattr(subprocess, "run", hang)
    assert utils.tool_version(["x"], []) == "installed (version unknown)"


def test_json_safe(tmp_path):
    data = {"a": np.float64(1.5), "b": float("nan"), "c": (np.int64(2), {"y", "x"}), 4: tmp_path}
    assert utils.json_safe(data) == {"a": 1.5, "b": None, "c": [2, ["x", "y"]], "4": str(tmp_path)}


def test_sha256(write):
    assert utils.sha256(write("x", "abc")).startswith("ba7816bf8f01cfea")
