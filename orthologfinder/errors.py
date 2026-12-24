"""Exception hierarchy. Every error carries the process exit code used by the CLI."""

from __future__ import annotations


class OrthologFinderError(Exception):
    """Base class for all expected errors."""

    exit_code = 1


class InputError(OrthologFinderError):
    """Input data or metadata is missing, malformed or fails validation."""

    exit_code = 3


class ConfigError(OrthologFinderError):
    """The configuration file or a parameter value is invalid."""

    exit_code = 3


class ToolNotFoundError(OrthologFinderError):
    """An optional external program is needed but is not installed."""

    exit_code = 4


class ToolExecutionError(OrthologFinderError):
    """An external program ran but failed or returned unusable output."""

    exit_code = 5
