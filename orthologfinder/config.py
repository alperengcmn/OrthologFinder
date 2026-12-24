"""Typed configuration: defaults, YAML loading, overrides and validation."""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path
from typing import Any, get_type_hints

import yaml

from orthologfinder.errors import ConfigError

COMPONENTS = (
    "identity",
    "query_coverage",
    "subject_coverage",
    "evalue",
    "reciprocity",
    "alignment_quality",
    "phylogeny",
    "synteny",
)


@dataclass
class PreprocessingConfig:
    molecule: str = "auto"
    skip_invalid: bool = False
    species_from_filename: bool = False
    longest_isoform: bool = False


@dataclass
class SearchConfig:
    engine: str = "auto"
    evalue: float = 1e-5
    min_identity: float = 30.0
    min_query_coverage: float = 70.0
    min_subject_coverage: float = 70.0
    max_target_seqs: int = 50
    threads: int = 1
    outfmt: int = 6
    blastn_task: str = "blastn"
    soft_masking: bool = True
    smith_waterman_traceback: bool = True


@dataclass
class RBHConfig:
    method: str = "rbh"
    tie_tolerance_bits: float = 0.0
    high_min_identity: float = 40.0
    high_min_coverage: float = 80.0
    high_max_evalue: float = 1e-20
    high_max_margin: float = 0.9


@dataclass
class AlignmentConfig:
    enabled: str = "auto"
    strategy: str = "auto"
    max_families: int = 200
    max_sequences: int = 300
    cluster_identity: float = 0.7


@dataclass
class PhylogenyConfig:
    enabled: str = "auto"
    rooting: str = "midpoint"
    min_support: float = 0.7


@dataclass
class SyntenyConfig:
    enabled: str = "auto"
    window: int = 5
    min_assessable: int = 2
    supported_score: float = 0.5
    supported_min_shared: int = 2


def _default_weights() -> dict[str, float]:
    return {
        name: 2.0 if name in ("reciprocity", "phylogeny", "synteny") else 1.0 for name in COMPONENTS
    }


@dataclass
class ScoringConfig:
    weights: dict[str, float] = field(default_factory=_default_weights)
    evalue_cap: float = 50.0
    strong_band: float = 0.8
    moderate_band: float = 0.6
    sensitivity_perturbation: float = 0.5
    sensitivity_samples: int = 200
    seed: int = 20260101


@dataclass
class VisualizationConfig:
    dpi: int = 300
    max_labels: int = 40
    max_network_nodes: int = 150


@dataclass
class AnalysisConfig:
    preprocessing: PreprocessingConfig = field(default_factory=PreprocessingConfig)
    search: SearchConfig = field(default_factory=SearchConfig)
    rbh: RBHConfig = field(default_factory=RBHConfig)
    alignment: AlignmentConfig = field(default_factory=AlignmentConfig)
    phylogeny: PhylogenyConfig = field(default_factory=PhylogenyConfig)
    synteny: SyntenyConfig = field(default_factory=SyntenyConfig)
    scoring: ScoringConfig = field(default_factory=ScoringConfig)
    visualization: VisualizationConfig = field(default_factory=VisualizationConfig)

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)

    def validate(self) -> AnalysisConfig:
        """Check ranges and choices; returns self so that calls can be chained."""
        s, r, sc = self.search, self.rbh, self.scoring
        _choice(
            "preprocessing.molecule", self.preprocessing.molecule, ("auto", "dna", "rna", "protein")
        )
        _choice("search.engine", s.engine, ("auto", "blast", "builtin"))
        _choice("search.blastn_task", s.blastn_task, ("blastn", "dc-megablast", "megablast"))
        _choice("search.outfmt", s.outfmt, (6, 7))
        _choice("rbh.method", r.method, ("rbh", "rbh-only"))
        _choice("alignment.strategy", self.alignment.strategy, ("auto", "linsi", "ginsi", "einsi"))
        _choice("phylogeny.rooting", self.phylogeny.rooting, ("midpoint", "as_given"))
        for section in ("alignment", "phylogeny", "synteny"):
            _choice(f"{section}.enabled", getattr(self, section).enabled, ("auto", "true", "false"))
        for name in ("min_identity", "min_query_coverage", "min_subject_coverage"):
            _range(f"search.{name}", getattr(s, name), 0, 100)
        _range("rbh.high_min_identity", r.high_min_identity, 0, 100)
        _range("rbh.high_min_coverage", r.high_min_coverage, 0, 100)
        _range("rbh.high_max_margin", r.high_max_margin, 0, 1)
        _range("rbh.high_max_evalue", r.high_max_evalue, 0, None)
        _range("rbh.tie_tolerance_bits", r.tie_tolerance_bits, 0, None)
        _range("phylogeny.min_support", self.phylogeny.min_support, 0, 1)
        _range("alignment.cluster_identity", self.alignment.cluster_identity, 0, 1)
        _range("alignment.max_families", self.alignment.max_families, 0, None)
        _range("alignment.max_sequences", self.alignment.max_sequences, 2, None)
        _range("synteny.window", self.synteny.window, 1, None)
        _range("synteny.min_assessable", self.synteny.min_assessable, 1, None)
        _range("synteny.supported_min_shared", self.synteny.supported_min_shared, 1, None)
        _range("synteny.supported_score", self.synteny.supported_score, 0, 1)
        _range("search.max_target_seqs", s.max_target_seqs, 1, None)
        _range("search.threads", s.threads, 1, None)
        _range("scoring.moderate_band", sc.moderate_band, 0, sc.strong_band)
        _range("scoring.strong_band", sc.strong_band, 0, 1)
        _range("scoring.sensitivity_perturbation", sc.sensitivity_perturbation, 0, 1)
        _range("scoring.sensitivity_samples", sc.sensitivity_samples, 0, None)
        _range("visualization.dpi", self.visualization.dpi, 50, 1200)
        if s.evalue <= 0:
            raise ConfigError("search.evalue must be greater than 0")
        if sc.evalue_cap <= 0:
            raise ConfigError("scoring.evalue_cap must be greater than 0")
        unknown = set(sc.weights) - set(COMPONENTS)
        if unknown:
            raise ConfigError(f"unknown scoring weights: {', '.join(sorted(unknown))}")
        for name in COMPONENTS:
            sc.weights.setdefault(name, 0.0)
            _range(f"scoring.weights.{name}", sc.weights[name], 0, None)
        if sum(sc.weights.values()) <= 0:
            raise ConfigError("at least one scoring weight must be greater than 0")
        return self


def _choice(name: str, value: object, allowed: tuple[object, ...]) -> None:
    if value not in allowed:
        raise ConfigError(f"{name} must be one of {', '.join(map(str, allowed))}; got {value!r}")


def _range(name: str, value: float, low: float, high: float | None) -> None:
    if value < low or (high is not None and value > high):
        limit = f"between {low} and {high}" if high is not None else f"at least {low}"
        raise ConfigError(f"{name} must be {limit}; got {value}")


def _coerce(name: str, value: Any, kind: Any) -> Any:
    if kind is bool:
        if isinstance(value, bool):
            return value
    elif kind is str:
        if isinstance(value, bool):  # YAML true/false for the "enabled" switches
            return str(value).lower()
        if isinstance(value, str):
            return value
    elif isinstance(value, dict):
        try:
            return {str(k): float(v) for k, v in value.items()}
        except (TypeError, ValueError):
            pass
    elif not isinstance(value, bool):
        try:  # float() also accepts "1e-5", which YAML 1.1 reads as a string
            number = float(value)
            if kind is float:
                return number
            if number == int(number):
                return int(number)
        except (TypeError, ValueError, OverflowError):
            pass
    raise ConfigError(f"{name}: invalid value {value!r}")


def apply_overrides(config: AnalysisConfig, values: dict[str, Any]) -> AnalysisConfig:
    """Apply a nested mapping (section -> option -> value). Unknown names are errors."""
    for section_name, options in values.items():
        section = getattr(config, section_name, None)
        if not dataclasses.is_dataclass(section):
            raise ConfigError(f"unknown configuration section: {section_name}")
        if options is None:
            continue
        if not isinstance(options, dict):
            raise ConfigError(f"section {section_name} must contain key: value pairs")
        hints = get_type_hints(type(section))
        for key, value in options.items():
            if key not in hints:
                raise ConfigError(f"unknown option: {section_name}.{key}")
            coerced = _coerce(f"{section_name}.{key}", value, hints[key])
            if isinstance(coerced, dict):
                coerced = {**getattr(section, key), **coerced}
            setattr(section, key, coerced)
    return config


def load_config(
    path: Path | None = None, overrides: dict[str, Any] | None = None
) -> AnalysisConfig:
    """Built-in defaults, then the YAML file, then ``overrides``; validated."""
    config = AnalysisConfig()
    if path is not None:
        try:
            data = yaml.safe_load(path.read_text(encoding="utf-8"))
        except OSError as exc:
            raise ConfigError(f"cannot read configuration file {path}: {exc}") from exc
        except yaml.YAMLError as exc:
            raise ConfigError(f"{path} is not valid YAML: {exc}") from exc
        if data is not None:
            if not isinstance(data, dict):
                raise ConfigError(f"{path} must contain sections with key: value pairs")
            apply_overrides(config, data)
    if overrides:
        apply_overrides(config, overrides)
    return config.validate()


def default_config_text() -> str:
    """The commented default YAML shipped with the package."""
    return (
        resources.files("orthologfinder")
        .joinpath("defaults/default.yaml")
        .read_text(encoding="utf-8")
    )
