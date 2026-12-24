import dataclasses

import pytest
import yaml

from orthologfinder.config import AnalysisConfig, default_config_text, load_config
from orthologfinder.errors import ConfigError


def test_packaged_yaml_equals_code_defaults(write):
    assert load_config(write("c.yaml", default_config_text())).to_dict() == (
        AnalysisConfig().to_dict()
    )
    documented = yaml.safe_load(default_config_text())
    assert set(documented) == {f.name for f in dataclasses.fields(AnalysisConfig)}


def test_precedence_and_coercion(write):
    path = write("c.yaml", "search:\n  evalue: 1e-9\n  threads: 3\nalignment:\n  enabled: false\n"
                           "scoring:\n  weights:\n    synteny: 0\nrbh:\n")  # fmt: skip
    config = load_config(path, {"search": {"threads": 2}})
    assert config.search.evalue == 1e-9 and config.search.threads == 2
    assert config.alignment.enabled == "false"
    assert config.scoring.weights["synteny"] == 0 and config.scoring.weights["identity"] == 1


@pytest.mark.parametrize(
    "text",
    [
        "nope:\n  a: 1\n",
        "search:\n  nope: 1\n",
        "search: 5\n",
        "- a\n",
        "a: [\n",
        "search:\n  threads: 1.5\n",
        "search:\n  threads: true\n",
        "search:\n  soft_masking: 3\n",
        "search:\n  engine: 3\n",
        "search:\n  engine: diamond\n",
        "search:\n  min_identity: 130\n",
        "search:\n  evalue: 0\n",
        "search:\n  outfmt: 5\n",
        "search:\n  threads: 0\n",
        "scoring:\n  evalue_cap: 0\n",
        "scoring:\n  weights:\n    magic: 1\n",
        "scoring:\n  weights:\n    identity: -1\n",
        "scoring:\n  weights:\n    identity: x\n",
        "scoring:\n  strong_band: 0.5\n  moderate_band: 0.7\n",
    ],
)
def test_invalid_configuration_is_rejected(write, text):
    with pytest.raises(ConfigError):
        load_config(write("c.yaml", text))


def test_all_zero_weights_and_missing_file(tmp_path):
    config = AnalysisConfig()
    config.scoring.weights = {}
    with pytest.raises(ConfigError, match="at least one"):
        config.validate()
    with pytest.raises(ConfigError, match="cannot read"):
        load_config(tmp_path / "none.yaml")
