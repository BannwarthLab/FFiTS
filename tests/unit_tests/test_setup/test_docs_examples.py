"""The config files shown in the documentation (docs/source/examples) must stay valid."""

from dataclasses import fields
from pathlib import Path

import pytest

from ffits.datatype.calculation_data import CalculationData, load_toml

DOCS_EXAMPLES = Path(__file__).resolve().parents[3] / "docs" / "source" / "examples"
DOC_CONFIGS = sorted(DOCS_EXAMPLES.glob("*.toml"))

# section in the TOML file -> attribute of CalculationData
SECTIONS = {
    ("system",): "system",
    ("reactant", "path"): "reactant_path",
    ("reactant", "calculation"): "reactant_calc",
    ("product", "path"): "product_path",
    ("product", "calculation"): "product_calc",
    ("ts_guess", "path"): "ts_path",
    ("ts_guess", "calculation"): "ts_calc",
    ("postprocessing",): "postprocessing",
}
# keywords that are documented as "not set" / "not used" instead of being listed
NOT_IN_FULL_CONFIG = {
    "system": {"xtb_input_name", "xtb_alpb_solvent"},
    "reactant_path": {"xyz_filename"},
    "product_path": {"xyz_filename"},
    "ts_path": {"xyz_filename", "wbo_filename", "hessian_filename"},
}


def test_docs_examples_exist():
    assert DOC_CONFIGS, f"No example configs found in {DOCS_EXAMPLES}"


@pytest.mark.parametrize("path", DOC_CONFIGS, ids=lambda p: p.name)
def test_docs_example_config_is_valid(path):
    """Every example config only uses existing sections and keywords."""
    CalculationData.from_config(str(path), test=True)


def _section(data: dict, keys: tuple) -> dict:
    for key in keys:
        data = data.get(key, {})
    return data


def test_full_config_lists_every_keyword():
    """full_config.toml documents every config keyword."""
    data = load_toml(str(DOCS_EXAMPLES / "full_config.toml"))
    cd = CalculationData.from_default()
    for keys, attr in SECTIONS.items():
        expected = {f.name for f in fields(getattr(cd, attr))}
        expected -= NOT_IN_FULL_CONFIG.get(attr, set())
        assert set(_section(data, keys)) == expected, f"[{'.'.join(keys)}]"


def test_full_config_has_default_values():
    """The values in full_config.toml are the defaults of the code."""
    data = load_toml(str(DOCS_EXAMPLES / "full_config.toml"))
    cd = CalculationData.from_default()
    for keys, attr in SECTIONS.items():
        defaults = getattr(cd, attr)
        for key, value in _section(data, keys).items():
            assert value == getattr(defaults, key), f"[{'.'.join(keys)}] {key}"
