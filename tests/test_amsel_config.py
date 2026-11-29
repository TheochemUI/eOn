"""AmselConfig fields are the [amsel] keys in eon/config.yaml."""
from __future__ import annotations

import textwrap
from pathlib import Path
from typing import get_args

import pytest
import yaml
from eon_schema.config import AmselConfig
from pydantic import ValidationError

from eon.config import ConfigClass

REPO = Path(__file__).resolve().parents[1]
YAML_PATH = REPO / "eon" / "config.yaml"

_AMSEL_KEYS = (
    "discover_decide",
    "e_min_init",
    "e_min_step",
    "e_min_floor",
    "cv_threshold",
    "on_error",
    "state_confidence",
    "reverse_barrier_tolerance",
    "relevant_rate_share",
    "category_alpha",
    "discover_wait_for_confidence",
    "displacement",
    "active_atoms",
    "direction_seed",
)


def _normalize(value: object) -> str:
    if isinstance(value, str):
        lowered = value.lower()
        if lowered in {"true", "false"}:
            return lowered
        try:
            return format(float(value), ".15g")
        except ValueError:
            return value
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int | float):
        return format(value, ".15g")
    return str(value)


def test_amsel_config_fields_match_config_yaml() -> None:
    raw = yaml.load(YAML_PATH.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    options = raw["amsel"]["options"]
    assert tuple(options) == _AMSEL_KEYS
    model_keys = set(AmselConfig.model_fields)
    assert model_keys == set(options)
    for key in _AMSEL_KEYS:
        info = AmselConfig.model_fields[key]
        assert _normalize(options[key]["default"]) == _normalize(info.default), key
    assert set(options["on_error"]["values"]) == {
        "fallback_single",
        "unavailable_mcamc",
        "raise",
    }


def test_eon_schema_reexports_amsel_config() -> None:
    from eon.schema import AmselConfig as FromEon

    assert FromEon is AmselConfig


_ENUMS = {
    "displacement": ("eon", "direction_cover"),
    "active_atoms": ("decaf_clustering", "median_outlier"),
    "state_confidence": (
        "heuristic",
        "good-turing",
        "reverse-capped",
        "two-sided",
        "coverage",
    ),
}


def _load(directory, body):
    path = directory / "config.ini"
    path.write_text(
        textwrap.dedent(
            f"""
            [Main]
            job = akmc
            temperature = 600

            [Paths]
            main_directory = {directory}
            """
        ).lstrip()
        + textwrap.dedent(body)
    )
    cfg = ConfigClass()
    cfg.init(str(path))
    return cfg


def _rejected(directory, body, capsys):
    with pytest.raises(SystemExit) as caught:
        _load(directory, body)
    assert caught.value.code == 1
    return capsys.readouterr().err


@pytest.mark.parametrize("key", sorted(_ENUMS))
def test_an_enumerated_key_lists_the_same_values_everywhere(key) -> None:
    raw = yaml.load(YAML_PATH.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    assert tuple(raw["amsel"]["options"][key]["values"]) == _ENUMS[key]
    assert get_args(AmselConfig.model_fields[key].annotation) == _ENUMS[key]


@pytest.mark.parametrize("key", sorted(_ENUMS))
def test_a_value_outside_the_list_is_rejected(key, tmp_path, capsys) -> None:
    for value in _ENUMS[key]:
        cfg = _load(tmp_path, f"[amsel]\n{key} = {value}\n")
        assert getattr(cfg, f"amsel_{key}") == value
        AmselConfig(**{key: value})
    err = _rejected(tmp_path, f"[amsel]\n{key} = nonsense\n", capsys)
    assert "nonsense" in err and "should be one of" in err
    with pytest.raises(ValidationError):
        AmselConfig(**{key: "nonsense"})


def test_the_keys_without_a_section_take_the_yaml_defaults(tmp_path) -> None:
    raw = yaml.load(YAML_PATH.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    options = raw["amsel"]["options"]
    cfg = _load(tmp_path, "")
    for key in _AMSEL_KEYS:
        got = getattr(cfg, f"amsel_{key}")
        assert _normalize(got) == _normalize(options[key]["default"]), key
    assert cfg.amsel_discover_decide is False
    assert cfg.amsel_on_error == "fallback_single"
    assert cfg.sb_amsel_cv_threshold == 10.0


def test_a_negative_direction_seed_is_rejected_at_load(tmp_path, capsys) -> None:
    assert _load(tmp_path, "[amsel]\ndirection_seed = 0\n").amsel_direction_seed == 0
    assert _load(tmp_path, "[amsel]\ndirection_seed = 9\n").amsel_direction_seed == 9
    err = _rejected(tmp_path, "[amsel]\ndirection_seed = -1\n", capsys)
    assert "direction_seed" in err and "negative" in err
    with pytest.raises(ValidationError):
        AmselConfig(direction_seed=-1)


def test_a_section_in_the_wrong_case_is_rejected(tmp_path, capsys) -> None:
    err = _rejected(tmp_path, "[AMSEL]\ndisplacement = direction_cover\n", capsys)
    assert '"[AMSEL]" must be written "[amsel]"' in err
    err = _rejected(tmp_path, "[akmc]\nconfidence = 0.5\n", capsys)
    assert '"[akmc]" must be written "[AKMC]"' in err
    err = _rejected(tmp_path, "[Amsle]\ndisplacement = eon\n", capsys)
    assert 'unknown section "Amsle"' in err


def test_direction_cover_needs_a_client_that_loads_the_start(tmp_path, capsys) -> None:
    cover = "[amsel]\ndisplacement = direction_cover\n"
    assert _load(tmp_path, cover).amsel_displacement == "direction_cover"
    loaded = _load(tmp_path, cover + "[Saddle Search]\nclient_displace_type = load\n")
    assert loaded.amsel_displacement == "direction_cover"
    for kind in ("random", "not_fcc_hcp_coordinated", "listed_atoms"):
        err = _rejected(
            tmp_path,
            cover + f"[Saddle Search]\nclient_displace_type = {kind}\n",
            capsys,
        )
        assert "client_displace_type = load" in err and kind in err
    # Without amsel starts the key is the user's to set.
    plain = _load(tmp_path, "[Saddle Search]\nclient_displace_type = random\n")
    assert plain.amsel_displacement == "eon"


def test_direction_cover_is_refused_without_the_record_corpus(
    tmp_path, capsys, monkeypatch
) -> None:
    import sys

    cover = "[amsel]\ndisplacement = direction_cover\n"
    assert _load(tmp_path, cover).amsel_displacement == "direction_cover"
    # None in sys.modules makes the import fail as a missing module does.
    monkeypatch.setitem(sys.modules, "readcon_db", None)
    err = _rejected(tmp_path, cover, capsys)
    assert "readcon_db" in err and "search records" in err
    # Without amsel starts nothing needs the corpus.
    assert _load(tmp_path, "[amsel]\ndisplacement = eon\n").amsel_displacement == "eon"


def test_direction_cover_is_refused_with_server_side_searches(tmp_path, capsys) -> None:
    server = "[AKMC]\nserver_side_process_search = true\n[Prefactor]\ndefault_value = 1e13\n"
    assert _load(tmp_path, server).akmc_server_side_process_search is True
    err = _rejected(
        tmp_path, server + "[amsel]\ndisplacement = direction_cover\n", capsys
    )
    assert "server_side_process_search" in err and "search records" in err


def test_the_coverage_score_needs_the_search_records(tmp_path, capsys) -> None:
    scored = "[AKMC]\nconfidence_scheme = amsel\n[amsel]\nstate_confidence = coverage\n"
    err = _rejected(tmp_path, scored, capsys)
    assert "state_confidence = coverage" in err and "direction_cover" in err
    cfg = _load(tmp_path, scored + "displacement = direction_cover\n")
    assert cfg.amsel_state_confidence == "coverage"
    # The defaults are the ones amsel uses.
    assert cfg.amsel_relevant_rate_share == 0.01
    assert cfg.amsel_category_alpha == 0.5
    # Selected and not used: eOn's own scheme scores the run.
    assert _load(tmp_path, "[amsel]\nstate_confidence = coverage\n").akmc_confidence_scheme == "old"


@pytest.mark.parametrize(
    "line, word",
    [
        ("relevant_rate_share = 0", "relevant_rate_share"),
        ("relevant_rate_share = 1", "relevant_rate_share"),
        ("relevant_rate_share = -0.1", "relevant_rate_share"),
        ("category_alpha = 0", "category_alpha"),
        ("category_alpha = -1", "category_alpha"),
    ],
)
def test_the_coverage_parameters_are_checked_at_load(tmp_path, capsys, line, word) -> None:
    assert word in _rejected(tmp_path, f"[amsel]\n{line}\n", capsys)
    cfg = _load(tmp_path, "[amsel]\nrelevant_rate_share = 0.05\ncategory_alpha = 1\n")
    assert cfg.amsel_relevant_rate_share == 0.05 and cfg.amsel_category_alpha == 1.0
    with pytest.raises(ValidationError):
        AmselConfig(relevant_rate_share=1.0)
    with pytest.raises(ValidationError):
        AmselConfig(category_alpha=0.0)
