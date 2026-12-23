"""SoapNebConfig: defaults, INI names, and the values the client refuses."""

from pathlib import Path

import pytest
import yaml
from pydantic import ValidationError

from eon_schema.config.ini import model_to_ini_section, read_ini, write_ini
from eon_schema.config.models import SoapNebConfig

CONFIG_YAML = Path(__file__).resolve().parents[3] / "eon" / "config.yaml"


def test_the_band_stays_cartesian_by_default():
    assert SoapNebConfig().soap_neb_mode == "euclidean"


@pytest.mark.skipif(
    not CONFIG_YAML.is_file(), reason="eon/config.yaml ships with the eOn checkout"
)
def test_server_options_match_the_model():
    options = yaml.safe_load(CONFIG_YAML.read_text(encoding="utf-8"))
    server = {
        name: option["default"]
        for name, option in options["SOAP NEB"]["options"].items()
    }
    assert server == SoapNebConfig().model_dump()


def test_ini_round_trip(tmp_path: Path):
    configured = SoapNebConfig(
        soap_neb_mode="descriptor_riemannian",
        tikhonov_lambda=0.0,
        max_move=0.1,
        cutoff_radius=6.0,
        max_radial=5,
        max_angular=3,
    )
    path = write_ini(
        tmp_path / "config.ini", {"SOAP NEB": model_to_ini_section(configured)}
    )
    restored = SoapNebConfig(**read_ini(path)["SOAP NEB"])
    assert restored == configured


@pytest.mark.parametrize(
    "refused",
    [
        {"smoothing_width": 0.4},
        {"project_tangent_to_manifold": False},
        {"geodesic_descriptor_init": True},
    ],
)
def test_the_descriptor_band_refuses_what_it_cannot_do(refused):
    # The Cartesian band does not read these keys.
    assert SoapNebConfig(**refused).soap_neb_mode == "euclidean"
    with pytest.raises(ValidationError, match=next(iter(refused))):
        SoapNebConfig(soap_neb_mode="descriptor_riemannian", **refused)


@pytest.mark.parametrize(
    "field", ["max_move", "cutoff_radius", "density_width", "max_radial"]
)
def test_lengths_and_basis_sizes_are_positive(field):
    with pytest.raises(ValidationError):
        SoapNebConfig(**{field: 0})


def test_unknown_mode_is_refused():
    with pytest.raises(ValidationError):
        SoapNebConfig(soap_neb_mode="cosine")
