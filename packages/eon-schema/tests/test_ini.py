"""INI write / hydrate / validate helpers."""

from __future__ import annotations

from pathlib import Path

import pytest

from eon_schema.config import (
    MainConfig,
    DimerConfig,
    HessianConfig,
    PotentialConfig,
    XtsciConfig,
    allowed_keys,
    defaults_from_catalog,
    hydrate_ini,
    model_to_ini_section,
    models_to_ini,
    read_ini,
    unknown_ini_keys,
    write_ini,
    write_models_ini,
)


def test_write_and_read_roundtrip(tmp_path: Path):
    sections = {
        "Main": {"job": "saddle_search", "random_seed": 42},
        "Potential": {"potential": "lj"},
    }
    path = write_ini(tmp_path / "config.ini", sections)
    assert path.is_file()
    got = read_ini(path)
    assert got["Main"]["job"] == "saddle_search"
    assert got["Main"]["random_seed"] == "42"
    assert got["Potential"]["potential"] == "lj"


def test_write_ini_into_directory(tmp_path: Path):
    path = write_ini(tmp_path, {"Main": {"job": "point"}})
    assert path.name == "config.ini"
    assert read_ini(tmp_path)["Main"]["job"] == "point"


def test_defaults_from_catalog_main():
    d = defaults_from_catalog("Main")
    assert isinstance(d, dict)
    assert "job" in d
    assert "temperature" in d


def test_hydrate_user_overrides():
    user = {"Main": {"job": "minimization", "temperature": 500.0}}
    h = hydrate_ini(user, base_sections=["Main"])
    assert h["Main"]["job"] == "minimization"
    assert float(h["Main"]["temperature"]) == 500.0
    # defaults still present for unset keys
    assert "random_seed" in h["Main"] or "finite_difference" in h["Main"]


def test_unknown_ini_keys_flags_typos():
    bad = unknown_ini_keys(
        {"Main": {"job": "point", "not_a_real_key": 1}},
        covered_only=True,
    )
    assert "Main.not_a_real_key" in bad


def test_unknown_ini_keys_skips_uncovered_sections():
    # SocketNWChemPot is not an L0 covered section
    bad = unknown_ini_keys(
        {
            "Main": {"job": "point"},
            "SocketNWChemPot": {"unix_socket_path": "/tmp/x"},
        },
        covered_only=True,
    )
    assert not any(x.startswith("SocketNWChemPot") for x in bad)


def test_model_to_ini_section_xtsci_qn():
    opts = model_to_ini_section(
        XtsciConfig(method="lbfgs", qn_step="newton", precon="pair")
    )
    assert opts["method"] == "lbfgs"
    assert opts["qn_step"] == "newton"
    assert opts["precon"] == "pair"
    assert "xtsci_qn_step" not in opts


def test_model_to_ini_section_dimer_aliases():
    d = DimerConfig(dimer_improved=True, dimer_remove_rotation=False)
    opts = model_to_ini_section(d)
    assert opts["improved"] == "true"
    assert opts["remove_rotation"] == "false"
    assert "dimer_improved" not in opts


def test_write_models_ini(tmp_path: Path):
    path = write_models_ini(
        tmp_path / "job.ini",
        MainConfig(job="saddle_search", random_seed=7),
        PotentialConfig(potential="lj"),
        DimerConfig(),
        extra={"Debug": {"write_movies": True}},
        validate=True,
    )
    got = read_ini(path)
    assert got["Main"]["job"] == "saddle_search"
    assert got["Potential"]["potential"] == "lj"
    assert got["Dimer"]["improved"] == "true"
    assert got["Debug"]["write_movies"] == "true"


def test_models_to_ini_combined():
    secs = models_to_ini(MainConfig(job="point"), PotentialConfig(potential="emt"))
    assert set(secs) >= {"Main", "Potential"}


def test_rgpot_cutoff_alias_is_allowed():
    assert "cutOffRy" in allowed_keys("RgpotPot")
    assert "cutoff_ry" in allowed_keys("RgpotPot")
    bad = unknown_ini_keys({"RgpotPot": {"cutOffRy": 40, "not_a_key": 1}})
    assert "RgpotPot.cutOffRy" not in bad
    assert "RgpotPot.not_a_key" in bad


_RGCONF_INI = """\
[GPR Dimer]
rotation_opt_method = cg
translation_opt_method = lbfgs
divisor_t_dimer = 4
gpr_variance = 0.02
[SocketNWChemPot]
unix_socket_path = /tmp/nwchem.sock
[Lineb]
images = 3
energy = 0.25
"""


def test_resolve_ini_with_rgconf_canonical_fields():
    pytest.importorskip("rgconf")
    from eon_schema.config import resolve_ini_with_rgconf

    fields = resolve_ini_with_rgconf(_RGCONF_INI)
    assert fields["saddleSearch.gprDimer.rotationOptMethod"] == "cg"
    assert fields["saddleSearch.gprDimer.translationOptMethod"] == "lbfgs"
    assert fields["saddleSearch.gprDimer.divisorT"] == pytest.approx(4)
    assert fields["saddleSearch.gprDimer.gp.covarianceNoiseVariance"] == pytest.approx(
        0.02
    )
    assert fields["eonLegacy.socketNwchem.unixSocket"] == "/tmp/nwchem.sock"
    assert fields["lineb.images"] == pytest.approx(3)
    assert fields["lineb.energyEv"] == pytest.approx(0.25)
    detailed = resolve_ini_with_rgconf(_RGCONF_INI, detailed=True)
    assert detailed["profile"] == "eonLegacyIni"
    assert (
        detailed["fields"]["saddleSearch.gprDimer.rotationOptMethod"]["status"]
        == "explicitlySet"
    )


def test_hydrate_ini_with_rgconf_maps_aliases(tmp_path: Path):
    pytest.importorskip("rgconf")
    from eon_schema.config import hydrate_ini_with_rgconf

    path = tmp_path / "config.ini"
    path.write_text(_RGCONF_INI)
    hydrated, explicit = hydrate_ini_with_rgconf(path)
    assert explicit["GPR Dimer"]["rotation_opt_method"] == "cg"
    assert explicit["GPR Dimer"]["translation_opt_method"] == "lbfgs"
    assert explicit["GPR Dimer"]["divisor_t_dimer"] == pytest.approx(4)
    assert explicit["GPR Dimer"]["gpr_variance"] == pytest.approx(0.02)
    assert explicit["SocketNWChemPot"]["unix_socket_path"] == "/tmp/nwchem.sock"
    assert explicit["Lineb"]["images"] == pytest.approx(3)
    assert explicit["Lineb"]["energy"] == pytest.approx(0.25)
    assert hydrated["GPR Dimer"]["gpr_variance"] == pytest.approx(0.02)
    assert hydrated["Main"]["job"] == "minimization"
    assert "job" not in explicit.get("Main", {})


def test_resolve_ini_with_rgconf_canonicalizes_case_colon_and_spacing():
    pytest.importorskip("rgconf")
    from eon_schema.config import resolve_ini_with_rgconf

    fields = resolve_ini_with_rgconf(
        "[ gpr  dimer ] ; block\n"
        "Rotation_Opt_Method: cg\n"
        "[main]\n"
        "Temperature: 250\n"
    )
    assert fields["runtime.temperatureK"] == pytest.approx(250)
    assert fields["saddleSearch.gprDimer.rotationOptMethod"] == "cg"


def test_hydrate_ini_with_rgconf_canonicalizes_case_and_keeps_equals(tmp_path: Path):
    pytest.importorskip("rgconf")
    from eon_schema.config import hydrate_ini_with_rgconf

    path = tmp_path / "config.ini"
    path.write_text(
        "[ gpr  dimer ]\n"
        "Rotation_Opt_Method: cg\n"
        "gpr_variance = 0.02\n"
        "[SocketNWChemPot]\n"
        "unix_socket_path = /tmp/a=b=c\n"
    )
    hydrated, explicit = hydrate_ini_with_rgconf(path)
    assert explicit["GPR Dimer"]["rotation_opt_method"] == "cg"
    assert explicit["GPR Dimer"]["gpr_variance"] == pytest.approx(0.02)
    assert explicit["SocketNWChemPot"]["unix_socket_path"] == "/tmp/a=b=c"
    assert hydrated["GPR Dimer"]["rotation_opt_method"] == "cg"


def test_resolve_ini_with_rgconf_reports_unknown_and_multiline():
    pytest.importorskip("rgconf")
    from eon_schema.config import resolve_ini_with_rgconf

    with pytest.raises(ValueError, match="unknown parameter"):
        resolve_ini_with_rgconf(
            "[GPR Dimer]\nrotation_opt_method = cg\nnot_a_key = 1\n"
        )
    with pytest.raises(ValueError, match="expected key = value"):
        resolve_ini_with_rgconf(
            "[SocketNWChemPot]\n"
            "unix_socket_path = /tmp/nwchem.sock\n"
            "    continued\n"
        )


def test_hessian_fd_scheme_is_written_only_when_set():
    """A written default would override the instanton job's own default."""
    assert "fd_scheme" not in model_to_ini_section(HessianConfig())
    section = model_to_ini_section(HessianConfig(fd_scheme="one_sided"))
    assert section["fd_scheme"] == "one_sided"
