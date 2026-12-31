"""Optional rgconf resolution on ConfigClass.

Skipped when rgconf is not installed. A missing library, and a file the
catalog refuses, leave ``rgconf_fields`` as None and do not change the
config.ini checks.
"""

from __future__ import annotations

import configparser
import sys
from types import SimpleNamespace

import pytest

from eon.config import ConfigClass


_COVERED = """\
[Main]
temperature = 250
[GPR Dimer]
rotation_opt_method = lbfgs
translation_opt_method = lbfgs
divisor_t_dimer = 4
gpr_variance = 0.02
[SocketNWChemPot]
unix_socket_path = /tmp/nwchem.sock
"""


def test_resolve_rgconf_fields_keeps_v060_aliases():
    pytest.importorskip("rgconf")
    detailed = ConfigClass.resolve_rgconf_fields(
        "[GPR Dimer]\n"
        "rotation_opt_method = cg\n"
        "translation_opt_method = lbfgs\n"
        "divisor_t_dimer = 4\n"
        "gpr_variance = 0.02\n"
        "[SocketNWChemPot]\n"
        "unix_socket_path = /tmp/nwchem.sock\n"
        "[Lineb]\n"
        "images = 3\n"
        "energy = 0.25\n"
        "[NotARealSection]\n"
        "foo = 1\n",
        "snippet.ini",
    )
    assert detailed is not None
    assert detailed["profile"] == "eonLegacyIni"
    fields = detailed["fields"]
    assert fields["saddleSearch.gprDimer.rotationOptMethod"]["value"] == "cg"
    assert fields["saddleSearch.gprDimer.rotationOptMethod"]["status"] == "explicitlySet"
    assert fields["saddleSearch.gprDimer.translationOptMethod"]["value"] == "lbfgs"
    assert fields["saddleSearch.gprDimer.divisorT"]["value"] == pytest.approx(4)
    assert fields["saddleSearch.gprDimer.gp.covarianceNoiseVariance"]["value"] == pytest.approx(
        0.02
    )
    assert fields["eonLegacy.socketNwchem.unixSocket"]["value"] == "/tmp/nwchem.sock"
    assert fields["lineb.images"]["value"] == pytest.approx(3)
    assert fields["lineb.energyEv"]["value"] == pytest.approx(0.25)


def test_unknown_only_document_has_no_rgconf_fields():
    pytest.importorskip("rgconf")
    assert ConfigClass.resolve_rgconf_fields("[NotARealSection]\nfoo = 1\n") is None


def test_config_init_records_rgconf_fields(tmp_path):
    pytest.importorskip("rgconf")
    path = tmp_path / "config.ini"
    path.write_text(_COVERED)
    cfg = ConfigClass()
    cfg.init(str(path))
    assert cfg.main_temperature == pytest.approx(250)
    fields = cfg.rgconf_fields
    assert fields is not None
    assert fields["profile"] == "eonLegacyIni"
    body = fields["fields"]
    assert body["runtime.temperatureK"]["value"] == pytest.approx(250)
    assert body["runtime.temperatureK"]["status"] == "explicitlySet"
    assert body["saddleSearch.gprDimer.rotationOptMethod"]["value"] == "lbfgs"
    assert body["saddleSearch.gprDimer.translationOptMethod"]["value"] == "lbfgs"
    assert body["saddleSearch.gprDimer.divisorT"]["value"] == pytest.approx(4)
    assert body["saddleSearch.gprDimer.gp.covarianceNoiseVariance"]["value"] == pytest.approx(
        0.02
    )
    assert body["eonLegacy.socketNwchem.unixSocket"]["value"] == "/tmp/nwchem.sock"
    assert body["eonLegacy.socketNwchem.unixSocket"]["status"] == "explicitlySet"


# eOn takes both values. The catalog of rgconf 0.6.0 lists neither.
_OUTSIDE_THE_CATALOG = """\
[Main]
random_seed = -1
temperature = 250
[Potential]
potential = emt
"""


def _assert_loads_without_fields(tmp_path, capsys):
    path = tmp_path / "config.ini"
    path.write_text(_OUTSIDE_THE_CATALOG)
    cfg = ConfigClass()
    cfg.init(str(path))
    assert cfg.main_temperature == pytest.approx(250)
    assert cfg.main_random_seed is None
    assert cfg.rgconf_fields is None
    err = capsys.readouterr().err
    assert "rgconf did not resolve the configuration" in err
    return err


def test_config_init_accepts_values_outside_the_catalog(tmp_path, capsys):
    pytest.importorskip("rgconf")
    with pytest.raises(ValueError):
        ConfigClass.resolve_rgconf_fields(_OUTSIDE_THE_CATALOG)
    _assert_loads_without_fields(tmp_path, capsys)


def test_config_init_reports_a_refusal_and_goes_on(tmp_path, monkeypatch, capsys):
    """The same path where rgconf is not installed."""
    alias = {"format": "ini", "section": "Potential", "key": "potential"}
    catalog = {"params": [{"key": "potential.kind", "aliases": [alias]}]}

    def refuse(profile, text, path):
        assert "potential = emt" in text
        raise ValueError("potential: value `emt` is not one of none, nwchem")

    fake = SimpleNamespace(catalog=lambda: catalog, resolve_ini_detailed=refuse)
    monkeypatch.setitem(sys.modules, "rgconf", fake)
    err = _assert_loads_without_fields(tmp_path, capsys)
    assert "potential: value `emt`" in err


def test_resolve_rgconf_fields_canonicalizes_case_colon_and_spacing():
    pytest.importorskip("rgconf")
    detailed = ConfigClass.resolve_rgconf_fields(
        "[ gpr  dimer ] ; block\n"
        "Rotation_Opt_Method: cg\n"
        "[main] # primary\n"
        "Temperature: 250\n"
        "[NotARealSection]\n"
        "foo = 1\n",
        "snippet.ini",
    )
    assert detailed is not None
    assert detailed["fields"]["runtime.temperatureK"]["value"] == pytest.approx(250)
    assert detailed["fields"]["runtime.temperatureK"]["status"] == "explicitlySet"
    assert detailed["fields"]["saddleSearch.gprDimer.rotationOptMethod"]["value"] == "cg"
    assert (
        detailed["fields"]["saddleSearch.gprDimer.rotationOptMethod"]["status"]
        == "explicitlySet"
    )


def test_resolve_rgconf_fields_keeps_equals_inside_values():
    pytest.importorskip("rgconf")
    detailed = ConfigClass.resolve_rgconf_fields(
        "[SocketNWChemPot]\nunix_socket_path = /tmp/a=b=c\n"
    )
    assert detailed is not None
    assert (
        detailed["fields"]["eonLegacy.socketNwchem.unixSocket"]["value"]
        == "/tmp/a=b=c"
    )


def test_resolve_rgconf_fields_preserves_hash_inside_text():
    pytest.importorskip("rgconf")
    detailed = ConfigClass.resolve_rgconf_fields(
        "[SocketNWChemPot]\nunix_socket_path = /tmp/foo#bar\n"
    )
    assert detailed is not None
    assert (
        detailed["fields"]["eonLegacy.socketNwchem.unixSocket"]["value"]
        == "/tmp/foo#bar"
    )


@pytest.mark.parametrize(
    "value", ["/tmp/a;b", "/tmp/a # b", "/tmp/a ; b", "/tmp/it's#b", '/tmp/"a"#b']
)
def test_resolve_rgconf_fields_reads_text_as_the_server_does(value):
    pytest.importorskip("rgconf")
    text = "[SocketNWChemPot]\nunix_socket_path = %s\n" % value
    parser = configparser.ConfigParser()
    parser.read_string(text)
    assert parser.get("SocketNWChemPot", "unix_socket_path") == value
    detailed = ConfigClass.resolve_rgconf_fields(text)
    assert (
        detailed["fields"]["eonLegacy.socketNwchem.unixSocket"]["value"] == value
    )


@pytest.mark.parametrize(
    ("value", "sent"),
    [
        ("/tmp/eon.sock", "/tmp/eon.sock"),
        ("/tmp/a#b", '"/tmp/a#b"'),
        ("/tmp/a;b", '"/tmp/a;b"'),
        ('"/tmp/a#b"', '"/tmp/a#b"'),
        ("'/tmp/a#b'", "'/tmp/a#b'"),
        ("/tmp/it's#b", '"/tmp/it\'s#b"'),
        ('"a" # "b"', '\'"a" # "b"\''),
    ],
)
def test_rgconf_gets_hash_and_semicolon_in_quotes(monkeypatch, value, sent):
    """rgconf 0.7.0 starts a comment at a ``#`` or ``;`` outside quotes."""
    alias = {
        "format": "ini",
        "section": "SocketNWChemPot",
        "key": "unix_socket_path",
    }
    catalog = {"params": [{"key": "eonLegacy.socketNwchem.unixSocket",
                           "aliases": [alias]}]}
    fake = SimpleNamespace(
        catalog=lambda: catalog,
        resolve_ini_detailed=lambda profile, text, path: text,
    )
    monkeypatch.setitem(sys.modules, "rgconf", fake)
    text = ConfigClass.resolve_rgconf_fields(
        "[SocketNWChemPot]\nunix_socket_path = %s\n" % value
    )
    assert text == "[SocketNWChemPot]\nunix_socket_path = %s\n" % sent


def test_a_hash_beside_both_kinds_of_quotes_is_refused(monkeypatch):
    alias = {"format": "ini", "section": "Main", "key": "note"}
    fake = SimpleNamespace(
        catalog=lambda: {"params": [{"key": "main.note", "aliases": [alias]}]},
        resolve_ini_detailed=lambda profile, text, path: text,
    )
    monkeypatch.setitem(sys.modules, "rgconf", fake)
    with pytest.raises(ValueError, match="both kinds of quotes"):
        ConfigClass.resolve_rgconf_fields("[Main]\nnote = it's \"a\" # b\n")


def test_resolve_rgconf_fields_does_not_truncate_multiline_values():
    pytest.importorskip("rgconf")
    with pytest.raises(ValueError, match="expected key = value"):
        ConfigClass.resolve_rgconf_fields(
            "[SocketNWChemPot]\n"
            "unix_socket_path = /tmp/nwchem.sock\n"
            "    continued\n"
            "[Main]\n"
            "temperature = 250\n"
        )


def test_resolve_rgconf_fields_validation_error_is_not_none():
    pytest.importorskip("rgconf")
    with pytest.raises(ValueError):
        ConfigClass.resolve_rgconf_fields("[Main]\ntemperature = 250 ; K\n")
    with pytest.raises(ValueError):
        ConfigClass.resolve_rgconf_fields(
            "[Main]\ntemperature = 250\n[main]\ntemperature = 100\n"
        )


def test_resolve_rgconf_fields_missing_runtime_is_none(monkeypatch):
    pytest.importorskip("rgconf")
    import rgconf

    def boom():
        raise RuntimeError(
            "neither rgconf._core nor librgconf_c_abi is available"
        )

    monkeypatch.setattr(rgconf, "catalog", boom)
    assert ConfigClass.resolve_rgconf_fields("[Main]\ntemperature = 1\n") is None


def test_resolve_rgconf_fields_does_not_swallow_other_errors(monkeypatch):
    pytest.importorskip("rgconf")
    import rgconf

    def boom():
        raise AttributeError("catalog shape")

    monkeypatch.setattr(rgconf, "catalog", boom)
    with pytest.raises(AttributeError):
        ConfigClass.resolve_rgconf_fields("[Main]\ntemperature = 1\n")


def test_resolve_rgconf_fields_missing_import_is_none(monkeypatch):
    import builtins

    real = builtins.__import__

    def blocked(name, globals=None, locals=None, fromlist=(), level=0):
        if name == "rgconf" or (isinstance(name, str) and name.startswith("rgconf.")):
            raise ImportError("rgconf is not installed")
        return real(name, globals, locals, fromlist, level)

    monkeypatch.setattr(builtins, "__import__", blocked)
    monkeypatch.delitem(sys.modules, "rgconf", raising=False)
    assert ConfigClass.resolve_rgconf_fields("[Main]\ntemperature = 1\n") is None
