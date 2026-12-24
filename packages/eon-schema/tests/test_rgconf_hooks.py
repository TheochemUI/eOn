"""rgconf 0.6.0 hooks do not require the native extension."""

from __future__ import annotations

from enum import Enum

import pytest

from eon_schema._deps import ensure_import
from eon_schema.config import rgconf as hooks
from eon_schema.config.rgconf import (
    EON_LEGACY_INI,
    EON_SERVER_YAML,
    hydrate_ini_with_rgconf,
    render_ini,
    resolve_ini_with_rgconf,
)


class _FakeRgconf:
    def catalog(self):
        return {
            "params": [
                {
                    "key": "lineb.energyEv",
                    "aliases": [
                        {"format": "ini", "section": "Lineb", "key": "energy"}
                    ],
                },
                {
                    "key": "main.job",
                    "aliases": [
                        {"format": "ini", "section": "Main", "key": "job"}
                    ],
                },
            ]
        }

    def resolve_ini_fields(self, profile, text, path):
        return {"profile": profile, "text": text, "path": path, "kind": "fields"}

    def resolve_ini_detailed(self, profile, text, path):
        return {
            "profile": profile,
            "text": text,
            "path": path,
            "kind": "detailed",
            "fields": {
                "lineb.energyEv": {
                    "status": "explicitlySet",
                    "value": -0.55,
                    "via": "[Lineb] energy",
                },
                "main.job": {
                    "status": "profileDefault",
                    "value": "minimization",
                },
            },
        }

    def resolve_lineb_ini_fields(self, profile, text, path):
        return {"profile": profile, "text": text, "path": path, "kind": "lineb"}


@pytest.fixture
def fake_rgconf(monkeypatch):
    module = _FakeRgconf()
    monkeypatch.setattr(hooks, "_load_rgconf", lambda: module)
    return module


def test_profiles():
    assert EON_LEGACY_INI == "eonLegacyIni"
    assert EON_SERVER_YAML == "eonServerYaml"


def test_render_skips_none_and_rejects_nested():
    text = render_ini(
        {
            "Optimizer": {"converged_force": 0.03, "note": None},
            "Nudged Elastic Band": {"images": 7, "climbing_image_method": True},
        }
    )
    assert text == (
        "[Optimizer]\n"
        "converged_force = 0.03\n"
        "\n"
        "[Nudged Elastic Band]\n"
        "images = 7\n"
        "climbing_image_method = true\n"
    )
    with pytest.raises(TypeError):
        render_ini({"Main": {"job": ["akmc"]}})

    class Job(str, Enum):
        lineb = "lineb"

    assert "job = lineb\n" in render_ini({"Main": {"job": Job.lineb}})


def test_resolve_mapping_uses_legacy_profile(fake_rgconf):
    out = resolve_ini_with_rgconf(
        {"Optimizer": {"converged_force": 0.03}, "Nudged Elastic Band": {"images": 7}}
    )
    assert out["kind"] == "fields"
    assert out["profile"] == "eonLegacyIni"
    assert out["path"] == "config.ini"
    assert "[Nudged Elastic Band]\nimages = 7\n" in out["text"]
    server_out = resolve_ini_with_rgconf(
        {"Lineb": {"energy": -0.55}},
        profile=EON_SERVER_YAML,
        path="server.ini",
    )
    assert server_out["profile"] == "eonServerYaml"
    assert server_out["path"] == "server.ini"
    assert "energy = -0.55\n" in server_out["text"]
    hydrated, explicit = hydrate_ini_with_rgconf(
        {"Lineb": {"energy": -0.55}},
        profile=EON_SERVER_YAML,
        path="server.ini",
    )
    assert explicit == {"Lineb": {"energy": -0.55}}
    assert hydrated["Lineb"]["energy"] == -0.55
    assert hydrated["Main"]["job"] == "minimization"


def test_lineb_and_detailed_are_separate(fake_rgconf):
    out = resolve_ini_with_rgconf("[Lineb]\nenergy = 1\n", lineb=True)
    assert out["kind"] == "lineb"
    detailed = resolve_ini_with_rgconf("[Main]\njob = lineb\n", detailed=True)
    assert detailed["kind"] == "detailed"
    with pytest.raises(ValueError, match="detailed"):
        resolve_ini_with_rgconf("[Lineb]\n", detailed=True, lineb=True)


def test_path_round_trip(fake_rgconf, tmp_path):
    target = tmp_path / "job.ini"
    target.write_text("[Main]\njob = minimization\n", encoding="utf-8")
    out = resolve_ini_with_rgconf(target)
    assert out["path"] == "job.ini"
    assert "job = minimization" in out["text"]
    labeled = resolve_ini_with_rgconf(target, path="label.ini")
    assert labeled["path"] == "label.ini"


@pytest.mark.parametrize(
    ("value", "sent"),
    [
        ("lineb", "lineb"),
        ("a#b", '"a#b"'),
        ("a ; b", '"a ; b"'),
        ('"a#b"', '"a#b"'),
        ("it's#b", '"it\'s#b"'),
        ('"a" # "b"', '\'"a" # "b"\''),
    ],
)
def test_hash_and_semicolon_stand_in_quotes(fake_rgconf, value, sent):
    """rgconf 0.7.0 starts a comment at a ``#`` or ``;`` outside quotes."""
    listed = resolve_ini_with_rgconf(f"[main]\njob: {value}\n")
    assert listed["text"] == f"[Main]\njob = {sent}\n"
    # rgconf judges what the catalog does not list, with the whole value.
    unlisted = resolve_ini_with_rgconf(f"[Main]\nnote = {value}\n[Own]\nkey = {value}\n")
    assert unlisted["text"] == f"[Main]\nnote = {sent}\n[Own]\nkey = {sent}\n"


def test_a_hash_beside_both_kinds_of_quotes_is_refused(fake_rgconf):
    with pytest.raises(ValueError, match="both kinds of quotes"):
        resolve_ini_with_rgconf("[Main]\njob = it's \"a\" # b\n")


def test_older_rgconf_is_refused(monkeypatch):
    monkeypatch.setattr(hooks, "ensure_import", lambda *args, **kwargs: object())
    monkeypatch.setattr(hooks, "version", lambda name: "0.5.0")
    with pytest.raises(ImportError, match="rgconf>=0.6.0"):
        hooks._load_rgconf()


def _missing(name: str):
    raise ImportError(name)


def test_missing_rgconf_hint_names_its_extra(monkeypatch):
    monkeypatch.setattr("eon_schema._deps.importlib.import_module", _missing)
    with pytest.raises(ImportError, match="eon-schema\\[rgconf\\]") as caught:
        ensure_import("rgconf", install_spec="rgconf>=0.6.0")
    assert "eon-schema[pydantic]" not in str(caught.value)


def test_missing_pydantic_hint_uses_pydantic_extra(monkeypatch):
    monkeypatch.setattr("eon_schema._deps.importlib.import_module", _missing)
    with pytest.raises(ImportError, match="eon-schema\\[pydantic\\]") as caught:
        ensure_import("pydantic", install_spec="pydantic>=2")
    assert "eon-schema[rgconf]" not in str(caught.value)
