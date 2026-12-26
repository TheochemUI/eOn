"""Server and client write one CON version, and readcon-db holds campaign frames.

The server writes CON files through the Python package ``readcon`` and the
client reads them with the readcon-core of the wrap. A CON file goes both
ways, so every place that installs ``readcon`` asks for releases that write
the version of the client. ``readcon-db`` follows the same rule, because
server and client open one corpus.
"""

import json
import re
from pathlib import Path

import pytest
import tomllib
from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet

ROOT = Path(__file__).resolve().parents[1]

#: The last releases that write CON version 3.
OLDER_CON_VERSION = {"readcon": "0.23.2", "readcon-db": "0.2.5"}
#: Releases that write CON version 4, as the client does.
SAME_CON_VERSION = {"readcon": ("0.27.3", "0.27.4"), "readcon-db": ("0.4.0",)}
#: The unreleased readcon 0.27.4 commit that the wrap and the git pins take.
READCON_CANDIDATE = "c177465a9869f9c552637925d84e58088812c9e1"
#: What that git pin stands for until 0.27.4 is released.
CANDIDATE_BOUND = SpecifierSet(">=0.27.3,<0.28")
#: The next release series. What it writes is not known here.
NEXT_SERIES = {"readcon": "0.28.0", "readcon-db": "0.5.0"}


def _client_con_version() -> int:
    """The CON version the client writes, and the newest one it reads."""
    header = (ROOT / "include" / "eon" / "JobResult.h").read_text(encoding="utf-8")
    match = re.search(r"readcon_spec_version = (\d+);", header)
    assert match is not None
    return int(match.group(1))


def _python_bounds() -> list[tuple[str, str, SpecifierSet]]:
    """(file, package, bound) for every place that installs readcon."""
    bounds = []
    for path in ("pyproject.toml", "pyproject-pyeonclient.toml"):
        project = tomllib.loads((ROOT / path).read_text(encoding="utf-8"))
        for text in project["project"]["dependencies"]:
            requirement = Requirement(text)
            if requirement.name not in SAME_CON_VERSION:
                continue
            spec = requirement.specifier
            if requirement.url is not None:
                assert requirement.name == "readcon", (path, text)
                assert requirement.url.endswith("@" + READCON_CANDIDATE), (path, text)
                spec = CANDIDATE_BOUND
            bounds.append((path, requirement.name, spec))
    pixi = tomllib.loads((ROOT / "pixi.toml").read_text(encoding="utf-8"))
    for name in SAME_CON_VERSION:
        pin = pixi["pypi-dependencies"][name]
        if isinstance(pin, dict):
            assert name == "readcon", ("pixi.toml", pin)
            assert pin.get("rev") == READCON_CANDIDATE, ("pixi.toml", pin)
            spec = CANDIDATE_BOUND
        else:
            spec = SpecifierSet(pin)
        bounds.append(("pixi.toml", name, spec))
    for path in ("environment.yml", "scripts/run_coverage_python.sh"):
        text = (ROOT / path).read_text(encoding="utf-8")
        found = re.findall(r"""["'](readcon[<>=][^"']*)["']""", text)
        assert len(found) == 1, (path, found)
        bounds.append((path, "readcon", Requirement(found[0]).specifier))
    return bounds


def test_readcon_pin_is_0_27_and_frames_use_the_corpus():
    wrap = (ROOT / "subprojects" / "readcon-core.wrap").read_text(encoding="utf-8")
    assert f"revision = {READCON_CANDIDATE}" in wrap
    overlay = ROOT / "subprojects" / "packagefiles" / "readcon-core" / "meson.build"
    assert "version: '0.27.4'" in overlay.read_text(encoding="utf-8")
    meson = (ROOT / "client" / "meson.build").read_text(encoding="utf-8")
    assert "version: '>=0.27.3'" in meson
    db = (ROOT / "subprojects" / "readcon-db.wrap").read_text(encoding="utf-8")
    assert "lode-org/readcon-db" in db
    movie = (ROOT / "eon" / "movie.py").read_text(encoding="utf-8")
    assert "frame_texts_for_paths(" in movie
    catalog = (ROOT / "eon" / "process_catalog.py").read_text(encoding="utf-8")
    assert "_saddle_text_with_mode(" in catalog


def test_installed_readcon_is_inside_the_bounds():
    readcon = pytest.importorskip("readcon")
    version = str(readcon.__version__)
    for path, name, spec in _python_bounds():
        if name == "readcon":
            assert version in spec, (path, version, str(spec))


def test_every_readcon_bound_holds_the_releases_with_the_con_version_of_the_client():
    bounds = _python_bounds()
    assert len(bounds) == 7, bounds
    for path, name, spec in bounds:
        where = (path, name, str(spec))
        assert OLDER_CON_VERSION[name] not in spec, where
        for release in SAME_CON_VERSION[name]:
            assert release in spec, where
        assert NEXT_SERIES[name] not in spec, where


def test_installed_readcon_writes_the_con_version_of_the_client():
    readcon = pytest.importorskip("readcon")
    frame = readcon.read_con(str(ROOT / "examples" / "akmc-al" / "pos.con"))[0]
    written = readcon.write_con_string([frame])
    metadata = json.loads(written.splitlines()[1])
    assert metadata["con_spec_version"] == _client_con_version()
