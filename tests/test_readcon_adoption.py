"""readcon-core is pinned at 0.20 and readcon-db holds campaign frames.

The server writes CON files through the Python package ``readcon`` and the
client reads them with the readcon-core of the wrap. The package has to stay
below the release that writes a CON version the client does not read.
"""

import json
import re
from pathlib import Path

import pytest
import tomllib
from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet

ROOT = Path(__file__).resolve().parents[1]

#: The last readcon that writes CON version 3 and the first that writes 4,
#: with the readcon-db releases that belong to them.
LAST_READABLE = {"readcon": "0.23.2", "readcon-db": "0.2.5"}
FIRST_UNREADABLE = {"readcon": "0.25.0", "readcon-db": "0.3.0"}


def _client_con_version() -> int:
    """The newest CON version the client reads."""
    header = (ROOT / "include" / "eon" / "JobResult.h").read_text(encoding="utf-8")
    match = re.search(r"readcon_spec_version = (\d+);", header)
    assert match is not None
    return int(match.group(1))


def _python_bounds() -> list[tuple[str, str, SpecifierSet]]:
    """(file, package, bound) for every place that installs readcon."""
    bounds = []
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    for text in project["project"]["dependencies"]:
        requirement = Requirement(text)
        if requirement.name in LAST_READABLE:
            bounds.append(("pyproject.toml", requirement.name, requirement.specifier))
    pixi = tomllib.loads((ROOT / "pixi.toml").read_text(encoding="utf-8"))
    for name in LAST_READABLE:
        spec = SpecifierSet(pixi["pypi-dependencies"][name])
        bounds.append(("pixi.toml", name, spec))
    for path in ("environment.yml", "scripts/run_coverage_python.sh"):
        text = (ROOT / path).read_text(encoding="utf-8")
        found = re.findall(r"""["'](readcon[<>=][^"']*)["']""", text)
        assert len(found) == 1, (path, found)
        bounds.append((path, "readcon", Requirement(found[0]).specifier))
    return bounds


def test_readcon_pin_is_0_20_and_frames_use_the_corpus():
    wrap = (ROOT / "subprojects" / "readcon-core.wrap").read_text(encoding="utf-8")
    assert "revision = v0.20.0" in wrap
    meson = (ROOT / "client" / "meson.build").read_text(encoding="utf-8")
    assert "version: '>=0.20.0'" in meson
    project = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert "readcon>=0.20.0" in project
    pixi = (ROOT / "pixi.toml").read_text(encoding="utf-8")
    assert 'readcon = ">=0.20.0' in pixi
    db = (ROOT / "subprojects" / "readcon-db.wrap").read_text(encoding="utf-8")
    assert "lode-org/readcon-db" in db
    movie = (ROOT / "eon" / "movie.py").read_text(encoding="utf-8")
    assert "frame_texts_for_paths(" in movie
    catalog = (ROOT / "eon" / "process_catalog.py").read_text(encoding="utf-8")
    assert "_saddle_text_with_mode(" in catalog


def test_installed_readcon_is_0_20_or_newer():
    try:
        import readcon
    except ImportError:
        pytest.skip("readcon is not installed")
    version = str(readcon.__version__)
    parts = tuple(int(piece) for piece in version.split(".")[:2])
    assert parts >= (0, 20), version


def test_every_readcon_bound_stops_before_the_next_con_version():
    bounds = _python_bounds()
    assert len(bounds) == 6, bounds
    for path, name, spec in bounds:
        assert LAST_READABLE[name] in spec, (path, name, str(spec))
        assert FIRST_UNREADABLE[name] not in spec, (path, name, str(spec))


def test_installed_readcon_writes_a_con_version_the_client_reads():
    readcon = pytest.importorskip("readcon")
    frame = readcon.read_con(str(ROOT / "examples" / "akmc-al" / "pos.con"))[0]
    written = readcon.write_con_string([frame])
    metadata = json.loads(written.splitlines()[1])
    assert metadata["con_spec_version"] <= _client_con_version()
