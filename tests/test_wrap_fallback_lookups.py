"""An optional pkg-config lookup never builds the wrap of the same name.

The wheels set wrap_mode=forcefallback. Meson then turns a lookup that allows
a fallback into a build of the wrap, with the wrap's own default options, and
a wrap that does not build on one platform stops that wheel.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MESON = ROOT / "client" / "meson.build"
WRAPS = ROOT / "subprojects"

# client/meson.build does this lookup only when wrap_mode is not
# forcefallback, and builds the wrap by name otherwise.
BEHIND_WRAP_MODE = {"rginstanton"}


def _names_with_a_wrap() -> set[str]:
    names: set[str] = set()
    for wrap in sorted(WRAPS.glob("*.wrap")):
        provide = wrap.read_text(encoding="utf-8").partition("[provide]")[2]
        for line in provide.splitlines():
            key, separator, value = line.partition("=")
            key = key.strip()
            if not separator or key.startswith("#") or key == "program_names":
                continue
            if key == "dependency_names":
                names.update(name.strip() for name in value.split(","))
            else:
                names.add(key)
    return names


def _pkg_config_lookups() -> dict[str, str]:
    """The argument text of each dependency() call that asks pkg-config."""
    text = MESON.read_text(encoding="utf-8")
    lookups: dict[str, str] = {}
    for match in re.finditer(r"\bdependency\(", text):
        depth, end = 1, match.end()
        while depth:
            depth += {"(": 1, ")": -1}.get(text[end], 0)
            end += 1
        call = text[match.end() : end - 1]
        name = re.match(r"\s*'([^']+)'", call)
        if name and "method: 'pkg-config'" in call:
            lookups[name.group(1)] = call
    return lookups


def test_a_pkg_config_lookup_leaves_the_wrap_alone():
    lookups = _pkg_config_lookups()
    shared = (_names_with_a_wrap() & lookups.keys()) - BEHIND_WRAP_MODE
    assert {"rgconf", "rgsafemath", "minimage", "linkcell", "readcon-core"} <= shared
    builds = {name for name in shared if "allow_fallback: false" not in lookups[name]}
    assert not builds
