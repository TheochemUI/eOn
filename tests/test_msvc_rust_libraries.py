"""link.exe takes one Rust standard library per image.

The pair list of the rgpot wrap is linked statically. Every other Rust library
of a wrap has to reach the link as the import library of a DLL, and the DLL
has to travel with the Python package.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "client" / "rust" / "copy_msvc_implib.py"
MESON = ROOT / "client" / "meson.build"
PY_MESON = ROOT / "client" / "python" / "meson.build"


def _run(*args: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)],
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize("published", ["readcon_db.dll", "rgsafemath.lib"])
def test_the_pair_comes_from_the_release_directory(tmp_path: Path, published: str):
    name = Path(published).stem
    release = tmp_path / "cargo-target" / "release"
    for directory in (release / "deps", release):
        directory.mkdir(parents=True, exist_ok=True)
        for suffix in (".dll", ".dll.lib"):
            (directory / (name + suffix)).write_text(f"{directory.name}{suffix}")
    (tmp_path / published).write_text("the file the wrap publishes")
    out = tmp_path / "client"
    out.mkdir()

    result = _run(
        tmp_path / published, out / "implib", out / "order.c", out / "runtime"
    )

    assert result.returncode == 0, result.stderr
    assert (out / "implib").read_text() == "release.dll.lib"
    assert (out / "runtime").read_text() == "release.dll"
    assert (out / "order.c").read_text() == f"typedef int {name}_order;\n"


def test_a_cargo_tree_without_the_import_library_stops_the_build(tmp_path: Path):
    (tmp_path / "rgsafemath.lib").write_text("static library")
    result = _run(tmp_path / "rgsafemath.lib", tmp_path / "implib")
    assert result.returncode == 1
    assert "no rgsafemath.dll.lib" in result.stderr


def test_the_python_package_carries_each_rust_dll():
    meson = MESON.read_text(encoding="utf-8")
    named = set(re.findall(r"rust_runtime_dlls \+= \{'([^']+)'", meson))
    assert named == {"eon_rust_abi.dll", "rgsafemath.dll"}
    package = PY_MESON.read_text(encoding="utf-8")
    assert "foreach _dll_name, _dll : rust_runtime_dlls" in package
