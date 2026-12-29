"""Installed libraries and binaries do not keep build-tree RPATH entries."""
from __future__ import annotations

import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CLIENT_MESON = ROOT / "client" / "meson.build"
PY_MESON = ROOT / "client" / "python" / "meson.build"
WORKFLOW = ROOT / ".github" / "workflows" / "ci_build_akmc.yml"
CHECKER_PATH = ROOT / "scripts" / "check_install_rpath.py"


def _load_checker():
    spec = importlib.util.spec_from_file_location("check_install_rpath", CHECKER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_origin_entries_are_registered_as_build_only_rpath():
    text = CLIENT_MESON.read_text(encoding="utf-8")
    assert "_build_only_rpath += _origin_entries" in text
    assert "_pot_build_rpath = ':'.join(_runtime_rpath + _build_only_rpath)" in text
    assert "_pot_install_rpath = ':'.join(['$ORIGIN'] + _runtime_rpath)" in text


def _strip_meson_comments(text: str) -> str:
    return "\n".join(line.split("#", 1)[0] for line in text.splitlines())


def test_all_potential_meson_targets_set_build_and_install_rpath():
    pot_files = sorted((ROOT / "client" / "potentials").glob("*/meson.build"))
    assert len(pot_files) >= 12
    for path in pot_files:
        text = _strip_meson_comments(path.read_text(encoding="utf-8"))
        # Match every non-static library()/shared_library() target call.
        matches = list(re.finditer(r"(?<!static_)(?:shared_)?library\(", text))
        assert matches, f"{path}: expected at least one library() target"
        for match in matches:
            start = match.start()
            # Scan balanced parentheses for this target call.
            depth = 0
            end = start
            for idx in range(match.end() - 1, len(text)):
                ch = text[idx]
                if ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                    if depth == 0:
                        end = idx + 1
                        break
            block = text[start:end]
            assert "build_rpath" in block, f"{path}: missing build_rpath in {block}"
            assert "install_rpath" in block, f"{path}: missing install_rpath in {block}"


def test_client_libraries_and_pyeonclient_set_nonempty_install_rpath():
    client_text = CLIENT_MESON.read_text(encoding="utf-8")
    for target_pattern in (
        r"metatomic_pot = library\(",
        r"_ring_module = shared_library\(",
        r"eclib = library\(",
        r"eon_relax_engine = shared_library\(",
        r"metatomic_engine = library\(",
    ):
        match = re.search(target_pattern, client_text)
        assert match is not None, f"missing target {target_pattern}"
        snippet = client_text[match.start() : match.start() + 600]
        assert "build_rpath:" in snippet, f"{target_pattern}: missing build_rpath"
        assert "install_rpath:" in snippet, f"{target_pattern}: missing install_rpath"

    py_text = PY_MESON.read_text(encoding="utf-8")
    assert "_pyec_install_rpath_entries = ['$ORIGIN']" in py_text
    assert py_text.count("install_rpath: _pyec_install_rpath,") == 3
    assert "install_rpath: ':'.join(_runtime_rpath)" not in py_text


def test_ci_workflow_checks_installed_elf_rpaths():
    yml = WORKFLOW.read_text(encoding="utf-8")
    assert "scripts/check_install_rpath.py" in yml
    assert "--builddir bbdir" in yml


def test_checker_accepts_clean_installed_rpaths(tmp_path: Path):
    checker = _load_checker()
    prefix = tmp_path / "prefix"
    libdir = prefix / "lib"
    bindir = prefix / "bin"
    pydir = prefix / "lib" / "python3.12" / "site-packages" / "pyeonclient"
    for d in (libdir, bindir, pydir):
        d.mkdir(parents=True, exist_ok=True)

    assert checker.check_rpath_entry(libdir / "libextpot.so", "$ORIGIN", prefix) is None
    assert checker.check_rpath_entry(libdir / "librgpot_cuh2.so", "$ORIGIN/", prefix) is None
    assert checker.check_rpath_entry(libdir / "libextpot.so", "/opt/conda/lib", prefix) is None
    assert checker.check_rpath_entry(bindir / "eonclient", "$ORIGIN/../lib", prefix) is None
    assert (
        checker.check_rpath_entry(
            bindir / "eonclient",
            "$ORIGIN/../lib/python3.12/site-packages/.eon_akmc.mesonpy.libs",
            prefix,
        )
        is None
    )
    assert checker.check_rpath_entry(pydir / "_core.abi3.so", "$ORIGIN", prefix) is None
    assert checker.check_rpath_entry(pydir / "_core.abi3.so", "$ORIGIN/../../..", prefix) is None


@pytest.mark.parametrize(
    "rel_elf,bad_entry",
    [
        ("lib/libextpot.so", "$ORIGIN/../../../subprojects/readcon-db"),
        ("lib/libextpot.so", "$ORIGIN/../potentials/ExtPot"),
        ("lib/liblammps_pot.so", "$ORIGIN/../../potentials/LAMMPS"),
        ("lib/librgpot_pot.so", "$ORIGIN/../../../subprojects/rgpot/CppCore"),
        ("lib/libeonclib.so", "$ORIGIN/.."),
        ("lib/libeonclib.so", "$ORIGIN/../.."),
        ("bin/eonclient", "$ORIGIN/potentials/AMS"),
        ("lib/python3.12/site-packages/pyeonclient/_core.abi3.so", "$ORIGIN/../../subprojects/readcon-db"),
    ],
)
def test_checker_rejects_build_tree_rpath_entries(
    tmp_path: Path, rel_elf: str, bad_entry: str
):
    checker = _load_checker()
    prefix = tmp_path / "prefix"
    elf = prefix / rel_elf
    elf.parent.mkdir(parents=True, exist_ok=True)
    reason = checker.check_rpath_entry(elf, bad_entry, prefix)
    assert reason is not None, f"expected rejection for {rel_elf}: {bad_entry}"


def test_checker_rejects_builddir_absolute_rpath(tmp_path: Path):
    checker = _load_checker()
    prefix = tmp_path / "prefix"
    builddir = tmp_path / "bbdir"
    elf = prefix / "lib" / "python3.12" / "site-packages" / "pyeonclient" / "_core.abi3.so"
    elf.parent.mkdir(parents=True, exist_ok=True)
    builddir.mkdir(parents=True, exist_ok=True)
    bad = str(builddir / "subprojects" / "readcon-db")
    reason = checker.check_rpath_entry(elf, bad, prefix, builddir=builddir)
    assert reason is not None


@pytest.mark.skipif(
    not (shutil.which("gcc") and shutil.which("readelf")),
    reason="gcc and readelf required for synthetic ELF test",
)
def test_checker_cli_end_to_end_on_synthetic_elf(tmp_path: Path):
    src = tmp_path / "stub.c"
    src.write_text("int stub_fn(void) { return 0; }\n", encoding="utf-8")

    clean_prefix = tmp_path / "clean_prefix"
    (clean_prefix / "lib").mkdir(parents=True)
    subprocess.run(
        [
            "gcc",
            "-shared",
            "-fPIC",
            str(src),
            "-Wl,-rpath,$ORIGIN",
            "-o",
            str(clean_prefix / "lib" / "libclean.so"),
        ],
        check=True,
    )
    ok = subprocess.run(
        [sys.executable, str(CHECKER_PATH), "--prefix", str(clean_prefix)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert ok.returncode == 0, ok.stdout + ok.stderr

    dirty_prefix = tmp_path / "dirty_prefix"
    (dirty_prefix / "lib").mkdir(parents=True)
    subprocess.run(
        [
            "gcc",
            "-shared",
            "-fPIC",
            str(src),
            "-Wl,-rpath,$ORIGIN:$ORIGIN/../potentials/ExtPot:$ORIGIN/../../../subprojects/readcon-db",
            "-o",
            str(dirty_prefix / "lib" / "libdirty.so"),
        ],
        check=True,
    )
    bad = subprocess.run(
        [sys.executable, str(CHECKER_PATH), "--prefix", str(dirty_prefix)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad.returncode != 0
    assert "libdirty.so" in bad.stderr
    assert "potentials" in bad.stderr
    assert "subprojects" in bad.stderr
