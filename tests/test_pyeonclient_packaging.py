"""Packaging: PyPI metadata + real wheel build path (torch-style, not conda-forge)."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PYPROJECT = ROOT / "pyproject-pyeonclient.toml"
BUILD_SCRIPT = ROOT / "scripts" / "pyeonclient_build_wheel.sh"
REPAIR_SCRIPT = ROOT / "scripts" / "pyeonclient_repair_wheel.sh"

needs_gcc_and_patchelf = pytest.mark.skipif(
    shutil.which("gcc") is None or shutil.which("patchelf") is None,
    reason="gcc and patchelf are required",
)


def _load_toml():
    try:
        import tomllib
    except ImportError:  # pragma: no cover
        import tomli as tomllib  # type: ignore
    return tomllib.loads(PYPROJECT.read_text())


def _have_compiler() -> bool:
    return shutil.which("c++") is not None or shutil.which("g++") is not None


def _shared_object(path: Path, source: str, *flags: str) -> Path:
    """Compile C source to ``path``; every library in ``flags`` becomes NEEDED."""
    path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            "gcc",
            "-shared",
            "-fPIC",
            "-o",
            str(path),
            "-x",
            "c",
            "-",
            "-x",
            "none",
            "-Wl,--no-as-needed",
            *flags,
        ],
        input=source.encode(),
        check=True,
    )
    return path


def _repair(tmp_path: Path, core: Path, *, build_root: Path, search: Path):
    """Pack ``core`` into a wheel and repair it: (output, member names)."""
    whl = tmp_path / "pyeonclient-0.0.0-py3-none-linux_x86_64.whl"
    with zipfile.ZipFile(whl, "w") as archive:
        archive.write(core, "pyeonclient/_core.abi3.so")
        archive.writestr("pyeonclient-0.0.0.dist-info/RECORD", "")
    search.mkdir(exist_ok=True)
    env = os.environ.copy()
    env["PYEONCLIENT_BUILD_ROOT"] = str(build_root)
    env["PYEONCLIENT_VENDOR_SEARCH_PATHS"] = str(search)
    env["LD_LIBRARY_PATH"] = ""
    proc = subprocess.run(
        ["bash", str(REPAIR_SCRIPT), str(whl)],
        cwd=core.parent,
        env=env,
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    with zipfile.ZipFile(whl) as archive:
        return proc.stdout, archive.namelist()


def test_pyproject_identity_and_extras():
    assert PYPROJECT.is_file()
    data = _load_toml()
    proj = data["project"]
    assert proj["name"] == "pyeonclient"
    assert proj["version"] >= "0.3.0"
    deps = proj["dependencies"]
    assert any("numpy" in d for d in deps)
    assert any("readcon" in d for d in deps)
    opt = proj["optional-dependencies"]
    assert "metatomic" in opt
    assert any("torch" in d for d in opt["metatomic"])
    assert any("metatomic" in d for d in opt["metatomic"])
    assert "ase" in opt
    setup = data["tool"]["meson-python"]["args"]["setup"]
    assert "-Dwith_pyeonclient=true" in setup
    assert not any("with_rgpot" in a for a in setup)
    assert "-Dwith_metatomic=false" in setup
    assert "-Dinstall_eon_server=false" in setup
    assert "-Db_lto=false" in setup


def test_build_wheel_script_variants_disambiguated():
    assert BUILD_SCRIPT.is_file()
    text = BUILD_SCRIPT.read_text()
    assert "PYEONCLIENT_VARIANT" in text
    assert "with_metatomic=true" in text
    # metatomic wheels must not share the bare PyPI version basename
    assert "+metatomic" in text
    assert "base wheel must not use +metatomic" in text or "local version" in text
    # portable PyPI: vendor capnp / strip host RPATH (torch-style)
    assert "pyeonclient_repair_wheel" in text
    assert REPAIR_SCRIPT.is_file()
    rtext = REPAIR_SCRIPT.read_text()
    assert "patchelf" in rtext
    assert "libcapnp" in rtext or "vendor" in rtext
    # One bundled SONAME. Lennard-Jones is not its own shared object.
    assert "patchelf --replace-needed" in rtext
    assert "patchelf --set-soname" in rtext
    assert "libreadcon_db.so" in rtext
    assert "liblennard_jones.so" not in rtext
    assert "does not link the pip rgpot wheel" in rtext
    # A host ~/.cargo/config.toml naming an absolute linker reaches the
    # readcon-core wrap through cargo and the conda cc rejects it, so the
    # script exports RUSTFLAGS rather than inheriting the host's.
    assert "export RUSTFLAGS=" in text


@needs_gcc_and_patchelf
@pytest.mark.parametrize(
    "built_as", ["libreadcon_db.so", "libreadcon_db-deadbeef.so"]
)
def test_repair_vendors_readcon_db_from_the_build_tree(tmp_path: Path, built_as: str):
    """The wheel NEEDs libreadcon_db.so, which stays in the cargo build tree.

    Cargo's deps directory adds a hash to the file name; NEEDED is the SONAME.
    """
    build = tmp_path / "cargo-out"
    db = _shared_object(
        build / built_as,
        "void readcon_db_open(void) {}\n",
        "-Wl,-soname,libreadcon_db.so",
    )
    core = _shared_object(
        tmp_path / "src" / "pyeonclient" / "_core.abi3.so",
        "void readcon_db_open(void);\nvoid eon_core(void) { readcon_db_open(); }\n",
        str(db),
        "-Wl,-rpath,$ORIGIN",
    )
    stdout, names = _repair(
        tmp_path, core, build_root=build, search=tmp_path / "nowhere"
    )
    assert f"seed-readcon-db: {db}" in stdout
    assert ".pyeonclient.mesonpy.libs/libreadcon_db.so" in names


# zstd follows the same rule. It is not a case here because readelf, which the
# script runs, can itself load libzstd from the search path.
@needs_gcc_and_patchelf
@pytest.mark.parametrize("compressor", ["libbz2.so.1.0", "liblzma.so.5"])
def test_repair_vendors_the_compressors_of_a_dependency(
    tmp_path: Path, compressor: str
):
    """chemfiles NEEDs compressors whose SONAME the target system may not have."""
    deps = tmp_path / "deps"
    packer = _shared_object(
        deps / compressor,
        "void eon_test_pack(void) {}\n",
        f"-Wl,-soname,{compressor}",
    )
    chemfiles = _shared_object(
        deps / "libchemfiles.so",
        "void eon_test_pack(void);\nvoid eon_test_read(void) { eon_test_pack(); }\n",
        "-Wl,-soname,libchemfiles.so",
        str(packer),
    )
    core = _shared_object(
        tmp_path / "src" / "pyeonclient" / "_core.abi3.so",
        "void eon_test_read(void);\nvoid eon_core(void) { eon_test_read(); }\n",
        str(chemfiles),
        "-Wl,-rpath,$ORIGIN",
    )
    _, names = _repair(tmp_path, core, build_root=core.parent, search=deps)
    assert ".pyeonclient.mesonpy.libs/libchemfiles.so" in names
    assert f".pyeonclient.mesonpy.libs/{compressor}" in names


def test_workflow_publish_excludes_metatomic_local_version():
    wf = ROOT / ".github" / "workflows" / "pyeonclient-wheels.yml"
    assert wf.is_file()
    text = wf.read_text()
    assert "+metatomic" in text
    assert "refusing to publish metatomic" in text or "exclude +metatomic" in text
    assert "Tag metatomic wheels" in text
    assert "pip rgpot + pyeonclient" in text
    assert "pyeonclient_joint_import.py" in text
    probe = (ROOT / "scripts" / "pyeonclient_joint_import.py").read_text()
    assert "JOINT_IMPORT_OK" in probe
    assert "bundled_rgpot_mapped" in probe
    assert "rgpot wheel lost the librgpot SONAME" in probe


def test_runtime_feature_flags_when_built():
    pyec = pytest.importorskip("pyeonclient")
    assert hasattr(pyec, "built_with_metatomic")
    assert hasattr(pyec, "built_with_rgpot")
    assert isinstance(pyec.built_with_metatomic(), bool)
    assert isinstance(pyec.built_with_rgpot(), bool)
    data = _load_toml()
    # local builds may be 0.3.0; installed wheel may match
    assert pyec.__version__.split("+")[0] == data["project"]["version"].split("+")[0]


@pytest.mark.skipif(
    not _have_compiler() or os.environ.get("PYEONCLIENT_SKIP_WHEEL_BUILD") == "1",
    reason="no C++ compiler or PYEONCLIENT_SKIP_WHEEL_BUILD=1",
)
def test_base_wheel_build_and_import(tmp_path):
    """Drive the real build backend for the base (RGPOT, no metatomic) wheel.

    Installs into an isolated venv and checks:
    - built_with_rgpot() is True
    - built_with_metatomic() is False
    - extension .so has no libtorch NEEDED (thin base product)
    """
    if not BUILD_SCRIPT.is_file():
        pytest.skip("build script missing")

    # Require build tools
    for tool in ("meson", "ninja"):
        if shutil.which(tool) is None:
            # may be available via python -m
            pass

    # The script upgrades meson, numpy and other tools of the `python` on PATH.
    # In the developer's own environment a newer meson then refuses the build
    # directory of the client.
    tools = tmp_path / "tools"
    subprocess.run([sys.executable, "-m", "venv", str(tools)], check=True)
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([str(tools / "bin"), env.get("PATH", "")])
    env["PYEONCLIENT_VARIANT"] = "base"
    # build in-repo dist/
    dist_before = set((ROOT / "dist").glob("*.whl")) if (ROOT / "dist").is_dir() else set()
    proc = subprocess.run(
        ["bash", str(BUILD_SCRIPT)],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=int(os.environ.get("PYEONCLIENT_WHEEL_BUILD_TIMEOUT", "3600")),
    )
    # always keep log for auditors
    log_path = Path(
        os.environ.get(
            "PYEONCLIENT_WHEEL_BUILD_LOG",
            str(tmp_path / "base-wheel-build.log"),
        )
    )
    log_path.write_text(
        f"exit={proc.returncode}\n--- stdout ---\n{proc.stdout}\n--- stderr ---\n{proc.stderr}\n"
    )
    if proc.returncode != 0:
        # surface tail of log for pytest
        pytest.fail(
            f"base wheel build failed rc={proc.returncode}\n"
            f"{(proc.stdout + proc.stderr)[-4000:]}"
        )

    whls = sorted((ROOT / "dist").glob("pyeonclient-*.whl"))
    assert whls, "no wheel in dist/"
    whl = whls[-1]
    assert "+metatomic" not in whl.name, whl.name

    # The build script produces the wheel; vendoring the non-system shared
    # libraries into it is a separate step, which is why the script itself
    # reports "repair may have been skipped". The probe below strips
    # LD_LIBRARY_PATH to check the wheel stands on its own, so it has to run
    # against the repaired artifact, the one that ships. This mirrors
    # .github/workflows/pyeonclient-wheels.yml, which runs auditwheel and then
    # this script.
    if REPAIR_SCRIPT.is_file():
        # The script walks NEEDED entries to a fixpoint, but resolves each one
        # through ldd, which searches the default loader path. capnp's own
        # dependencies (libkj, libkj-async) live in the environment's lib
        # directory, so without a search path it reports "cannot resolve
        # NEEDED libkj-async" and leaves them out of the wheel.
        repair_env = env.copy()
        prefix = os.environ.get("CONDA_PREFIX")
        if prefix:
            search = os.pathsep.join(
                p for p in (
                    repair_env.get("PYEONCLIENT_VENDOR_SEARCH_PATHS"),
                    str(Path(prefix) / "lib"),
                ) if p
            )
            repair_env["PYEONCLIENT_VENDOR_SEARCH_PATHS"] = search
        rep = subprocess.run(
            ["bash", str(REPAIR_SCRIPT), str(whl)],
            cwd=str(ROOT),
            env=repair_env,
            capture_output=True,
            text=True,
        )
        (tmp_path / "wheel-repair.log").write_text(rep.stdout + "\n" + rep.stderr)
        if rep.returncode != 0:
            pytest.fail(
                f"wheel repair failed rc={rep.returncode}\n"
                f"{(rep.stdout + rep.stderr)[-4000:]}"
            )
        whls = sorted((ROOT / "dist").glob("pyeonclient-*.whl"))
        whl = whls[-1]

    venv = tmp_path / "venv"
    subprocess.run([sys.executable, "-m", "venv", str(venv)], check=True)
    pip = venv / "bin" / "pip"
    py = venv / "bin" / "python"
    subprocess.run(
        [str(pip), "install", "-q", "--upgrade", "pip"],
        check=True,
    )
    # wheel may need numpy/readcon
    subprocess.run(
        [str(pip), "install", "-q", str(whl), "numpy", "readcon"],
        check=True,
        capture_output=True,
        text=True,
    )
    probe = subprocess.run(
        [
            str(py),
            "-c",
            "import pyeonclient as p, pathlib, subprocess, sys\n"
            "print('version', p.__version__)\n"
            "print('rgpot', p.built_with_rgpot())\n"
            "print('metatomic', p.built_with_metatomic())\n"
            "assert p.built_with_rgpot() is True\n"
            "assert p.built_with_metatomic() is False\n"
            "so = pathlib.Path(p.__file__).parent\n"
            "cores = list(so.glob('_core*.so')) + list(so.glob('**/*_core*.so'))\n"
            "print('cores', cores)\n"
            "assert cores, 'missing _core extension'\n"
            "out = subprocess.check_output(['readelf', '-d', str(cores[0])], text=True)\n"
            "print(out)\n"
            "assert 'libtorch' not in out and 'libc10' not in out\n"
            # portable: no build-host absolute RUNPATH/RPATH
            "assert '/home/' not in out and '/pixi/envs' not in out\n"
            # if capnp is NEEDED it must be loadable without host LD_LIBRARY_PATH
            "import os\n"
            "env = {k: v for k, v in os.environ.items() if k not in ('LD_LIBRARY_PATH', 'LIBRARY_PATH')}\n"
            "ldd = subprocess.check_output(['ldd', str(cores[0])], text=True, env=env)\n"
            "print(ldd)\n"
            "assert 'not found' not in ldd, ldd\n"
            "print('BASE_WHEEL_INSTALL_OK')\n",
        ],
        # The probe exists to test the wheel installed in this venv. A
        # PYTHONPATH inherited from the caller shadows it with the source
        # tree, whose extension resolves its libraries from a build
        # directory, so the probe would report on the wrong package.
        env={
            k: v for k, v in os.environ.items()
            if k not in ("PYTHONPATH", "LD_LIBRARY_PATH", "LIBRARY_PATH")
        },
        capture_output=True,
        text=True,
        check=False,
    )
    (tmp_path / "install-probe.log").write_text(
        probe.stdout + "\n" + probe.stderr
    )
    assert probe.returncode == 0, probe.stdout + probe.stderr
    assert "BASE_WHEEL_INSTALL_OK" in probe.stdout
