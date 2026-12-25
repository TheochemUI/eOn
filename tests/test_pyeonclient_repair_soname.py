"""Wheel repair preserves the linked rgpot ABI when a file is misnamed."""

from __future__ import annotations

import os
import shutil
import subprocess
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPAIR = ROOT / "scripts" / "pyeonclient_repair_wheel.sh"
NEIGHBOURS = ("liblinkcell.so", "libminimage.so")


def _tool(name: str) -> bool:
    return shutil.which(name) is not None


@pytest.mark.skipif(
    not (_tool("gcc") and _tool("patchelf") and _tool("readelf")),
    reason="gcc, patchelf and readelf build the synthetic wheel",
)
@pytest.mark.parametrize(("version", "abi"), [("3.5.1", 4), ("4.0.0", 12)])
@pytest.mark.parametrize("neighbours", [True, False])
def test_repair_renames_a_misnamed_rgpot(tmp_path: Path, version: str, abi: int, neighbours: bool):
    """Use the embedded SONAME when the filename carries the project major.

    linkcell and minimage follow librgpot, and a wheel without them is refused.
    """
    library = f"librgpot.so.{version}"
    public_name = f"librgpot.so.{abi}"
    private_name = f"libeon_rgpot.so.{abi}"
    src = tmp_path / "src"
    src.mkdir()
    (src / "wrap.c").write_text("void rgpot_marker(void) {}\n")
    (src / "core.c").write_text("void rgpot_marker(void); void core_marker(void) { rgpot_marker(); }\n")
    subprocess.check_call(
        [
            "gcc",
            "-shared",
            "-fPIC",
            "-o",
            library,
            "wrap.c",
            f"-Wl,-soname,{public_name}",
        ],
        cwd=src,
    )
    subprocess.check_call(
        ["ln", "-s", library, public_name],
        cwd=src,
    )
    subprocess.check_call(
        [
            "gcc",
            "-shared",
            "-fPIC",
            "-o",
            "_core.so",
            "core.c",
            "-L.",
            f"-l:{public_name}",
            "-Wl,-rpath,$ORIGIN",
        ],
        cwd=src,
    )
    pkg = tmp_path / "pkg"
    (pkg / "pyeonclient").mkdir(parents=True)
    (pkg / "pyeonclient-0.0.0.dist-info").mkdir()
    shutil.copy(src / library, pkg / "pyeonclient" / "librgpot.so.3")
    shutil.copy(src / "_core.so", pkg / "pyeonclient" / "_core.so")
    if neighbours:
        for name in NEIGHBOURS:
            shutil.copy(src / library, pkg / "pyeonclient" / name)
    (pkg / "pyeonclient-0.0.0.dist-info" / "RECORD").write_text("")
    whl = tmp_path / "pyeonclient-0.0.0-py3-none-any.whl"
    with zipfile.ZipFile(whl, "w") as z:
        for path in pkg.rglob("*"):
            if path.is_file():
                z.write(path, path.relative_to(pkg).as_posix())

    env = os.environ.copy()
    env["PYEONCLIENT_BUILD_ROOT"] = str(tmp_path)
    proc = subprocess.run(
        ["bash", str(REPAIR), str(whl)],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )
    if not neighbours:
        assert proc.returncode != 0
        assert "carries librgpot but not liblinkcell.so" in proc.stderr
        return
    assert proc.returncode == 0, proc.stdout + proc.stderr
    out = tmp_path / "out"
    with zipfile.ZipFile(whl) as z:
        z.extractall(out)
    libs = out / ".pyeonclient.mesonpy.libs"
    private = libs / private_name
    assert private.is_file()
    assert not list((out / "pyeonclient").glob("librgpot.so*"))
    for name in NEIGHBOURS:
        assert (libs / name).is_file()
        assert not (out / "pyeonclient" / name).exists()
    core_need = subprocess.check_output(
        ["readelf", "-d", str(out / "pyeonclient" / "_core.so")],
        text=True,
    )
    soname = subprocess.check_output(
        ["readelf", "-d", str(private)],
        text=True,
    )
    assert f"[{private_name}]" in core_need
    assert "librgpot.so" not in core_need
    assert f"Library soname: [{private_name}]" in soname
