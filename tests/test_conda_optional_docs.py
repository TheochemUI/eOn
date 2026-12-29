"""Conda-forge optional dependency boundaries and installation docs."""

from __future__ import annotations

import subprocess
import sys
import tomllib
from pathlib import Path

from packaging.requirements import Requirement

ROOT = Path(__file__).resolve().parents[1]


def _pyproject_readcon_db_req() -> str:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    for entry in data["project"]["dependencies"]:
        req = Requirement(entry)
        if req.name == "readcon-db":
            return entry
    raise AssertionError("readcon-db dependency missing from pyproject.toml")


def test_import_eon_and_fileio_without_readcon_db_or_amsel():
    """Importing eon and eon.fileio does not import optional readcon_db or amsel."""
    script = """
import sys

class _BlockOptional:
    def find_spec(self, fullname, path, target=None):
        top = fullname.split(".", 1)[0]
        if top in ("readcon_db", "amsel"):
            raise ModuleNotFoundError(f"blocked optional module {fullname}", name=top)
        return None

sys.meta_path.insert(0, _BlockOptional())
import eon
import eon.fileio
assert "readcon_db" not in sys.modules
assert "amsel" not in sys.modules
"""
    proc = subprocess.run(
        [sys.executable, "-c", script],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr or proc.stdout


def test_install_page_names_pypi_readcon_db_and_conda_forge_limits():
    req = _pyproject_readcon_db_req()
    install_doc = (ROOT / "docs" / "source" / "install" / "index.md").read_text(
        encoding="utf-8"
    )
    assert f"pip install '{req}'" in install_doc
    assert (
        "no `conda-forge` feedstocks for `readcon-db`, `amsel`, or `gpridge`"
        in install_doc
    )
    assert "gpr_optim" in install_doc


def test_coarse_graining_and_kdb_docs_note_missing_conda_forge_feedstocks():
    req = _pyproject_readcon_db_req()
    coarse_doc = (
        ROOT / "docs" / "source" / "user_guide" / "coarse_graining.md"
    ).read_text(encoding="utf-8")
    assert "no `amsel-feedstock`" in coarse_doc
    assert f"pip install '{req}'" in coarse_doc
    assert "not distributed on `conda-forge` or PyPI" in coarse_doc

    kdb_doc = (ROOT / "docs" / "source" / "user_guide" / "kdb.md").read_text(
        encoding="utf-8"
    )
    assert "Neither package has a `conda-forge` feedstock" in kdb_doc
    assert f"pip install '{req}'" in kdb_doc
