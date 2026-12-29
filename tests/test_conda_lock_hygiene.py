"""Conda lockfiles live under condaEnvs/ and are generated from pixi.lock."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_stale_root_conda_lock_is_absent_and_condaenvs_is_authoritative():
    assert not (ROOT / "conda-lock.yml").exists()

    lock = ROOT / "condaEnvs" / "conda-lock.yml"
    assert lock.is_file()
    header = lock.read_text(encoding="utf-8")[:600]
    assert "pixi.lock" in header

    env_yml = (ROOT / "environment.yml").read_text(encoding="utf-8")
    assert "condaEnvs/conda-lock.yml" in env_yml
    assert "-f conda-lock.yml" not in env_yml
