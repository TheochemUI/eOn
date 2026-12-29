"""Verify clang-format version alignment across pre-commit, pixi, and conda locks."""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
PRE_COMMIT_CONFIG = REPO_ROOT / ".pre-commit-config.yaml"
PIXI_TOML = REPO_ROOT / "pixi.toml"
PIXI_LOCK = REPO_ROOT / "pixi.lock"
ENVIRONMENT_YML = REPO_ROOT / "environment.yml"
CONDA_ENVS_DIR = REPO_ROOT / "condaEnvs"

_CLANG_FORMAT_URL_RE = re.compile(
    r"/clang-format(?:-(?P<pkg_major>\d+))?-(?P<version>\d+\.\d+\.\d+)-"
)


def _pre_commit_clang_format_minor() -> tuple[str, str]:
    data = yaml.safe_load(PRE_COMMIT_CONFIG.read_text(encoding="utf-8"))
    for repo in data.get("repos", []):
        if "mirrors-clang-format" in str(repo.get("repo", "")):
            rev = str(repo["rev"]).lstrip("v")
            parts = rev.split(".")
            assert len(parts) >= 2, f"Unexpected mirrors-clang-format rev: {rev!r}"
            return parts[0], f"{parts[0]}.{parts[1]}"
    raise AssertionError("mirrors-clang-format hook not found in .pre-commit-config.yaml")


def test_pixi_toml_pins_clang_format_to_pre_commit_series() -> None:
    major, minor = _pre_commit_clang_format_minor()
    next_minor = f"{major}.{int(minor.split('.')[1]) + 1}"
    data = tomllib.loads(PIXI_TOML.read_text(encoding="utf-8"))
    spec = data["feature"]["lint"]["dependencies"]["clang-format"]
    assert f">={minor}" in spec and f"<{next_minor}" in spec, (
        f"pixi.toml clang-format spec {spec!r} must pin to {minor}.x "
        f"(matches .pre-commit-config.yaml)"
    )


def test_environment_yml_pins_clang_format_to_pre_commit_series() -> None:
    major, minor = _pre_commit_clang_format_minor()
    next_minor = f"{major}.{int(minor.split('.')[1]) + 1}"
    data = yaml.safe_load(ENVIRONMENT_YML.read_text(encoding="utf-8"))
    matches = [
        item
        for item in data.get("dependencies", [])
        if isinstance(item, str) and item.startswith("clang-format")
    ]
    assert matches, "clang-format entry missing from environment.yml"
    for spec in matches:
        assert f">={minor}" in spec and f"<{next_minor}" in spec, (
            f"environment.yml entry {spec!r} must pin to {minor}.x"
        )


def test_pixi_lock_resolves_clang_format_in_pre_commit_series() -> None:
    major, minor = _pre_commit_clang_format_minor()
    text = PIXI_LOCK.read_text(encoding="utf-8")
    found = list(_CLANG_FORMAT_URL_RE.finditer(text))
    assert found, "No clang-format conda packages found in pixi.lock"
    for m in found:
        version = m.group("version")
        pkg_major = m.group("pkg_major")
        assert version.startswith(f"{minor}."), (
            f"pixi.lock resolved clang-format {version}, expected {minor}.x"
        )
        if pkg_major is not None:
            assert pkg_major == major, (
                f"pixi.lock resolved clang-format-{pkg_major}, expected clang-format-{major}"
            )


def test_conda_env_locks_match_pre_commit_clang_format_series() -> None:
    major, minor = _pre_commit_clang_format_minor()
    dev_locks = sorted(CONDA_ENVS_DIR.glob("dev*.conda-lock.yml"))
    assert dev_locks, "No dev*.conda-lock.yml files found in condaEnvs/"
    for lock_path in dev_locks:
        text = lock_path.read_text(encoding="utf-8")
        found = list(_CLANG_FORMAT_URL_RE.finditer(text))
        if not found:
            # Environments without the lint feature (e.g. dev-serve-mta) do not carry clang-format.
            continue
        for m in found:
            version = m.group("version")
            pkg_major = m.group("pkg_major")
            assert version.startswith(f"{minor}."), (
                f"{lock_path.name} resolved clang-format {version}, expected {minor}.x"
            )
            if pkg_major is not None:
                assert pkg_major == major, (
                    f"{lock_path.name} resolved clang-format-{pkg_major}, "
                    f"expected clang-format-{major}"
                )
