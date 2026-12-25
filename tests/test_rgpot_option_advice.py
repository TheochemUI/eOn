"""The commands in eOn's rgpot errors work in a build directory with an older rgpot."""

from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _commands(build: Path, src: Path, option: str) -> list[list[str]]:
    text = (ROOT / "client" / "meson.build").read_text()
    assert re.search(rf"_rgpot_option_fix\.format\([^)]*\(\),[^)]*\(\),\s*'{option}'", text)
    match = re.search(r"_rgpot_option_fix = \((.*?)\n    \)", text, re.S)
    assert match is not None
    message = "".join(re.findall(r"'([^']*)'", match.group(1)))
    for index, value in enumerate((build, src, option)):
        message = message.replace(f"@{index}@", str(value))
    commands = [shlex.split(line) for line in re.findall(r'"(meson [^"]*)"', message)]
    assert len(commands) == 2
    return commands


def _meson(args: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    meson = os.environ.get("MESON") or shutil.which("meson")
    if not meson:
        pytest.fail("meson is not on PATH")
    python = os.environ.get("MESON_PYTHON")
    return subprocess.run(
        [*([python] if python else []), meson, *args],
        cwd=cwd,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
        timeout=90,
    )


@pytest.mark.parametrize("option", ["with_water", "with_eam_table"])
def test_named_commands_set_an_option_rgpot_gained(tmp_path: Path, option: str):
    src = tmp_path / "src"
    rgpot = src / "subprojects" / "rgpot"
    rgpot.mkdir(parents=True)
    (src / "meson.build").write_text("project('eon', version: '0')\nsubproject('rgpot')\n")
    (rgpot / "meson.build").write_text("project('rgpot', version: '0')\n")
    # meson configure reads a changed option file again, not a new one.
    old = "option('with_expr', type: 'boolean', value: false)\n"
    (rgpot / "meson_options.txt").write_text(old)
    build = tmp_path / "bb"
    setup = _meson(["setup", str(build), str(src)], tmp_path)
    assert setup.returncode == 0, setup.stdout

    (rgpot / "meson_options.txt").write_text(
        old + f"option('{option}', type: 'boolean', value: false)\n"
    )
    (src / "meson.build").write_text(
        "project('eon', version: '0')\n"
        f"subproject('rgpot', default_options: {{'{option}': true}})\n"
    )
    for command in _commands(build, src, option):
        result = _meson(command[1:], tmp_path)
        assert result.returncode == 0, result.stdout
    intro = _meson(["introspect", "--buildoptions", str(build)], tmp_path)
    assert intro.returncode == 0, intro.stdout
    values = {opt["name"]: opt["value"] for opt in json.loads(intro.stdout)}
    assert values[f"rgpot:{option}"] is True
