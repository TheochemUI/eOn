#!/usr/bin/env python3
"""Map stored boolean ``with_gprd`` and ``with_mpi`` onto feature options.

Both options were booleans up to eOn 3.4.0. Meson applies the new
default, such as ``auto``, to the boolean stored in
``meson-private/coredata.dat`` and rejects it (``value auto is not
boolean``) before ``meson.build`` runs. ``true`` becomes ``enabled``
and ``false`` becomes ``disabled``. A feature value is left as it is.

Meson applies the options that eOn sets for a subproject only when it
configures the subproject for the first time. The script stores those
that rgpot gained since, unless the build directory already has them.

``python scripts/migrate_with_gprd_option.py <builddir>`` rewrites the
build directory. Pass ``--reconfigure`` to run ``meson setup
--reconfigure <builddir>`` after the rewrite.
"""

from __future__ import annotations

import inspect
import os
import shutil
import subprocess
import sys
from pathlib import Path

OPTIONS = ("with_gprd", "with_mpi")


def _meson_python() -> str:
    try:
        import mesonbuild  # noqa: F401

        return sys.executable
    except ImportError:
        pass
    meson = shutil.which("meson")
    if meson is None:
        raise SystemExit("meson is not on PATH and mesonbuild is not importable")
    first = Path(meson).read_text(encoding="utf-8", errors="replace").splitlines()[0]
    if first.startswith("#!"):
        return first[2:].strip().split()[0]
    return sys.executable


def _reexec_under_meson() -> None:
    try:
        import mesonbuild  # noqa: F401

        return
    except ImportError:
        py = _meson_python()
        if os.path.realpath(py) == os.path.realpath(sys.executable):
            raise SystemExit("mesonbuild is not importable")
        os.execv(py, [py, *sys.argv])


def _missing_rgpot_options(store) -> dict[str, str]:
    """Options that client/meson.build needs and an older rgpot did not have."""
    missing = {"with_eam_table": "reads EAM tables"}
    for key, option in store.options.items():
        if key.name == "with_water" and key.subproject == "" and option.value:
            missing["with_water"] = "builds the flexible water kernels"
    for key in store.options:
        if key.subproject == "rgpot":
            missing.pop(key.name, None)
    return missing


def migrate(builddir: Path) -> tuple[list[str], str]:
    """Rewrite the stored options.

    Returns one line for each of them, and the source directory.
    """
    from mesonbuild import build, coredata
    from mesonbuild.options import OptionKey, UserBooleanOption, UserFeatureOption

    env = build.load(str(builddir)).environment
    core = env.coredata
    store = core.optstore
    keys = {
        key.name: key
        for key in store.options
        if key.name in OPTIONS and key.subproject == ""
    }
    if not keys:
        raise SystemExit(f"no project option {' or '.join(OPTIONS)} in {builddir}")
    lines = []
    changed = False
    for name in OPTIONS:
        if name not in keys:
            continue
        old = store.options[keys[name]]
        if isinstance(old, UserFeatureOption):
            lines.append(f"{name} is already a feature")
            continue
        if not isinstance(old, UserBooleanOption):
            raise SystemExit(
                f"{name} is {type(old).__name__}, not a boolean or a feature"
            )
        mapped = "enabled" if old.value else "disabled"
        store.options[keys[name]] = UserFeatureOption(
            old.name,
            old.description,
            mapped,
            yielding=old.yielding,
            deprecated=old.deprecated,
            readonly=old.readonly,
        )
        lines.append(f"{name} boolean mapped to {mapped}")
        changed = True
    if "rgpot" in core.initialized_subprojects:
        for name, description in _missing_rgpot_options(store).items():
            store.add_project_option(
                OptionKey(name, subproject="rgpot"),
                UserBooleanOption(name, description, True),
            )
            lines.append(f"rgpot:{name} set to true")
            changed = True
    if not changed:
        return lines, env.get_source_dir()
    # From 1.13 on, meson stores references to the environment by name and
    # needs the environment itself to write them.
    if "env" in inspect.signature(coredata.save).parameters:
        coredata.save(core, str(builddir), env)
    else:
        coredata.save(core, str(builddir))
    return lines, env.get_source_dir()


def main(argv: list[str]) -> int:
    _reexec_under_meson()
    reconfigure = False
    args = []
    for arg in argv:
        if arg == "--reconfigure":
            reconfigure = True
        else:
            args.append(arg)
    if len(args) != 1:
        raise SystemExit(
            "usage: migrate_with_gprd_option.py [--reconfigure] <builddir>"
        )
    builddir = Path(args[0]).resolve()
    if not (builddir / "meson-private" / "coredata.dat").is_file():
        raise SystemExit(f"no meson build directory at {builddir}")
    lines, sourcedir = migrate(builddir)
    for line in lines:
        print(f"{builddir}: {line}")
    if reconfigure:
        meson = shutil.which("meson")
        if meson is None:
            raise SystemExit("meson is not on PATH")
        sys.stdout.flush()
        subprocess.check_call(
            [meson, "setup", "--reconfigure", str(builddir), sourcedir]
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
