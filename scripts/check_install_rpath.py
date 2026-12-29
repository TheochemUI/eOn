#!/usr/bin/env python3
"""Verify installed ELF binaries and libraries carry no build-tree RPATH/RUNPATH.

Inspects either every file reported by ``meson introspect --installed <builddir>``
or every ELF file under ``--prefix`` using ``readelf -d``. Fails if any
DT_RPATH or DT_RUNPATH entry retains Meson build-tree paths (such as
``$ORIGIN/../potentials/*``, ``$ORIGIN/../../../subprojects/*``, ``$ORIGIN/..``
in ``libdir``, paths under ``--builddir``, or ``$ORIGIN`` paths resolving
outside ``--prefix``).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

_RPATH_RE = re.compile(r"Library (?:rpath|runpath): \[(.*)\]")
_BUILD_TREE_SEGMENTS = frozenset({"potentials", "subprojects"})


def is_elf(path: Path) -> bool:
    try:
        with path.open("rb") as handle:
            return handle.read(4) == b"\x7fELF"
    except OSError:
        return False


def read_rpath_entries(path: Path) -> list[str]:
    out = subprocess.check_output(
        ["readelf", "-d", str(path)],
        text=True,
        stderr=subprocess.STDOUT,
    )
    entries: list[str] = []
    for line in out.splitlines():
        match = _RPATH_RE.search(line)
        if not match:
            continue
        raw = match.group(1).strip()
        if not raw:
            continue
        for part in raw.split(":"):
            if part:
                entries.append(part)
    return entries


def _origin_relative(entry: str) -> str | None:
    for token in ("$ORIGIN", "${ORIGIN}"):
        if entry == token:
            return ""
        if entry.startswith(token + "/"):
            return entry[len(token) + 1 :]
    return None


def check_rpath_entry(
    elf_path: Path,
    entry: str,
    prefix: Path,
    builddir: Path | None = None,
    libdir: str = "lib",
) -> str | None:
    parts = [p for p in entry.split("/") if p]
    bad_seg = next((p for p in parts if p in _BUILD_TREE_SEGMENTS), None)
    if bad_seg is not None:
        return f"build-tree segment '{bad_seg}' in '{entry}'"

    if builddir is not None and not entry.startswith("$"):
        bld_norm = Path(os.path.normpath(str(builddir.resolve())))
        ent_norm = Path(os.path.normpath(str(Path(entry).resolve(strict=False))))
        if ent_norm == bld_norm or ent_norm.is_relative_to(bld_norm):
            return f"points into build directory '{builddir}': '{entry}'"

    origin_rel = _origin_relative(entry)
    if origin_rel is not None:
        prefix_norm = Path(os.path.normpath(str(prefix.resolve())))
        elf_parent = Path(os.path.normpath(str(elf_path.parent.resolve())))
        target = Path(
            os.path.normpath(str(elf_parent / (origin_rel if origin_rel else ".")))
        )
        if not target.is_relative_to(prefix_norm):
            return f"$ORIGIN path escapes prefix '{prefix_norm}': '{entry}' -> '{target}'"
        if target == prefix_norm:
            return f"$ORIGIN path resolves to prefix root '{prefix_norm}': '{entry}'"
        libdir_norm = Path(os.path.normpath(str(prefix_norm / libdir)))
        if elf_parent == libdir_norm and ".." in [
            p for p in origin_rel.split("/") if p
        ]:
            return f"libdir library climbs out of libdir: '{entry}'"

    return None


def collect_elf_files(prefix: Path, builddir: Path | None) -> list[Path]:
    candidates: list[Path] = []
    if builddir is not None:
        raw = subprocess.check_output(
            ["meson", "introspect", "--installed", str(builddir)],
            text=True,
        )
        mapping = json.loads(raw)
        seen: set[Path] = set()
        for dest in sorted(mapping.values()):
            p = Path(dest)
            if p in seen or not p.is_file() or p.is_symlink():
                continue
            seen.add(p)
            if is_elf(p):
                candidates.append(p)
        return candidates

    for p in sorted(prefix.rglob("*")):
        if not p.is_file() or p.is_symlink():
            continue
        if is_elf(p):
            candidates.append(p)
    return candidates


def audit_installed_rpaths(
    prefix: Path,
    builddir: Path | None = None,
    libdir: str = "lib",
) -> tuple[list[Path], list[str]]:
    elfs = collect_elf_files(prefix, builddir)
    errors: list[str] = []
    for elf in elfs:
        for entry in read_rpath_entries(elf):
            reason = check_rpath_entry(
                elf_path=elf,
                entry=entry,
                prefix=prefix,
                builddir=builddir,
                libdir=libdir,
            )
            if reason is not None:
                errors.append(f"{elf}: {reason}")
    return elfs, errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--prefix",
        type=Path,
        required=True,
        help="Install prefix root containing installed binaries and libraries.",
    )
    parser.add_argument(
        "--builddir",
        type=Path,
        default=None,
        help="Meson build directory (uses `meson introspect --installed`).",
    )
    parser.add_argument(
        "--libdir",
        default="lib",
        help="Library directory relative to --prefix (default: lib).",
    )
    args = parser.parse_args(argv)

    elfs, errors = audit_installed_rpaths(
        prefix=args.prefix,
        builddir=args.builddir,
        libdir=args.libdir,
    )
    if not elfs:
        print(
            f"ERROR: no installed ELF files found under {args.prefix}",
            file=sys.stderr,
        )
        return 1

    if errors:
        print(
            f"ERROR: {len(errors)} build-tree RPATH/RUNPATH violation(s) "
            f"across {len(elfs)} installed ELF file(s):",
            file=sys.stderr,
        )
        for err in errors:
            print(f"  {err}", file=sys.stderr)
        return 1

    print(
        f"OK: {len(elfs)} installed ELF file(s) clean of build-tree RPATH/RUNPATH entries."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
