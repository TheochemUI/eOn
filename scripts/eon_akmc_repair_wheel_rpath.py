#!/usr/bin/env python3
"""Rewrite $ORIGIN RPATH for eon-akmc wheel scripts/ layout.

meson-python installs ``eonclient`` under ``eon_akmc.scripts/`` with a
console-script trampoline in ``.data/scripts/``. Build RPATH assumes
``prefix/bin`` and breaks after ``auditwheel repair`` unless rewritten
relative to the scripts layout:

  $ORIGIN/../.eon_akmc.mesonpy.libs:$ORIGIN/../eon_akmc.libs
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import os
import stat
import subprocess
import tempfile
import zipfile
from pathlib import Path


def is_elf(path: Path) -> bool:
    with path.open("rb") as handle:
        return handle.read(4) == b"\x7fELF"


def ensure_executable(path: Path) -> None:
    """Keep +x on ELF payloads and console-script trampolines."""
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def ensure_elf_executable(path: Path) -> None:
    ensure_executable(path)


def ensure_script_executables(root: Path) -> None:
    """Force +x on ELF files and ``*.data/scripts/*`` trampolines."""
    for path in root.rglob("*"):
        if not path.is_file():
            continue
        if is_elf(path):
            ensure_executable(path)
            continue
        # meson-python console-script wrappers land here and must be executable
        # for ``bin/eonclient`` after pip install.
        if path.parent.name == "scripts" and ".data" in path.parent.parent.name:
            ensure_executable(path)


def extract_wheel(wheel: Path, root: Path) -> None:
    """Unpack a wheel and restore Unix modes from ZipInfo when present.

    ``ZipFile.extractall`` ignores ``external_attr`` on POSIX, which would drop
    the +x bit from ``eon_akmc.scripts/eonclient`` / ``*.data/scripts`` and
    break the console-script trampoline. Always force +x on ELF members and
    data-scheme scripts after extract.
    """
    root.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(wheel) as archive:
        archive.extractall(root)
        for info in archive.infolist():
            if info.is_dir():
                continue
            mode = (info.external_attr >> 16) & 0xFFFF
            if mode == 0:
                continue
            target = root / info.filename
            if target.is_file():
                target.chmod(mode)
    ensure_script_executables(root)


def rewrite_record(root: Path) -> None:
    record = next(root.glob("*.dist-info/RECORD"))
    rows: list[str] = []
    for path in root.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(root).as_posix()
        if rel.endswith(".dist-info/RECORD"):
            rows.append(f"{rel},,")
            continue
        data = path.read_bytes()
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
        rows.append(f"{rel},sha256={digest},{len(data)}")
    record.write_text("\n".join(sorted(rows)) + "\n", encoding="utf-8")


def write_wheel(root: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(
        dest, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as archive:
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            arc = path.relative_to(root).as_posix()
            info = zipfile.ZipInfo(arc)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = (path.stat().st_mode & 0xFFFF) << 16
            archive.writestr(info, path.read_bytes())


def repair(wheel: Path, dest: Path) -> Path:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "unpack"
        extract_wheel(wheel, root)
        mesonpy = next(
            d for d in root.rglob("*") if d.is_dir() and d.name == ".eon_akmc.mesonpy.libs"
        )
        awlibs = next(d for d in root.rglob("*") if d.is_dir() and d.name == "eon_akmc.libs")
        for elf in [p for p in root.rglob("*") if p.is_file() and is_elf(p)]:
            parts = []
            for rel in (
                os.path.relpath(mesonpy, elf.parent),
                os.path.relpath(awlibs, elf.parent),
                ".",
            ):
                parts.append("$ORIGIN" if rel == "." else f"$ORIGIN/{rel}")
            seen: set[str] = set()
            rpath: list[str] = []
            for part in parts:
                if part not in seen:
                    seen.add(part)
                    rpath.append(part)
            subprocess.check_call(
                ["patchelf", "--force-rpath", "--set-rpath", ":".join(rpath), str(elf)]
            )
            ensure_elf_executable(elf)
            rp = subprocess.check_output(["readelf", "-d", str(elf)], text=True)
            for line in rp.splitlines():
                if "RPATH" in line or "RUNPATH" in line:
                    if any(
                        marker in line
                        for marker in (
                            "/home/",
                            "/Users/",
                            "/opt/conda",
                            "/usr/local",
                            "/tmp/",
                            "/work/",
                        )
                    ):
                        raise SystemExit(f"host path remains in RPATH of {elf}: {line}")
        rewrite_record(root)
        write_wheel(root, dest)
    return dest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    print(repair(args.wheel.resolve(), args.output.resolve()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
