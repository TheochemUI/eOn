#!/usr/bin/env python3
"""Embed redistribution notices for auditwheel-vendored runtimes.

Adds texts under ``*.dist-info/licenses/`` for:

* eOn itself (``LICENSE`` as both LICENSE and COPYING)
* Cap'n Proto 1.0.2 MIT license (libcapnp / libcapnp-rpc / libkj / libkj-async)
* GCC runtime exception + GPL texts for libgfortran / libgomp / libquadmath

Designed to run inside the manylinux repair environment where
``/usr/share/licenses/libgcc`` and the Cap'n Proto source/install are
available. ``--project-root`` supplies eOn's LICENSE. Cap'n Proto may be
taken from ``--capnp-license`` or ``CAPNP_LICENSE_FILE``.
"""
from __future__ import annotations

import argparse
import os
import shutil
import sys
import tempfile
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parent
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

from eon_akmc_repair_wheel_rpath import (  # noqa: E402
    extract_wheel,
    rewrite_record,
    write_wheel,
)


CAPNP_NOTICE = """\
Cap'n Proto C++ libraries bundled in eon_akmc.libs/
====================================================

  libcapnp-*.so.1.0.2
  libcapnp-rpc-*.so.1.0.2
  libkj-*.so.1.0.2
  libkj-async-*.so.1.0.2

Built from Cap'n Proto v1.0.2 via scripts/pyeonclient_manylinux_deps.sh
(SHARED + PIC). Copyright (c) 2013-2017 Sandstorm Development Group, Inc.;
Cloudflare, Inc.; and other contributors. MIT License.
"""

GCC_NOTICE = """\
GCC runtime libraries bundled in eon_akmc.libs/
================================================

  libgfortran-*.so.*
  libgomp-*.so.*
  libquadmath-*.so.*

Vendored by auditwheel from the manylinux image. Covered by GPLv3 with the
GCC RUNTIME LIBRARY EXCEPTION Version 3.1 (COPYING.RUNTIME) plus the
accompanying GPL/LGPL texts from the libgcc / libquadmath license packages.
"""


def _copy(src: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)


def _write(dest: Path, text: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(text, encoding="utf-8")


def collect_licenses(
    project_root: Path,
    dest: Path,
    *,
    capnp_license: Path | None,
    libgcc_licenses: Path,
) -> list[str]:
    """Populate ``dest`` with license files; return relative paths."""
    eon_license = project_root / "LICENSE"
    if not eon_license.is_file():
        raise SystemExit(f"missing project LICENSE: {eon_license}")
    _copy(eon_license, dest / "eOn" / "LICENSE")
    _copy(eon_license, dest / "eOn" / "COPYING")
    _write(
        dest / "eOn" / "SOURCE.txt",
        "eOn / eon-akmc\nSource tree LICENSE (BSD-3-Clause); also recorded as COPYING.\n",
    )

    if capnp_license is None:
        env = os.environ.get("CAPNP_LICENSE_FILE", "").strip()
        capnp_license = Path(env) if env else None
    if capnp_license is None:
        for candidate in (
            Path("/usr/local/share/doc/capnproto/LICENSE"),
            Path("/tmp/capnp-src/LICENSE"),
            Path("/tmp/capnp-src/c++/../LICENSE"),
        ):
            if candidate.is_file():
                capnp_license = candidate
                break
    if capnp_license is None or not capnp_license.is_file():
        raise SystemExit(
            "Cap'n Proto LICENSE not found; pass --capnp-license or set CAPNP_LICENSE_FILE"
        )
    _copy(capnp_license, dest / "capnproto-1.0.2" / "LICENSE")
    _write(dest / "capnproto-1.0.2" / "LICENSE.txt", "../LICENSE\n")
    _write(dest / "capnproto-1.0.2" / "NOTICE.txt", CAPNP_NOTICE)
    _write(
        dest / "capnproto-1.0.2" / "SOURCE.txt",
        "Cap'n Proto v1.0.2 (https://github.com/capnproto/capnproto)\n",
    )

    runtime = dest / "gcc-runtime"
    required = ("COPYING.RUNTIME", "COPYING3")
    for name in required:
        src = libgcc_licenses / name
        if not src.is_file():
            raise SystemExit(f"missing GCC license text: {src}")
        _copy(src, runtime / name)
    for name in ("COPYING", "COPYING.LIB", "COPYING3.LIB"):
        src = libgcc_licenses / name
        if src.is_file():
            _copy(src, runtime / name)
    quad = Path("/usr/share/licenses/libquadmath/COPYING.LIB.libquadmath")
    if quad.is_file():
        _copy(quad, runtime / "COPYING.LIB.libquadmath")
    _write(runtime / "NOTICE.txt", GCC_NOTICE)
    # Optional RPM provenance when running on manylinux
    provenance_lines = []
    for pkg in ("libgfortran", "libgomp", "libquadmath", "libgcc"):
        try:
            import subprocess

            out = subprocess.check_output(
                ["rpm", "-q", "--qf", "%{NAME}-%{VERSION}-%{RELEASE} LICENSE=%{LICENSE}\n", pkg],
                text=True,
                stderr=subprocess.DEVNULL,
            )
            provenance_lines.append(out.rstrip())
        except (FileNotFoundError, subprocess.CalledProcessError, OSError):
            continue
    if provenance_lines:
        _write(runtime / "RPM-PROVENANCE.txt", "\n".join(provenance_lines) + "\n")

    return sorted(p.relative_to(dest).as_posix() for p in dest.rglob("*") if p.is_file())


# Core metadata 2.4 is required for License-File (PEP 639 / core-metadata).
# Paths are relative to ``*.dist-info/licenses/`` (no ``licenses/`` prefix).
METADATA_VERSION = "2.4"
DESCRIPTION_CONTENT_TYPE = "text/plain; charset=UTF-8"


def update_metadata_license_files(dist_info: Path, license_rels: list[str]) -> None:
    """Rewrite METADATA for PyPI-acceptable core metadata 2.4 + License-File.

    PyPI rejected Metadata-Version 2.1 wheels that carried ``License-File``
    (introduced in 2.4) and ``License-File: licenses/...`` paths. License-File
    values must be relative to ``.dist-info/licenses/``.
    """
    meta = dist_info / "METADATA"
    text = meta.read_text(encoding="utf-8")
    if "\n\n" in text:
        header, body = text.split("\n\n", 1)
    else:
        header, body = text, ""

    lines = header.splitlines()
    version = ""
    summary = ""
    has_description_content_type = False
    filtered: list[str] = []
    for line in lines:
        if line.startswith("License-File:"):
            continue
        if line.startswith("Metadata-Version:"):
            filtered.append(f"Metadata-Version: {METADATA_VERSION}")
            continue
        if line.startswith("Description-Content-Type:"):
            has_description_content_type = True
            filtered.append(f"Description-Content-Type: {DESCRIPTION_CONTENT_TYPE}")
            continue
        if line.startswith("Version:"):
            version = line.split(":", 1)[1].strip()
        if line.startswith("Summary:"):
            summary = line.split(":", 1)[1].strip()
        filtered.append(line)

    if not any(ln.startswith("Metadata-Version:") for ln in filtered):
        filtered.insert(0, f"Metadata-Version: {METADATA_VERSION}")

    out: list[str] = []
    inserted_license_files = False
    for line in filtered:
        out.append(line)
        if not inserted_license_files and line.startswith("License:"):
            for rel in license_rels:
                # Paths relative to .dist-info/licenses/ (no licenses/ prefix).
                out.append(f"License-File: {rel}")
            inserted_license_files = True
    if not inserted_license_files:
        raise SystemExit("METADATA has no License: field")

    if not has_description_content_type:
        # Place after Requires-Dist block / before body; append to headers.
        out.append(f"Description-Content-Type: {DESCRIPTION_CONTENT_TYPE}")

    body = body.strip()
    if not body:
        # Short plain-text description required when License-File / 2.4 is used.
        docs = (
            f"https://eondocs.org/versions/v{version}/"
            if version
            else "https://eondocs.org/"
        )
        body = (
            "eOn kinetic Monte Carlo and adaptive kinetic Monte Carlo. "
            f"Documentation and tutorials: {docs}"
        )
        if summary and summary not in body:
            # Keep summary discoverable in the body when useful.
            pass

    meta.write_text("\n".join(out) + "\n\n" + body + "\n", encoding="utf-8")


def embed(wheel: Path, dest: Path, project_root: Path, capnp_license: Path | None) -> Path:
    libgcc = Path(os.environ.get("LIBGCC_LICENSES_DIR", "/usr/share/licenses/libgcc"))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "unpack"
        extract_wheel(wheel, root)
        dist_info = next(root.glob("*.dist-info"))
        lic_root = dist_info / "licenses"
        if lic_root.exists():
            shutil.rmtree(lic_root)
        lic_root.mkdir(parents=True)
        rels = collect_licenses(
            project_root, lic_root, capnp_license=capnp_license, libgcc_licenses=libgcc
        )
        update_metadata_license_files(dist_info, rels)
        # Local import keeps the repair helper free of packaging/twine deps.
        from eon_akmc_validate_wheel_metadata import validate_dist_info  # noqa: E402

        validate_dist_info(dist_info)
        rewrite_record(root)
        write_wheel(root, dest)
    return dest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="eOn checkout containing LICENSE",
    )
    parser.add_argument(
        "--capnp-license",
        type=Path,
        default=None,
        help="Path to Cap'n Proto top-level LICENSE (MIT)",
    )
    args = parser.parse_args()
    path = embed(
        args.wheel.resolve(),
        args.output.resolve(),
        args.project_root.resolve(),
        args.capnp_license.resolve() if args.capnp_license else None,
    )
    print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
