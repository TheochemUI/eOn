#!/usr/bin/env python3
"""Validate eon-akmc wheel core metadata for PyPI upload.

Checks:

* ``Metadata-Version`` is 2.4+ when ``License-File`` is present
* every ``License-File`` path resolves under ``*.dist-info/licenses/``
  (paths relative to that directory; no ``licenses/`` prefix)
* ``Description-Content-Type`` is present and description body is non-empty
* ``packaging.metadata.Metadata.from_email(..., validate=True)`` accepts METADATA

Intended for CI after license embed / before Trusted Publishing.
"""
from __future__ import annotations

import argparse
import tempfile
import zipfile
from pathlib import Path


def _from_email(raw: bytes | str):
    try:
        from packaging.metadata import Metadata
    except ImportError as exc:  # pragma: no cover - CI installs packaging
        raise SystemExit(
            "packaging is required for Metadata.from_email validation; "
            "pip install 'packaging>=24'"
        ) from exc

    try:
        return Metadata.from_email(raw, validate=True)
    except TypeError:
        return Metadata.from_email(raw)
    except Exception as exc:
        # packaging raises ExceptionGroup / InvalidMetadata for 2.1+License-File
        raise SystemExit(f"packaging.metadata.Metadata.from_email failed: {exc}") from exc


def _maj_min(value: object) -> tuple[int, int]:
    parts = str(value).split(".")
    try:
        return int(parts[0]), int(parts[1] if len(parts) > 1 else 0)
    except ValueError as exc:
        raise SystemExit(f"unparseable Metadata-Version: {value!r}") from exc


def validate_dist_info(dist_info: Path) -> None:
    meta_path = dist_info / "METADATA"
    if not meta_path.is_file():
        raise SystemExit(f"missing METADATA: {meta_path}")
    raw = meta_path.read_bytes()
    text = raw.decode("utf-8")

    headers = text.split("\n\n", 1)[0]
    header_version = ""
    header_license_files: list[str] = []
    has_description_content_type = False
    for line in headers.splitlines():
        if line.startswith("Metadata-Version:"):
            header_version = line.split(":", 1)[1].strip()
        elif line.startswith("License-File:"):
            header_license_files.append(line.split(":", 1)[1].strip())
        elif line.startswith("Description-Content-Type:"):
            has_description_content_type = True

    if header_license_files and _maj_min(header_version) < (2, 4):
        raise SystemExit(
            f"License-File requires Metadata-Version 2.4+, got {header_version!r}"
        )

    lic_root = dist_info / "licenses"
    missing: list[str] = []
    bad_prefix: list[str] = []
    for rel in header_license_files:
        if rel.startswith("licenses/"):
            bad_prefix.append(rel)
            continue
        path = lic_root / rel
        if not path.is_file():
            missing.append(rel)
    if bad_prefix:
        raise SystemExit(
            "License-File paths must be relative to .dist-info/licenses/ "
            f"(no licenses/ prefix): {bad_prefix}"
        )
    if missing:
        raise SystemExit(f"License-File targets missing under {lic_root}: {missing}")

    if header_license_files and not has_description_content_type:
        raise SystemExit("Description-Content-Type required with License-File")

    body = text.split("\n\n", 1)[1].strip() if "\n\n" in text else ""
    if header_license_files and not body:
        raise SystemExit("METADATA description body is empty")

    parsed = _from_email(raw)
    version = getattr(parsed, "metadata_version", None) or header_version
    license_files = list(getattr(parsed, "license_files", None) or [])
    if license_files and _maj_min(version) < (2, 4):
        raise SystemExit(
            f"parsed Metadata-Version {version!r} too old for License-File"
        )
    description = (getattr(parsed, "description", None) or "").strip()
    if not body and not description:
        raise SystemExit("METADATA description body is empty")

    print(
        f"OK metadata {header_version or version}; "
        f"{len(header_license_files or license_files)} License-File(s); "
        f"description={len(body or description)} chars"
    )


def validate_wheel(wheel: Path) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        with zipfile.ZipFile(wheel) as archive:
            archive.extractall(root)
        dist_infos = list(root.glob("*.dist-info"))
        if len(dist_infos) != 1:
            raise SystemExit(f"expected one dist-info in {wheel}, found {dist_infos}")
        validate_dist_info(dist_infos[0])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "wheels",
        nargs="+",
        type=Path,
        help="Wheel path(s) to validate",
    )
    args = parser.parse_args()
    for wheel in args.wheels:
        print(f"validate {wheel}")
        validate_wheel(wheel.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
