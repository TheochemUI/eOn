#!/usr/bin/env python3
"""Check L0 eon_params_catalog.json keys against rgconf aliases and fields.

A catalog key is covered when an INI alias or a schema field corresponds to
it. Correspondence is the catalog section plus snake (or an ini_order
spelling), the flat config.ini alias, an INI alias key equal to one of those
spellings in any section, or a schema field whose name is the catalog capnp
identifier or snake.

Pass --rgconf-dir to read crates/rgconf-core/schema (or schema/). With no
directory, the installed rgconf Python module's catalog() is used.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CATALOG = REPO / "schema" / "eon_params_catalog.json"

FIELD_RE = re.compile(
    r"(?m)^[ \t]*([A-Za-z_][A-Za-z0-9_]*)[ \t]+@\d+[ \t]*:"
)
GROUP_RE = re.compile(r"\(\s*format\s*=\s*\"ini\"\s*,(.*?)\)", re.DOTALL)
SECTION_RE = re.compile(r"section\s*=\s*\"([^\"]*)\"")
KEY_RE = re.compile(r"key\s*=\s*\"([^\"]*)\"")


def strip_hash_comments(text: str) -> str:
    out: list[str] = []
    in_string = False
    i = 0
    while i < len(text):
        ch = text[i]
        if ch == '"':
            in_string = not in_string
            out.append(ch)
        elif ch == "#" and not in_string:
            while i < len(text) and text[i] != "\n":
                i += 1
            continue
        else:
            out.append(ch)
        i += 1
    return "".join(out)


def schema_dir(root: Path) -> Path:
    for rel in (Path("crates/rgconf-core/schema"), Path("schema")):
        candidate = root / rel
        if candidate.is_dir():
            return candidate
    raise SystemExit(f"no rgconf schema directory under {root}")


def load_schemas(root: Path) -> tuple[set[tuple[str, str]], set[str]]:
    folder = schema_dir(root)
    aliases: set[tuple[str, str]] = set()
    fields: set[str] = set()
    files = sorted(folder.glob("*.capnp"))
    if not files:
        raise SystemExit(f"no .capnp files in {folder}")
    for path in files:
        text = strip_hash_comments(path.read_text(encoding="utf-8"))
        for name in FIELD_RE.findall(text):
            fields.add(name)
        for group in GROUP_RE.findall(text):
            section = SECTION_RE.search(group)
            key = KEY_RE.search(group)
            if section and key:
                aliases.add((section.group(1).casefold(), key.group(1).casefold()))
    return aliases, fields


def load_module() -> tuple[set[tuple[str, str]], set[str]]:
    try:
        import rgconf
    except ImportError as exc:
        raise SystemExit(
            "rgconf is not importable; pass --rgconf-dir"
        ) from exc
    catalog = rgconf.catalog()
    params = catalog.get("params")
    if not isinstance(params, list):
        raise SystemExit("rgconf.catalog() did not return a params list")
    aliases: set[tuple[str, str]] = set()
    fields: set[str] = set()
    for param in params:
        key = str(param.get("key", ""))
        if key:
            fields.add(key.rsplit(".", 1)[-1])
        for alias in param.get("aliases") or []:
            if not isinstance(alias, dict):
                continue
            if str(alias.get("format", "")).casefold() != "ini":
                continue
            section = str(alias.get("section", ""))
            name = str(alias.get("key", ""))
            if section and name:
                aliases.add((section.casefold(), name.casefold()))
    return aliases, fields


def flat_index(catalog: dict) -> dict[str, tuple[str, str]]:
    index: dict[str, tuple[str, str]] = {}
    for row in catalog.get("flat_aliases") or []:
        path = row.get("ssot_path")
        flat_key = row.get("flat_key")
        section = row.get("yaml_section")
        if path and flat_key and section:
            index[str(path)] = (str(section), str(flat_key))
    return index


def spellings(section: str, field: dict, flats: dict[str, tuple[str, str]]) -> list[tuple[str, str]]:
    snake = str(field["snake"])
    names = [snake]
    capnp = field.get("capnp")
    if capnp:
        names.append(str(capnp))
    for extra in field.get("ini_order") or []:
        names.append(str(extra))
    pairs = [(section, name) for name in names]
    flat = flats.get(f"{section}.{snake}")
    if flat is not None:
        pairs.append(flat)
        names.append(flat[1])
    return pairs


def is_covered(
    section: str,
    field: dict,
    flats: dict[str, tuple[str, str]],
    aliases: set[tuple[str, str]],
    fields: set[str],
) -> bool:
    pairs = spellings(section, field, flats)
    for sec, key in pairs:
        if (sec.casefold(), key.casefold()) in aliases:
            return True
    wanted = {key.casefold() for _, key in pairs}
    if any(key in wanted for _, key in aliases):
        return True
    snake = str(field["snake"])
    capnp = str(field.get("capnp") or "")
    if capnp and capnp in fields:
        return True
    if snake in fields:
        return True
    return False


def catalog_keys(catalog: dict) -> tuple[list[tuple[str, dict]], int]:
    """Scalar L0 keys. Nested group nodes are not keys; their children are."""
    rows: list[tuple[str, dict]] = []
    skipped = 0
    sections = catalog.get("sections") or {}
    for section, body in sections.items():
        for field in body.get("fields") or []:
            if not isinstance(field, dict) or "snake" not in field:
                continue
            if field.get("nested"):
                skipped += 1
                continue
            rows.append((str(section), field))
    return rows, skipped


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--rgconf-dir",
        type=Path,
        help="rgconf checkout (schemas under crates/rgconf-core/schema)",
    )
    parser.add_argument(
        "--catalog",
        type=Path,
        default=DEFAULT_CATALOG,
        help="eon_params_catalog.json (default: schema/eon_params_catalog.json)",
    )
    args = parser.parse_args(argv)
    catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
    if args.rgconf_dir is not None:
        aliases, fields = load_schemas(args.rgconf_dir)
        source = str(args.rgconf_dir)
    else:
        aliases, fields = load_module()
        source = "rgconf Python module"
    flats = flat_index(catalog)
    rows, skipped_nested = catalog_keys(catalog)
    gaps: list[str] = []
    for section, field in rows:
        if is_covered(section, field, flats, aliases, fields):
            continue
        snake = field["snake"]
        capnp = field.get("capnp", "")
        looked = ", ".join(f"{sec}.{key}" for sec, key in spellings(section, field, flats))
        gaps.append(f"{section}.{snake} capnp={capnp} looked_for={looked}")
    print(
        f"checked {len(rows)} L0 keys ({skipped_nested} nested groups skipped) "
        f"against {len(aliases)} INI aliases and {len(fields)} fields from {source}"
    )
    if gaps:
        print(f"gaps {len(gaps)}")
        for line in gaps:
            print(f"gap: {line}")
        return 1
    print("ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
