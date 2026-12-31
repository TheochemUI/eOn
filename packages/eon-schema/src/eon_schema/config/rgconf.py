"""Resolve and hydrate eOn config.ini through rgconf 0.6.0 or newer.

``resolve_ini_with_rgconf`` returns the canonical field map (or detailed
provenance envelope / LI-NEB map) from ``eonLegacyIni`` or ``eonServerYaml``.
``hydrate_ini_with_rgconf`` returns ``(hydrated_sections, explicit_overrides)``
projected back to catalog INI ``(section, key)`` pairs.
"""

from __future__ import annotations

import enum
from collections.abc import Mapping
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

from eon_schema._deps import ensure_import
from eon_schema.config.ini import format_ini_value

EON_LEGACY_INI = "eonLegacyIni"
EON_SERVER_YAML = "eonServerYaml"
_MIN_VERSION = "0.6.0"
_INSTALL_SPEC = "rgconf>=0.6.0"

_EXPLICIT_RGCONF_STATUS = frozenset(
    {"explicitlySet", "deprecatedAlias", "layeredOverride", "mutatedMidRun"}
)

Source = str | Path | Mapping[str, Mapping[str, Any]]
IniSections = dict[str, dict[str, Any]]


def _version_parts(text: str) -> tuple[int, ...]:
    core = text.split("+", 1)[0].split("-", 1)[0]
    parts: list[int] = []
    for piece in core.split("."):
        digits = ""
        for char in piece:
            if char.isdigit():
                digits += char
            else:
                break
        if not digits:
            break
        parts.append(int(digits))
    return tuple(parts)


def _older_than(found: str, minimum: str) -> bool:
    left = _version_parts(found)
    right = _version_parts(minimum)
    if not left:
        return False
    width = max(len(left), len(right))
    left = left + (0,) * (width - len(left))
    right = right + (0,) * (width - len(right))
    return left < right


def _load_rgconf() -> Any:
    module = ensure_import(
        "rgconf",
        install_spec=_INSTALL_SPEC,
        extra_hint="Or: pip install 'eon-schema[rgconf]'",
    )
    try:
        found = version("rgconf")
    except PackageNotFoundError:
        found = ""
    if found and _older_than(found, _MIN_VERSION):
        raise ImportError(
            f"rgconf {found} is installed; eon-schema requires "
            f"{_INSTALL_SPEC} for the v0.6.0 INI aliases and transforms. "
            f"pip install '{_INSTALL_SPEC}'"
        )
    return module


def _token(section: str, key: str, value: Any) -> str:
    if isinstance(value, enum.Enum):
        value = value.value
    if isinstance(value, (bool, int, float, str)):
        token = format_ini_value(value)
    else:
        raise TypeError(
            f"[{section}] {key} must be a bool, number, or string "
            f"(got {type(value).__name__})"
        )
    if "\n" in token or "\r" in token:
        raise ValueError(f"[{section}] {key} contains a newline")
    return token


def render_ini(sections: Mapping[str, Mapping[str, Any]]) -> str:
    """Render a section mapping to config.ini text. None values are omitted."""
    lines: list[str] = []
    for section, options in sections.items():
        if not isinstance(options, Mapping):
            raise TypeError(
                f"section {section!r} must map option names to values"
            )
        lines.append(f"[{section}]")
        for key, value in options.items():
            if value is None:
                continue
            lines.append(f"{key} = {_token(str(section), str(key), value)}")
        lines.append("")
    return "\n".join(lines).rstrip() + ("\n" if lines else "")


def _coerce(source: Source, path: str) -> tuple[str, str]:
    if isinstance(source, Mapping):
        return render_ini(source), path
    if isinstance(source, Path):
        target = source / "config.ini" if source.is_dir() else source
        text = target.read_text(encoding="utf-8")
        label = target.name if path == "config.ini" else path
        return text, label
    if isinstance(source, str):
        looks_like_path = (
            "\n" not in source and "\r" not in source and "[" not in source
        )
        if looks_like_path:
            candidate = Path(source)
            if candidate.is_dir():
                candidate = candidate / "config.ini"
            if candidate.is_file():
                text = candidate.read_text(encoding="utf-8")
                label = candidate.name if path == "config.ini" else path
                return text, label
        return source, path
    raise TypeError(
        "source must be INI text, a filesystem path, or a section mapping"
    )


def _primary_ini_alias(param: Mapping[str, Any]) -> tuple[str, str] | None:
    aliases = [
        alias
        for alias in param.get("aliases") or []
        if alias.get("format") == "ini"
        and alias.get("section")
        and alias.get("key")
    ]
    if not aliases:
        return None
    leaf = str(param.get("key", "")).rsplit(".", 1)[-1]
    for alias in aliases:
        if alias.get("key") == leaf:
            return str(alias["section"]), str(alias["key"])
    first = aliases[0]
    return str(first["section"]), str(first["key"])


def _primary_ini_by_key(
    catalog: Mapping[str, Any],
) -> dict[str, tuple[str, str]]:
    out: dict[str, tuple[str, str]] = {}
    for param in catalog.get("params") or []:
        key = param.get("key")
        pair = _primary_ini_alias(param)
        if key and pair is not None:
            out[str(key)] = pair
    return out


def _via_ini_pair(via: Any) -> tuple[str, str] | None:
    if not isinstance(via, str) or not via.startswith("[") or "]" not in via:
        return None
    section, rest = via[1:].split("]", 1)
    section = section.strip()
    key = rest.strip()
    if not section or not key:
        return None
    return section, key


def _norm_ws(text: str) -> str:
    """Collapse whitespace so ``GPR  Dimer`` matches the catalog spelling."""
    return " ".join(str(text).split())


def _split_ini_opt(line: str) -> tuple[str, str] | None:
    """Split ``key = value`` or ``key: value`` on the first delimiter."""
    eq = line.find("=")
    colon = line.find(":")
    if eq < 0 and colon < 0:
        return None
    if eq < 0 or (colon >= 0 and colon < eq):
        idx = colon
    else:
        idx = eq
    key = line[:idx].strip()
    if not key:
        return None
    return key, line[idx + 1 :].strip()


def _rgconf_value(value: str) -> str:
    """Put a value with ``#`` or ``;`` in quotes.

    Both characters belong to the value in the parser of eOn. rgconf 0.7.0
    and newer start a comment at one that stands outside quotes. Every
    version takes a pair of quotes around the value off again.
    """
    if "#" not in value and ";" not in value:
        return value
    for quote in "\"'":
        if value[0] == value[-1] == quote and value.count(quote) == 2:
            return value
    for quote in "\"'":
        if quote not in value:
            return quote + value + quote
    raise ValueError(
        "rgconf cannot read a value with '#' or ';' and both kinds of "
        f"quotes: {value}"
    )


def _rgconf_ini_index(
    catalog: Mapping[str, Any],
) -> tuple[dict[tuple[str, str], tuple[str, str]], dict[str, str]]:
    """Casefolded INI aliases mapped back to catalog spelling."""
    pairs: dict[tuple[str, str], tuple[str, str]] = {}
    sections: dict[str, str] = {}
    for param in catalog.get("params") or []:
        for alias in param.get("aliases") or []:
            if not isinstance(alias, dict) or alias.get("format") != "ini":
                continue
            section = alias.get("section")
            key = alias.get("key")
            if not section or not key:
                continue
            section = str(section)
            key = str(key)
            sec_cf = _norm_ws(section).casefold()
            sections.setdefault(sec_cf, section)
            pairs.setdefault(
                (sec_cf, _norm_ws(key).casefold()), (section, key)
            )
    return pairs, sections


def _project_ini_for_rgconf(
    text: str,
    catalog: Mapping[str, Any],
    *,
    drop_unknown: bool,
) -> str:
    """Rewrite INI spelling so rgconf's exact matcher recognizes case/spacing/colon.

    A value with ``#`` or ``;`` is written in quotes, see :func:`_rgconf_value`.
    """
    pairs, sections = _rgconf_ini_index(catalog)
    out: list[str] = []
    section = ""
    section_cf = ""
    section_known = False
    wrote = False

    def ensure_header() -> None:
        nonlocal wrote
        if not wrote:
            out.append(f"[{section}]")
            wrote = True

    for raw in (text or "").splitlines():
        line = raw.strip()
        if not line or line[0] in "#;":
            continue
        if line.startswith("["):
            end = line.find("]")
            wrote = False
            if end < 0:
                section = ""
                section_cf = ""
                section_known = False
                if not drop_unknown:
                    out.append(line)
                continue
            header = _norm_ws(line[1:end])
            section_cf = header.casefold()
            canonical = sections.get(section_cf)
            if canonical is None:
                section = header
                section_known = False
                if not drop_unknown:
                    out.append(line)
                continue
            section = canonical
            section_known = True
            continue
        if not section:
            if not drop_unknown:
                out.append(line)
            continue
        opt = _split_ini_opt(line)
        if opt is None:
            if section_known or not drop_unknown:
                if section_known:
                    ensure_header()
                out.append(line)
            continue
        key, raw_value = opt
        value = _rgconf_value(raw_value)
        line = line[: len(line) - len(raw_value)] + value
        if not section_known:
            if not drop_unknown:
                out.append(line)
            continue
        pair = pairs.get((section_cf, _norm_ws(key).casefold()))
        if pair is None:
            if drop_unknown:
                continue
            ensure_header()
            out.append(line)
            continue
        canon_key = pair[1]
        ensure_header()
        out.append(f"{canon_key} = {value}")
    if not out:
        return ""
    return "\n".join(out) + "\n"


def resolve_ini_with_rgconf(
    source: Source,
    *,
    path: str = "config.ini",
    profile: str = EON_LEGACY_INI,
    detailed: bool = False,
    lineb: bool = False,
) -> dict[str, Any]:
    """Resolve *source* with rgconf.

    ``profile`` is ``eonLegacyIni`` (client INI) or ``eonServerYaml`` (server).
    ``detailed=True`` returns the provenance envelope from
    ``resolve_ini_detailed``. ``lineb=True`` returns
    ``resolve_lineb_ini_fields`` (LI-NEB fields plus profile defaults) and
    cannot be combined with ``detailed``.
    """
    if not isinstance(profile, str) or not profile.strip():
        raise ValueError("profile must be a non-empty string")
    if detailed and lineb:
        raise ValueError(
            "lineb=True returns resolve_lineb_ini_fields, which has no "
            "detailed envelope"
        )
    text, label = _coerce(source, path)
    rgconf = _load_rgconf()
    if hasattr(rgconf, "catalog"):
        text = _project_ini_for_rgconf(
            text, rgconf.catalog(), drop_unknown=False
        )
    if lineb:
        return rgconf.resolve_lineb_ini_fields(profile, text, label)
    if detailed:
        return rgconf.resolve_ini_detailed(profile, text, label)
    return rgconf.resolve_ini_fields(profile, text, label)


def hydrate_ini_with_rgconf(
    user: Source,
    *,
    path: str = "config.ini",
    profile: str = EON_LEGACY_INI,
) -> tuple[IniSections, IniSections]:
    """Return ``(hydrated_sections, explicit_overrides)`` from rgconf.

    Hydrated sections include profile defaults, mapped to each parameter's
    primary INI ``(section, key)``. Section and key spelling is canonicalized
    the same way as :func:`resolve_ini_with_rgconf` before resolution.
    Explicit overrides use the INI pair rgconf recorded in ``via`` when that
    pair is present, so a second alias such as ``unix_socket_path`` stays the
    key the catalog lists.
    """
    rgconf = _load_rgconf()
    detailed = resolve_ini_with_rgconf(
        user,
        path=path,
        profile=profile,
        detailed=True,
    )
    primary = _primary_ini_by_key(rgconf.catalog())
    hydrated: IniSections = {}
    explicit: IniSections = {}
    fields = detailed.get("fields") or {}
    for key, field in fields.items():
        if not isinstance(field, dict):
            continue
        if field.get("status") in _EXPLICIT_RGCONF_STATUS:
            continue
        value = field.get("value")
        if value is None:
            continue
        pair = primary.get(str(key))
        if pair is None:
            continue
        hydrated.setdefault(pair[0], {})[pair[1]] = value
    for key, field in fields.items():
        if not isinstance(field, dict):
            continue
        if field.get("status") not in _EXPLICIT_RGCONF_STATUS:
            continue
        value = field.get("value")
        if value is None:
            continue
        pair = _via_ini_pair(field.get("via")) or primary.get(str(key))
        if pair is None:
            continue
        hydrated.setdefault(pair[0], {})[pair[1]] = value
        explicit.setdefault(pair[0], {})[pair[1]] = value
    return hydrated, explicit


__all__ = [
    "EON_LEGACY_INI",
    "EON_SERVER_YAML",
    "hydrate_ini_with_rgconf",
    "render_ini",
    "resolve_ini_with_rgconf",
]
