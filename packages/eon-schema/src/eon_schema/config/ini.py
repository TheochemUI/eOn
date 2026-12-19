"""INI helpers for eOn ``config.ini`` (shared by eon-akmc tooling + rgpycrumbs).

Priority surface for packages that **write** or **hydrate** job configs without
importing the full eon-akmc runtime:

* :func:`write_ini` — case-preserving dict → ``config.ini``
* :func:`defaults_from_catalog` / :func:`hydrate_ini` — L0 defaults + overrides
* :func:`unknown_ini_keys` — catch drift on covered L0 sections
* :func:`model_to_ini_section` — one L1 pydantic model → INI option map

L1 field names sometimes carry a section prefix (e.g. ``dimer_improved`` vs
INI ``improved``). Known renames live in :data:`INI_FIELD_ALIASES`.
"""

from __future__ import annotations

import configparser
import os
import stat
import tempfile
from pathlib import Path
from typing import Any, Mapping, MutableMapping, Optional, Sequence, Union

from eon_schema.ssot import load_catalog

PathLike = Union[str, Path]
IniSections = dict[str, dict[str, Any]]

# (INI section, L1 pydantic field name) → INI option name
INI_FIELD_ALIASES: dict[tuple[str, str], str] = {
    ("Dimer", "dimer_improved"): "improved",
    ("Dimer", "dimer_max_iterations"): "max_iterations",
    ("Dimer", "dimer_rotations_min"): "rotations_min",
    ("Dimer", "dimer_torque_min"): "torque_min",
    ("Dimer", "dimer_torque_max"): "torque_max",
    ("Dimer", "dimer_remove_rotation"): "remove_rotation",
}

# L1 class name → INI section title (ConfigParser section)
MODEL_INI_SECTION: dict[str, str] = {
    "MainConfig": "Main",
    "PotentialConfig": "Potential",
    "OptimizerConfig": "Optimizer",
    "StructureComparisonConfig": "Structure Comparison",
    "ProcessSearchConfig": "Process Search",
    "SaddleSearchConfig": "Saddle Search",
    "DimerConfig": "Dimer",
    "NudgedElasticBandConfig": "Nudged Elastic Band",
    "LanczosConfig": "Lanczos",
    "DavidsonConfig": "Davidson",
    "ARTnConfig": "ARTn",
    "IRAConfig": "IRA",
    "PrefactorConfig": "Prefactor",
    "DynamicsConfig": "Dynamics",
    "ParallelReplicaConfig": "Parallel Replica",
    "HyperdynamicsConfig": "Hyperdynamics",
    "AKMCConfig": "AKMC",
    "BasinHoppingConfig": "Basin Hopping",
    "CommunicatorConfig": "Communicator",
    "PathsConfig": "Paths",
    "DebugConfig": "Debug",
    "KDBConfig": "KDB",
    "RecyclingConfig": "Recycling",
    "AmselConfig": "amsel",
    "CoarseGrainingConfig": "Coarse Graining",
    "HessianConfig": "Hessian",
    "InstantonConfig": "Instanton",
    "LinebConfig": "Lineb",
    "ServeConfig": "Serve",
    "RefineConfig": "Refine",
    "Metatomic": "Metatomic",
    "XTBPot": "XTBPot",
    "ZBLPot": "ZBLPot",
    "SocketNWChemPot": "SocketNWChemPot",
    "RgpotPot": "RgpotPot",
    "Cpmd": "cpmd",
    "ASE_NWCHEM": "ASE_NWCHEM",
    "ASE_ORCA": "ASE_ORCA",
    "LBFGSConfig": "LBFGS",
    "CGConfig": "CG",
    "FIREConfig": "FIRE",
    "QuickMinConfig": "QuickMin",
    "SDConfig": "SD",
    "XtsciConfig": "Xtsci",
    "GPRDimerConfig": "GPR Dimer",
    "BGSDConfig": "BGSD",
    "DistributedReplicaConfig": "Distributed Replica",
    "AMSConfig": "AMS",
    "AMSIOConfig": "AMS_IO",
    "AMSEnvConfig": "AMSEnv",
}


def format_ini_value(value: Any) -> str:
    """Format a Python value for eOn ``config.ini`` (lowercase bools)."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if value is None:
        return ""
    return str(value)


def write_ini(
    path: PathLike,
    sections: Mapping[str, Mapping[str, Any]],
    *,
    dir_ok: bool = True,
) -> Path:
    """Write ``sections`` to ``config.ini``, preserving option case.

    If *path* is an existing directory (or *dir_ok* and path has no suffix),
    write ``path/config.ini``. Values are stringified via :func:`format_ini_value`.
    """
    out = Path(path)
    if out.is_dir() or (dir_ok and out.suffix == "" and not out.exists()):
        out.mkdir(parents=True, exist_ok=True)
        out = out / "config.ini"
    elif out.is_dir():
        out = out / "config.ini"
    parser = configparser.ConfigParser()
    parser.optionxform = str  # type: ignore[method-assign, assignment]
    for section, options in sections.items():
        if not parser.has_section(section):
            parser.add_section(section)
        for key, val in options.items():
            parser.set(section, str(key), format_ini_value(val))
    out.parent.mkdir(parents=True, exist_ok=True)
    fd, temp_path = tempfile.mkstemp(
        dir=str(out.parent),
        prefix="." + out.name + ".",
        suffix=".tmp",
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            parser.write(fh)
        try:
            mode = stat.S_IMODE(out.stat().st_mode)
        except OSError:
            mask = os.umask(0)
            os.umask(mask)
            mode = 0o666 & ~mask
        os.chmod(temp_path, mode)
        os.replace(temp_path, out)
    except BaseException:
        try:
            os.unlink(temp_path)
        except OSError:
            pass
        raise
    return out


def read_ini(path: PathLike) -> IniSections:
    """Read ``config.ini`` into a nested dict (case-preserving keys)."""
    parser = configparser.ConfigParser()
    parser.optionxform = str  # type: ignore[method-assign, assignment]
    p = Path(path)
    if p.is_dir():
        p = p / "config.ini"
    read = parser.read(p)
    if not read:
        raise FileNotFoundError(f"config.ini not found: {path}")
    out: IniSections = {}
    for section in parser.sections():
        out[section] = dict(parser.items(section))
    return out


def _scalar_fields(section: str) -> list[dict[str, Any]]:
    cat = load_catalog()
    data = cat.get("sections", {}).get(section, {})
    return [f for f in data.get("fields", []) if not f.get("nested")]


def defaults_from_catalog(
    section: Optional[str] = None,
    *,
    include_flat_aliases: bool = True,
) -> IniSections | dict[str, Any]:
    """L0 defaults for one section (flat dict) or all covered sections.

    Keys use **snake** names from the Cap'n Proto catalog (same as INI for
    covered groups). Optimizer flat aliases (``lbfgs_memory``, …) are included
    when *include_flat_aliases* is true.
    """
    cat = load_catalog()
    if section is not None:
        out: dict[str, Any] = {
            f["snake"]: f["default"]
            for f in _scalar_fields(section)
            if f.get("default") is not None
        }
        if include_flat_aliases and section == "Optimizer":
            for a in cat.get("flat_aliases", []):
                if a.get("yaml_section") == "Optimizer" and a.get("default") is not None:
                    out[a["flat_key"]] = a["default"]
        for path, val in cat.get("server_yaml_default_overrides", {}).items():
            sec, key = path.split(".", 1)
            if sec == section:
                out[key] = val
        return out

    all_secs: IniSections = {}
    for sec in cat.get("sections", {}):
        # skip nested Optimizer.* sub-structs as top-level INI sections
        if sec.startswith("Optimizer."):
            continue
        d = defaults_from_catalog(sec, include_flat_aliases=include_flat_aliases)
        assert isinstance(d, dict)
        if d:
            all_secs[sec] = d
    return all_secs


def hydrate_ini(
    user: Mapping[str, Mapping[str, Any]],
    *,
    base_sections: Optional[Sequence[str]] = None,
) -> IniSections:
    """Merge L0 catalog defaults with *user* overrides (user wins).

    If *base_sections* is None, hydrate every top-level catalog section that
    has defaults, then layer user sections (including unknown sections).
    """
    if base_sections is None:
        base = defaults_from_catalog()
        assert isinstance(base, dict)
        # type: defaults_from_catalog() without section returns IniSections
        merged: IniSections = {
            sec: dict(opts) for sec, opts in base.items()  # type: ignore[arg-type]
        }
    else:
        merged = {}
        for sec in base_sections:
            d = defaults_from_catalog(sec)
            assert isinstance(d, dict)
            merged[sec] = dict(d)

    for sec, opts in user.items():
        bucket = merged.setdefault(sec, {})
        for k, v in opts.items():
            bucket[k] = v
    return merged


def allowed_keys(section: str) -> set[str]:
    """Known option names: snakes, ini_order aliases, and Optimizer flats."""
    keys: set[str] = set()
    for f in _scalar_fields(section):
        keys.add(f["snake"])
        for name in f.get("ini_order") or []:
            keys.add(name)
    cat = load_catalog()
    if section == "Optimizer":
        for a in cat.get("flat_aliases", []):
            if a.get("yaml_section") == "Optimizer":
                keys.add(a["flat_key"])
    return keys


def unknown_ini_keys(
    settings: Mapping[str, Mapping[str, Any]],
    *,
    covered_only: bool = True,
) -> list[str]:
    """Return ``section.key`` paths not in the L0 catalog.

    Sections absent from the catalog are skipped when *covered_only* is True
    (so hand-written pot blocks like ``SocketNWChemPot`` are not flagged).
    """
    cat = load_catalog()
    known_sections = {
        s for s in cat.get("sections", {}) if not s.startswith("Optimizer.")
    }
    bad: list[str] = []
    for sec, opts in settings.items():
        if sec not in known_sections:
            if not covered_only:
                bad.append(f"{sec}.*")
            continue
        allowed = allowed_keys(sec)
        # Also accept nested Optimizer.* only via flat aliases under Optimizer
        for key in opts:
            if key not in allowed:
                bad.append(f"{sec}.{key}")
    return bad


def model_to_ini_section(
    model: Any,
    section: Optional[str] = None,
    *,
    exclude_none: bool = True,
) -> dict[str, str]:
    """Dump one L1 pydantic model to an INI option map (string values).

    Applies :data:`INI_FIELD_ALIASES` for known L1→INI renames.
    """
    name = type(model).__name__
    sec = section or MODEL_INI_SECTION.get(name)
    if not sec:
        raise ValueError(
            f"no INI section mapping for {name!r}; pass section= explicitly"
        )
    if hasattr(model, "model_dump"):
        data = model.model_dump()
    elif isinstance(model, Mapping):
        data = dict(model)
    else:
        raise TypeError(f"expected pydantic model, got {type(model)!r}")

    out: dict[str, str] = {}
    for key, val in data.items():
        if exclude_none and val is None:
            continue
        ini_key = INI_FIELD_ALIASES.get((sec, key), key)
        out[ini_key] = format_ini_value(val)
    return out


def models_to_ini(
    *models: Any,
    extra: Optional[Mapping[str, Mapping[str, Any]]] = None,
) -> IniSections:
    """Combine several L1 models into an INI section dict.

    Later models / *extra* override earlier keys on the same section.
    """
    sections: IniSections = {}
    for model in models:
        name = type(model).__name__
        sec = MODEL_INI_SECTION.get(name)
        if not sec:
            raise ValueError(f"no INI section mapping for {name!r}")
        opts = model_to_ini_section(model, sec)
        bucket = sections.setdefault(sec, {})
        bucket.update(opts)
    if extra:
        for sec, opts in extra.items():
            bucket = sections.setdefault(sec, {})
            for k, v in opts.items():
                bucket[k] = format_ini_value(v) if not isinstance(v, str) else v
    return sections


def write_models_ini(
    path: PathLike,
    *models: Any,
    extra: Optional[Mapping[str, Mapping[str, Any]]] = None,
    validate: bool = False,
) -> Path:
    """:func:`models_to_ini` then :func:`write_ini`.

    If *validate*, raise :class:`ValueError` when covered L0 sections contain
    unknown keys.
    """
    sections = models_to_ini(*models, extra=extra)
    if validate:
        bad = unknown_ini_keys(sections, covered_only=True)
        if bad:
            raise ValueError(f"unknown INI keys for covered sections: {bad}")
    return write_ini(path, sections)


_EXPLICIT_RGCONF_STATUS = frozenset(
    {"explicitlySet", "deprecatedAlias", "layeredOverride", "mutatedMidRun"}
)


def _require_rgconf():
    try:
        import rgconf
    except ImportError as exc:
        raise ImportError(
            "rgconf is required; install the eon-schema rgconf extra"
        ) from exc
    return rgconf


def _ini_source(path_or_text: PathLike) -> tuple[str, str]:
    """Return ``(text, path)`` for a config path or an INI document."""
    if isinstance(path_or_text, Path):
        path = path_or_text
        if path.is_dir():
            path = path / "config.ini"
        return path.read_text(encoding="utf-8"), str(path)
    text = os.fspath(path_or_text)
    if "\n" not in text and "\r" not in text:
        path = Path(text)
        if path.is_dir():
            path = path / "config.ini"
        if path.is_file():
            return path.read_text(encoding="utf-8"), str(path)
    return text, "<ini>"


def _primary_ini_alias(param: Mapping[str, Any]) -> tuple[str, str] | None:
    aliases = [
        alias
        for alias in param.get("aliases") or []
        if alias.get("format") == "ini" and alias.get("section") and alias.get("key")
    ]
    if not aliases:
        return None
    leaf = str(param.get("key", "")).rsplit(".", 1)[-1]
    for alias in aliases:
        if alias.get("key") == leaf:
            return str(alias["section"]), str(alias["key"])
    first = aliases[0]
    return str(first["section"]), str(first["key"])


def _primary_ini_by_key(catalog: Mapping[str, Any]) -> dict[str, tuple[str, str]]:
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
    """Split ``key = value`` or ``key: value`` on the first delimiter.

    The value may itself contain ``=`` or ``:``. None when the line is not
    an assignment.
    """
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
            pairs.setdefault((sec_cf, _norm_ws(key).casefold()), (section, key))
    return pairs, sections


def _project_ini_for_rgconf(
    text: str,
    catalog: Mapping[str, Any],
    *,
    drop_unknown: bool,
) -> str:
    """Rewrite INI spelling so rgconf 0.6.0's exact matcher can see it.

    Lookup ignores case and repeated whitespace. Emitted section and key
    spellings are the catalog's, and ``:`` is written as ``=``. A trailing
    comment on a section header is ignored. Values keep embedded ``=``
    signs. Lines that are not assignments stay in the section: dropping a
    continuation would truncate a value rgconf rejects.

    ``drop_unknown`` omits assignments the catalog does not list. The schema
    helpers leave it false so rgconf still reports unknown parameters.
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
        key, value = opt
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
    path_or_text: PathLike,
    *,
    profile: str = "eonLegacyIni",
    detailed: bool = False,
) -> Any:
    """Resolve an eOn INI document with ``rgconf``.

    ``path_or_text`` is a config path or the document text. ``detailed``
    selects the provenance envelope. Section and key spelling is matched
    case-insensitively and rewritten to the catalog form, and ``:`` is
    accepted as a delimiter. Unknown parameters are reported by rgconf;
    this helper does not drop them.
    """
    rgconf = _require_rgconf()
    text, path = _ini_source(path_or_text)
    text = _project_ini_for_rgconf(text, rgconf.catalog(), drop_unknown=False)
    if detailed:
        return rgconf.resolve_ini_detailed(profile, text, path)
    return rgconf.resolve_ini_fields(profile, text, path)


def hydrate_ini_with_rgconf(
    path_or_text: PathLike,
    *,
    profile: str = "eonLegacyIni",
) -> tuple[IniSections, IniSections]:
    """Return ``(hydrated_sections, explicit_overrides)`` from rgconf.

    Hydrated sections include profile defaults, mapped to each parameter's
    primary INI ``(section, key)``. Section and key spelling is canonicalized
    the same way as :func:`resolve_ini_with_rgconf` before resolution.
    Explicit overrides use the INI pair rgconf recorded in ``via`` when that
    pair is present, so a second alias such as ``unix_socket_path`` stays the
    key the catalog lists.
    """
    rgconf = _require_rgconf()
    text, path = _ini_source(path_or_text)
    text = _project_ini_for_rgconf(text, rgconf.catalog(), drop_unknown=False)
    detailed = rgconf.resolve_ini_detailed(profile, text, path)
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
    "INI_FIELD_ALIASES",
    "MODEL_INI_SECTION",
    "IniSections",
    "allowed_keys",
    "defaults_from_catalog",
    "format_ini_value",
    "hydrate_ini",
    "hydrate_ini_with_rgconf",
    "model_to_ini_section",
    "models_to_ini",
    "read_ini",
    "resolve_ini_with_rgconf",
    "unknown_ini_keys",
    "write_ini",
    "write_models_ini",
]
