"""Compare model defaults with the defaults in ``eon/config.yaml``.

The two tables below list the differences that are intended. A difference
that is in neither table fails this test. A row that no longer differs fails
it too, so the tables stay complete.
Numbers and numeric strings compare as the same value. A field whose
only default is a factory has no fixed value.
"""

from __future__ import annotations

import math
from pathlib import Path

import yaml
from pydantic.fields import PydanticUndefined

from eon_schema.config.jsonschema import ini_key, section_models

REPO = Path(__file__).resolve().parents[3]
SERVER = REPO / "eon" / "config.yaml"

# The class section title and the heading the server file uses.
SECTION_ALIASES = {"AMSEnv": "AMS_ENV"}

# (section, key, reason). Key "*" is the whole section.
DECISIONS: tuple[tuple[str, str, str], ...] = (
    (
        "Main",
        "random_seed",
        "The class default is a factory, so a default instance has no fixed "
        "seed, and the published JSON schema has no default for this key. "
        "The server file and the client use -1, which selects the current time.",
    ),
    (
        "Process Search",
        "minimization_offset",
        "The class leaves this empty so a full Config copies "
        "OptimizerConfig.max_move (0.2). The server file states 0.2. "
        "A fixed 0.2 would stop following a different max_move. "
        "The client resolves the same empty value to max_move.",
    ),
    (
        "Saddle Search",
        "molecule_list",
        "The class stores the string \"[]\", which the server passes to "
        "ast.literal_eval. The server file kinds the option as a string "
        "and writes an empty YAML list.",
    ),
    (
        "Dimer",
        "opt_method",
        "The class and the client use cg. The server file uses sd. "
        "The JSON schema test and the pyeonclient dimer test lock cg.",
    ),
    (
        "Nudged Elastic Band",
        "ci_after",
        "The class and the client use infinity. The server file uses "
        "100000000 and says that stands for infinity. The JSON schema "
        "locks the spelling inf.",
    ),
    (
        "Paths",
        "jobs_out",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "jobs_in",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "incomplete",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "states",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "results",
        "The class keeps the main_directory default './'. The server file "
        "interpolates %(main_directory)s. The directory is the same and the "
        "spelling differs.",
    ),
    (
        "Paths",
        "potential_files",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "bh_minima",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "kdb_scratch",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "kdb",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "superbasins",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "superbasin_recycling",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Paths",
        "scratch",
        "The class joins main_directory with pathlib, which drops a leading "
        "'./'. The server file interpolates %(main_directory)s. The directory "
        "is the same and the spelling differs.",
    ),
    (
        "Metatomic",
        "uncertainty_threshold",
        "The class and the client use -1. The server file's Metatomic "
        "value is 0.1. The same file's RgpotPot value is -1.0, which matches "
        "the other client field.",
    ),
    (
        "Hessian",
        "fd_scheme",
        "The class defaults to None so an unset value is omitted from generated "
        "INI files (locked by test_hessian_fd_scheme_is_written_only_when_set). "
        "The server file and the client represent the same unset state as the "
        "empty string, which resolves to central for instanton/lineb and "
        "one_sided for other jobs.",
    ),
    (
        "LBFGS",
        "lbfgs_memory",
        "The class, the client, and OPTIMIZER_LBFGS_MEMORY use 20. "
        "The server file uses 25.",
    ),
    (
        "Refine",
        "*",
        "The server file has no Refine section. The allowlist test expects "
        "that absence.",
    ),
    (
        "CG",
        "*",
        "The server file has no CG section.",
    ),
    (
        "FIRE",
        "*",
        "The server file has no FIRE section.",
    ),
    (
        "QuickMin",
        "*",
        "The server file has no QuickMin section.",
    ),
    (
        "SD",
        "*",
        "The server file has no SD section.",
    ),
    (
        "AMSEnv",
        "*",
        "The class section title is AMSEnv. The server file and the client "
        "read AMS_ENV. The field defaults match under that heading. "
        "Renaming the published section would change the generated schema.",
    ),
)


# Options that the server file does not list, so the server does not accept them.
MISSING_KEYS: tuple[tuple[str, str], ...] = (
    ("Potential", "potentials_path"),
    ("Dimer", "max_iterations"),
    ("Nudged Elastic Band", "neb_max_iterations"),
    ("Nudged Elastic Band", "neb_climbing_image_converged_only"),
    ("Nudged Elastic Band", "neb_climbing_image_band_slack"),
    ("Nudged Elastic Band", "neb_doubly_nudged"),
    ("Nudged Elastic Band", "neb_doubly_nudged_switching"),
    ("Nudged Elastic Band", "neb_elastic_band"),
    ("Nudged Elastic Band", "geometric_spring"),
    ("Nudged Elastic Band", "band_precon"),
    ("Nudged Elastic Band", "band_precon_mu"),
    ("Nudged Elastic Band", "band_stepper"),
    ("Hyperdynamics", "bb_boost_atom_list"),
    ("XTBPot", "uhf"),
    ("XTBPot", "charge"),
    ("ASE_NWCHEM", "basis"),
    ("ASE_NWCHEM", "memory"),
    ("LBFGS", "lbfgs_max_inverse_curvature"),
    ("LBFGS", "lbfgs_angle_reset"),
    ("LBFGS", "lbfgs_distance_reset"),
    ("LBFGS", "lbfgs_curvature"),
    ("LBFGS", "lbfgs_project_rigid"),
    ("LBFGS", "lbfgs_secant"),
    ("LBFGS", "lbfgs_precon"),
    ("LBFGS", "lbfgs_step"),
    ("LBFGS", "lbfgs_h0"),
    ("LBFGS", "lbfgs_accept"),
    ("LBFGS", "lbfgs_extra_updates"),
    ("LBFGS", "lbfgs_cautious_eps"),
    ("LBFGS", "lbfgs_cautious_alpha"),
    ("LBFGS", "lbfgs_precon_A"),
    ("LBFGS", "lbfgs_precon_mu"),
    ("LBFGS", "lbfgs_precon_rcut"),
)


def _as_number(value):
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return None
    return None


def _same(left, right) -> bool:
    if isinstance(left, bool) or isinstance(right, bool):
        return left is right
    left_n = _as_number(left)
    right_n = _as_number(right)
    if left_n is not None and right_n is not None:
        if math.isnan(left_n) or math.isnan(right_n):
            return False
        if math.isinf(left_n) or math.isinf(right_n):
            return (
                math.isinf(left_n)
                and math.isinf(right_n)
                and (left_n > 0) == (right_n > 0)
            )
        return left_n == right_n
    return left == right


def _observed(document: dict) -> set[tuple[str, str]]:
    found: set[tuple[str, str]] = set()
    for _cls_name, section, model in section_models():
        heading = section if section in document else SECTION_ALIASES.get(section)
        if heading is None:
            found.add((section, "*"))
            continue
        if heading != section:
            found.add((section, "*"))
        options = (document[heading] or {}).get("options") or {}
        instance = model()
        for name, field in model.model_fields.items():
            key = ini_key(section, name, field)
            factory = (
                field.default_factory is not None
                and field.default is PydanticUndefined
            )
            if key not in options:
                found.add((section, key))
                continue
            yaml_default = options[key].get("default")
            if factory:
                found.add((section, key))
                continue
            if not _same(getattr(instance, name), yaml_default):
                found.add((section, key))
    return found


def _expected() -> set[tuple[str, str]]:
    rows = {(section, key) for section, key, _reason in DECISIONS}
    rows.update(MISSING_KEYS)
    return rows


def test_model_defaults_match_the_server_file_or_a_decision():
    document = yaml.safe_load(SERVER.read_text(encoding="utf-8"))
    observed = _observed(document)
    expected = _expected()
    missing_reasons = sorted(observed - expected)
    stale_rows = sorted(expected - observed)
    assert missing_reasons == [], missing_reasons
    assert stale_rows == [], stale_rows
    # Every row of the first table carries a reason and occurs once.
    assert all(reason.strip() for _section, _key, reason in DECISIONS)
    assert len({(section, key) for section, key, _reason in DECISIONS}) == len(
        DECISIONS
    )
