"""Job request/result L0 schema and results.dat adapters.

Authoring home: monorepo ``schema/eon_job_result.capnp``.
This package vendors a copy for PyPI installs.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Mapping, Optional

from .trajectory import (
    TrajectoryManifestError,
    geometry_digest,
    landfold_consume,
    landfold_embedding_inputs,
    landfold_fes_inputs,
    potential_digest,
    rgpot_identity,
    trajectory_manifest,
    trajectory_manifest_dumps,
    trajectory_manifest_loads,
)

_PKG = Path(__file__).resolve().parent
_VEND_CAPNP = _PKG / "eon_job_result.capnp"
_MONO_CAPNP = Path(__file__).resolve().parents[5] / "schema" / "eon_job_result.capnp"


def job_result_capnp_path() -> Path:
    """Path to JobResult Cap'n Proto schema (vendored, else monorepo)."""
    if _VEND_CAPNP.is_file():
        return _VEND_CAPNP
    if _MONO_CAPNP.is_file():
        return _MONO_CAPNP
    raise FileNotFoundError("eon_job_result.capnp not found (package or monorepo)")


# Keys of text values. A commit hash of digits only, or of digits around one
# "e", reads as a number, so the values under these keys are not converted.
_RESULTS_DAT_TEXT = frozenset(
    {
        "termination_reason_text",
        "job_type",
        "potential_type",
        "optimizer",
        "opt_backend",
        "xtsci_method",
        "eindir_abi",
        "optimizer_backend",
        "optimizer_provenance_schema",
        "compatibility_schema",
        "compatibility_engine_protocol_family",
        "compatibility_readcon_min_version",
        "compatibility_eon_schema_min_version",
        "compatibility_rgpycrumbs_min_version",
        "compatibility_chemparseplot_min_version",
        "engine_id",
        "engine_version",
        "engine_build_identity",
        "rgpot_schema",
        "rgpot_name",
        "rgpot_backend",
        "rgpot_version",
        "rgpot_engine_version",
    }
)


def _number_or_text(raw: str) -> Any:
    for number in (int, float):
        try:
            return number(raw)
        except ValueError:
            pass
    return raw


def results_dat_to_dict(text: str) -> Dict[str, Any]:
    """Parse ``results.dat`` lines, ``<value> <key>``, into a dict.

    The key is the last word of a line and the value is everything before it:
    a status text such as ``Barrier too high`` has several words. A value that
    reads as a number becomes ``int`` or ``float``, unless its key holds text.
    """
    results: Dict[str, Any] = {}
    for line in text.splitlines():
        parts = line.rsplit(None, 1)
        if len(parts) < 2:
            continue
        raw, key = parts[0].strip(), parts[1]
        results[key] = raw if key in _RESULTS_DAT_TEXT else _number_or_text(raw)
    return results


def dict_to_results_dat(data: Mapping[str, Any]) -> str:
    """Serialize a dict to classic ``results.dat`` text (legacy adapter)."""
    lines = []
    for key, val in data.items():
        if isinstance(val, float):
            lines.append(f"{val:.12e} {key}")
        else:
            lines.append(f"{val} {key}")
    return "\n".join(lines) + ("\n" if lines else "")


# The parts of ``ForceCalls``. ``results.dat`` calls them ``force_calls_<part>``.
_FORCE_CALL_PARTS = (
    "minimization",
    "saddle",
    "prefactors",
    "neb",
    "dephase",
    "dynamics",
    "refine",
    "sampling",
)


def job_result_legacy_dict(data: Mapping[str, Any]) -> Dict[str, Any]:
    """Historical results.dat keys for a JobResult mapping.

    Geometries (ConFrame / Geometry) are not serialized. Cluster and HPC
    adapters call :func:`job_result_to_results_dat`; in-process callers use
    this dict and never build a ``results.dat`` buffer.
    """
    fc = data.get("force_calls") or {}
    if not isinstance(fc, Mapping):
        fc = {}
    out: Dict[str, Any] = {}

    def put(src: str, dest: str) -> None:
        if src in data and data[src] is not None:
            out[dest] = data[src]

    put("status_code", "termination_reason")
    put("status_text", "termination_reason_text")
    put("job_type", "job_type")
    put("potential_type", "potential_type")
    if data.get("random_seed", -1) not in (None, -1):
        out["random_seed"] = data["random_seed"]
    if "total" in fc:
        out["total_force_calls"] = fc["total"]
    elif "force_calls" in data and not isinstance(data["force_calls"], Mapping):
        out["total_force_calls"] = data["force_calls"]
    for part in _FORCE_CALL_PARTS:
        if part in fc:
            out[f"force_calls_{part}"] = fc[part]
    for src, dest in (
        ("potential_energy", "potential_energy"),
        ("potential_energy_saddle", "potential_energy_saddle"),
        ("potential_energy_reactant", "potential_energy_reactant"),
        ("potential_energy_product", "potential_energy_product"),
        ("barrier_reactant_to_product", "barrier_reactant_to_product"),
        ("barrier_product_to_reactant", "barrier_product_to_reactant"),
        ("prefactor_reactant_to_product", "prefactor_reactant_to_product"),
        ("prefactor_product_to_reactant", "prefactor_product_to_reactant"),
        ("displacement_saddle_distance", "displacement_saddle_distance"),
        ("wall_time_seconds", "time_seconds"),
        ("user_time_seconds", "user_time"),
        ("system_time_seconds", "system_time"),
    ):
        if src in data and data[src] is not None:
            out[dest] = data[src]
    if data.get("has_dynamics"):
        put("simulation_time", "simulation_time")
        put("md_temperature", "md_temperature")
    extras = data.get("extras") or []
    if isinstance(extras, Mapping):
        for key, val in extras.items():
            out[str(key)] = val
    else:
        for item in extras:
            if isinstance(item, Mapping) and "key" in item:
                out[str(item["key"])] = item.get("value")
    return out


def job_result_to_results_dat(data: Mapping[str, Any]) -> str:
    """Serialize a JobResult to classic ``results.dat`` text.

    For cluster and HPC adapters only. The in-process path keeps the
    JobResult object and does not call this.
    """
    return dict_to_results_dat(job_result_legacy_dict(data))





_ENGINE_STAMP_FIELDS = (
    "compatibility_schema",
    "engine_id",
    "compatibility_engine_protocol_family",
    "compatibility_engine_protocol_major",
    "compatibility_engine_protocol_minor",
    "compatibility_engine_abi_major",
    "compatibility_engine_abi_minor",
    "compatibility_engine_layout_revision",
    "engine_build_identity",
)


def _engine_compatibility(d: Mapping[str, Any]) -> Optional[Dict[str, Any]]:
    """Strict eon.compatibility.v1 object. Unknown schemas stay un-upgraded."""
    if d.get("compatibility_schema") != "eon.compatibility.v1":
        return None
    if any(key not in d for key in _ENGINE_STAMP_FIELDS):
        return None
    stamp: Dict[str, Any] = {
        "schema": d["compatibility_schema"],
        "engineId": d["engine_id"],
        "protocolFamily": d["compatibility_engine_protocol_family"],
        "protocolMajor": d["compatibility_engine_protocol_major"],
        "protocolMinor": d["compatibility_engine_protocol_minor"],
        "abiMajor": d["compatibility_engine_abi_major"],
        "abiMinor": d["compatibility_engine_abi_minor"],
        "layoutRevision": d["compatibility_engine_layout_revision"],
        "buildIdentity": d["engine_build_identity"],
    }
    for source, target in (
        ("compatibility_readcon_spec_version", "readconSpecVersion"),
        ("compatibility_readcon_min_version", "readconMinVersion"),
        ("compatibility_eon_schema_min_version", "eonSchemaMinVersion"),
        ("compatibility_rgpycrumbs_min_version", "rgpycrumbsMinVersion"),
        ("compatibility_chemparseplot_min_version", "chemparseplotMinVersion"),
        ("rgpot_name", "rgpotName"),
        ("rgpot_version", "rgpotVersion"),
    ):
        if source in d:
            stamp[target] = d[source]
    return stamp


def _eindir_from_results(d: Mapping[str, Any]) -> Optional[Dict[str, Any]]:
    if "optimizer_eindir_abi_major" not in d:
        return None
    return {
        "abi_major": d.get("optimizer_eindir_abi_major", 0),
        "abi_minor": d.get("optimizer_eindir_abi_minor", 0),
        "objective_layout": d.get("optimizer_eindir_objective_layout", 0),
        "objective_size": d.get("optimizer_eindir_objective_size", 0),
        "objective_align": d.get("optimizer_eindir_objective_align", 0),
        "dlpack_major": d.get("optimizer_eindir_dlpack_major", 0),
        "dlpack_minor": d.get("optimizer_eindir_dlpack_minor", 0),
        "features": d.get("optimizer_eindir_features", 0),
    }


def _provenance_from_results(d: Mapping[str, Any]) -> Dict[str, Any]:
    eindir = _eindir_from_results(d)
    optimizer: Dict[str, Any] = {
        "schema": d.get("optimizer_provenance_schema", ""),
        "backend": d.get("optimizer_backend", ""),
        "xts_abi": {
            "major": d.get("optimizer_xts_abi_major", 0),
            "minor": d.get("optimizer_xts_abi_minor", 0),
            "layout": d.get("optimizer_xts_abi_layout", 0),
        },
        "has_eindir": eindir is not None,
    }
    if eindir is not None:
        optimizer["eindir"] = eindir
    rgpot = {
        "schema": d.get("rgpot_schema", ""),
        "name": d.get("rgpot_name", d.get("potential_type", "")),
        "version": d.get("rgpot_version", ""),
    }
    if d.get("rgpot_backend"):
        rgpot["backend"] = d["rgpot_backend"]
    if d.get("rgpot_engine_version"):
        rgpot["engine_version"] = d["rgpot_engine_version"]
    compatibility: Dict[str, Any] = {
        "schema": d.get("compatibility_schema", ""),
        "readcon": {
            "spec_version": d.get("compatibility_readcon_spec_version", 0),
            "min_version": d.get("compatibility_readcon_min_version", ""),
        },
        "eon_schema": {"min_version": d.get("compatibility_eon_schema_min_version", "")},
        "rgpycrumbs": {"min_version": d.get("compatibility_rgpycrumbs_min_version", "")},
        "chemparseplot": {
            "min_version": d.get("compatibility_chemparseplot_min_version", "")
        },
        "engine": {
            "id": d.get("engine_id", d.get("potential_type", "")),
            "version": d.get("engine_version"),
            "build_identity": d.get("engine_build_identity"),
        },
        "rgpot": {"name": rgpot["name"], "version": rgpot["version"]},
    }
    stamp = _engine_compatibility(d)
    if stamp is not None:
        compatibility["engine_compatibility"] = stamp
    return {"optimizer": optimizer, "compatibility": compatibility, "rgpot": rgpot}


def job_result_scalars_from_results_dat(text: str) -> Dict[str, Any]:
    """Map results.dat keys into JobResult-oriented scalar names.

    Geometries are not present in results.dat; load .con separately into
    Geometry / ConFrame.
    """
    d = results_dat_to_dict(text)
    out: Dict[str, Any] = {
        "status_code": d.get("termination_reason", 0),
        "status_text": d.get("termination_reason_text", ""),
        "job_type": d.get("job_type", ""),
        "potential_type": d.get("potential_type", ""),
        "random_seed": d.get("random_seed", -1),
        "potential_energy": d.get("potential_energy", d.get("Energy", 0.0)),
        "potential_energy_saddle": d.get("potential_energy_saddle", 0.0),
        "potential_energy_reactant": d.get("potential_energy_reactant", 0.0),
        "potential_energy_product": d.get("potential_energy_product", 0.0),
        "barrier_reactant_to_product": d.get("barrier_reactant_to_product", 0.0),
        "barrier_product_to_reactant": d.get("barrier_product_to_reactant", 0.0),
        "prefactor_reactant_to_product": d.get("prefactor_reactant_to_product", 0.0),
        "prefactor_product_to_reactant": d.get("prefactor_product_to_reactant", 0.0),
        "displacement_saddle_distance": d.get("displacement_saddle_distance", 0.0),
        "force_calls": {
            "total": d.get("total_force_calls", d.get("force_calls", 0)),
            **{part: d.get(f"force_calls_{part}", 0) for part in _FORCE_CALL_PARTS},
        },
        "wall_time_seconds": d.get("time_seconds", 0.0),
        "user_time_seconds": d.get("user_time", 0.0),
        "system_time_seconds": d.get("system_time", 0.0),
    }
    # The replica dynamics jobs of the client write this key.
    if "force_calls_minimize" in d:
        out["force_calls"]["minimization"] = d["force_calls_minimize"]
    if "simulation_time" in d:
        out["simulation_time"] = d["simulation_time"]
        out["md_temperature"] = d.get("md_temperature", 0.0)
        out["has_dynamics"] = True
    out.update(_provenance_from_results(d))
    return out


_SNAKE_TO_WIRE = {
    "job_id": "jobId",
    "job_type": "jobType",
    "status_code": "statusCode",
    "status_text": "statusText",
    "potential_type": "potentialType",
    "random_seed": "randomSeed",
    "potential_energy": "potentialEnergy",
    "potential_energy_saddle": "potentialEnergySaddle",
    "potential_energy_reactant": "potentialEnergyReactant",
    "potential_energy_product": "potentialEnergyProduct",
    "barrier_reactant_to_product": "barrierReactantToProduct",
    "barrier_product_to_reactant": "barrierProductToReactant",
    "prefactor_reactant_to_product": "prefactorReactantToProduct",
    "prefactor_product_to_reactant": "prefactorProductToReactant",
    "displacement_saddle_distance": "displacementSaddleDistance",
    "simulation_time": "simulationTime",
    "md_temperature": "mdTemperature",
    "has_dynamics": "hasDynamics",
    "wall_time_seconds": "wallTimeSeconds",
    "user_time_seconds": "userTimeSeconds",
    "system_time_seconds": "systemTimeSeconds",
    "client_version": "clientVersion",
    "landfold_artifacts": "landfoldArtifacts",
}
_ENGINE_SNAKE_TO_WIRE = {
    "engine_id": "engineId",
    "protocol_family": "protocolFamily",
    "protocol_major": "protocolMajor",
    "protocol_minor": "protocolMinor",
    "abi_major": "abiMajor",
    "abi_minor": "abiMinor",
    "layout_revision": "layoutRevision",
    "build_identity": "buildIdentity",
    "readcon_spec_version": "readconSpecVersion",
    "readcon_min_version": "readconMinVersion",
    "eon_schema_min_version": "eonSchemaMinVersion",
    "rgpycrumbs_min_version": "rgpycrumbsMinVersion",
    "chemparseplot_min_version": "chemparseplotMinVersion",
    "rgpot_name": "rgpotName",
    "rgpot_version": "rgpotVersion",
}
_ENGINE_WIRE_TO_SNAKE = {v: k for k, v in _ENGINE_SNAKE_TO_WIRE.items()}
_ARTIFACT_SNAKE_TO_WIRE = {
    "source_run_id": "sourceRunId",
    "input_digest": "inputDigest",
    "engine_compatibility": "engineCompatibility",
}
_ARTIFACT_WIRE_TO_SNAKE = {v: k for k, v in _ARTIFACT_SNAKE_TO_WIRE.items()}
_WIRE_TO_SNAKE = {v: k for k, v in _SNAKE_TO_WIRE.items()}


def _engine_to_wire(data: Mapping[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key, val in data.items():
        out[_ENGINE_SNAKE_TO_WIRE.get(key, key)] = val
    return out


def _engine_from_wire(data: Mapping[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key, val in data.items():
        out[_ENGINE_WIRE_TO_SNAKE.get(key, key)] = val
    return out


def _artifact_to_wire(data: Mapping[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key, val in data.items():
        dest = _ARTIFACT_SNAKE_TO_WIRE.get(key, key)
        if dest == "engineCompatibility" and isinstance(val, Mapping):
            out[dest] = _engine_to_wire(val)
        else:
            out[dest] = val
    return out


def _artifact_from_wire(data: Mapping[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key, val in data.items():
        dest = _ARTIFACT_WIRE_TO_SNAKE.get(key, key)
        if dest == "engine_compatibility" and isinstance(val, Mapping):
            out[dest] = _engine_from_wire(val)
        else:
            out[dest] = val
    return out


def _landfold_artifacts_to_wire(val: Any) -> list:
    if not isinstance(val, (list, tuple)):
        return []
    return [_artifact_to_wire(item) if isinstance(item, Mapping) else item for item in val]


def _landfold_artifacts_from_wire(val: Any) -> list:
    if not isinstance(val, list):
        return []
    return [_artifact_from_wire(item) if isinstance(item, Mapping) else item for item in val]


def job_result_to_wire(data: Mapping[str, Any]) -> Dict[str, Any]:
    """CamelCase dict matching JobResult field names."""
    wire: Dict[str, Any] = {}
    for key, val in data.items():
        if key == "force_calls":
            calls = val if isinstance(val, Mapping) else {"total": val or 0}
            wire["forceCalls"] = {
                part: int(calls.get(part, 0)) for part in ("total", *_FORCE_CALL_PARTS)
            }
            continue
        if key == "extras" and isinstance(val, Mapping):
            wire["extras"] = [{"key": str(name), "value": num} for name, num in val.items()]
            continue
        if key in ("landfold_artifacts", "landfoldArtifacts"):
            wire["landfoldArtifacts"] = _landfold_artifacts_to_wire(val)
            continue
        if key == "optimizer" and isinstance(val, Mapping):
            xts = val.get("xts_abi") or {}
            eindir = val.get("eindir") or {}
            wire["optimizer"] = {
                "schema": val.get("schema", ""),
                "backend": val.get("backend", ""),
                "xtsAbiMajor": int(xts.get("major", 0)),
                "xtsAbiMinor": int(xts.get("minor", 0)),
                "xtsAbiLayout": int(xts.get("layout", 0)),
                "hasEindir": bool(val.get("has_eindir", False)),
                "eindir": {
                    "abiMajor": int(eindir.get("abi_major", 0)),
                    "abiMinor": int(eindir.get("abi_minor", 0)),
                    "objectiveLayout": int(eindir.get("objective_layout", 0)),
                    "objectiveSize": int(eindir.get("objective_size", 0)),
                    "objectiveAlign": int(eindir.get("objective_align", 0)),
                    "dlpackMajor": int(eindir.get("dlpack_major", 0)),
                    "dlpackMinor": int(eindir.get("dlpack_minor", 0)),
                    "features": int(eindir.get("features", 0)),
                },
            }
            continue
        if key == "rgpot" and isinstance(val, Mapping):
            wire["rgpot"] = {
                "schema": val.get("schema", ""),
                "name": val.get("name", ""),
                "version": val.get("version", ""),
            }
            if val.get("backend"):
                wire["rgpot"]["backend"] = val["backend"]
            if val.get("engine_version"):
                wire["rgpot"]["engineVersion"] = val["engine_version"]
            continue
        if key == "compatibility" and isinstance(val, Mapping):
            stamp = val.get("engine_compatibility")
            if isinstance(stamp, Mapping):
                wire["compatibility"] = dict(stamp)
            continue
        dest = _SNAKE_TO_WIRE.get(key, key)
        wire[dest] = val
    return wire


def job_result_from_wire(data: Mapping[str, Any]) -> Dict[str, Any]:
    """Snake_case dict matching job_result_scalars_from_results_dat."""
    out: Dict[str, Any] = {}
    for key, val in data.items():
        if key == "forceCalls" and isinstance(val, Mapping):
            out["force_calls"] = {
                part: int(val.get(part, 0)) for part in ("total", *_FORCE_CALL_PARTS)
            }
            continue
        if key == "landfoldArtifacts":
            out["landfold_artifacts"] = _landfold_artifacts_from_wire(val)
            continue
        if key == "optimizer" and isinstance(val, Mapping):
            eindir = val.get("eindir") or {}
            opt = {
                "schema": val.get("schema", ""),
                "backend": val.get("backend", ""),
                "xts_abi": {
                    "major": int(val.get("xtsAbiMajor", 0)),
                    "minor": int(val.get("xtsAbiMinor", 0)),
                    "layout": int(val.get("xtsAbiLayout", 0)),
                },
                "has_eindir": bool(val.get("hasEindir", False)),
            }
            if opt["has_eindir"]:
                opt["eindir"] = {
                    "abi_major": int(eindir.get("abiMajor", 0)),
                    "abi_minor": int(eindir.get("abiMinor", 0)),
                    "objective_layout": int(eindir.get("objectiveLayout", 0)),
                    "objective_size": int(eindir.get("objectiveSize", 0)),
                    "objective_align": int(eindir.get("objectiveAlign", 0)),
                    "dlpack_major": int(eindir.get("dlpackMajor", 0)),
                    "dlpack_minor": int(eindir.get("dlpackMinor", 0)),
                    "features": int(eindir.get("features", 0)),
                }
            out["optimizer"] = opt
            continue
        if key == "rgpot" and isinstance(val, Mapping):
            out["rgpot"] = {
                "schema": val.get("schema", ""),
                "name": val.get("name", ""),
                "version": val.get("version", ""),
            }
            if val.get("backend"):
                out["rgpot"]["backend"] = val["backend"]
            if val.get("engineVersion"):
                out["rgpot"]["engine_version"] = val["engineVersion"]
            continue
        if key == "compatibility" and isinstance(val, Mapping):
            out["compatibility"] = {"engine_compatibility": dict(val)}
            continue
        dest = _WIRE_TO_SNAKE.get(key, key)
        out[dest] = val
    return out


def _json_default(val: Any) -> Any:
    """Python numbers of a NumPy scalar or array."""
    if hasattr(val, "tolist"):
        return val.tolist()
    raise ValueError(f"JobResult cannot hold {val!r:.80}")


def _pack(node: Any, data: Mapping[str, Any], where: str = "JobResult") -> None:
    """Fill a Cap'n Proto builder from a mapping with the names of its schema.

    A name the schema does not have is left out. A value its field cannot hold
    raises ``ValueError`` with the path of the field.
    """
    fields = node.schema.fields
    for name, val in data.items():
        if name not in fields or val is None:
            continue
        path = f"{where}.{name}"
        if isinstance(val, Mapping):
            _pack(node.init(name), val, path)
        elif (
            isinstance(val, (list, tuple))
            and val
            and all(isinstance(item, Mapping) for item in val)
        ):
            items = node.init(name, len(val))
            for index, item in enumerate(val):
                _pack(items[index], item, f"{path}[{index}]")
        else:
            try:
                setattr(node, name, val.tolist() if hasattr(val, "tolist") else val)
            except Exception as exc:
                raise ValueError(f"{path} cannot hold {val!r:.80}") from exc


def _job_result_struct(capnp: Any) -> Any:
    """The ``JobResult`` struct as pycapnp loads it from the schema file."""
    include = Path(capnp.__file__).resolve().parent.parent
    return capnp.load(str(job_result_capnp_path()), imports=[str(include)]).JobResult


def job_result_dumps(data: Mapping[str, Any]) -> bytes:
    """Encode a JobResult dict. Uses pycapnp when installed, else JSON.

    The packed form holds the fields of the schema and leaves out every other
    name. Both forms raise ``ValueError`` for a value they cannot hold.
    """
    wire = job_result_to_wire(data)
    try:
        import capnp  # type: ignore
    except ImportError:
        import json

        text = json.dumps(wire, separators=(",", ":"), default=_json_default)
        return text.encode("utf-8")
    msg = _job_result_struct(capnp).new_message()
    _pack(msg, wire)
    return msg.to_bytes_packed()


def job_result_loads(blob: bytes) -> Dict[str, Any]:
    """Decode bytes from job_result_dumps."""
    if blob[:1] == b"{":
        import json

        return job_result_from_wire(json.loads(blob.decode("utf-8")))
    try:
        import capnp  # type: ignore
    except ImportError as exc:
        raise ValueError("packed JobResult needs pycapnp") from exc
    msg = _job_result_struct(capnp).from_bytes_packed(blob)
    return job_result_from_wire(msg.to_dict())


__all__ = [
    "job_result_capnp_path",
    "results_dat_to_dict",
    "dict_to_results_dat",
    "job_result_legacy_dict",
    "job_result_to_results_dat",
    "job_result_scalars_from_results_dat",
    "job_result_to_wire",
    "job_result_from_wire",
    "job_result_dumps",
    "job_result_loads",
    "TrajectoryManifestError",
    "geometry_digest",
    "rgpot_identity",
    "potential_digest",
    "trajectory_manifest",
    "trajectory_manifest_dumps",
    "trajectory_manifest_loads",
    "landfold_embedding_inputs",
    "landfold_fes_inputs",
    "landfold_consume",
]
