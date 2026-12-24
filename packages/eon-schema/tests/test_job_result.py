import math
import re
import sys

import pytest

from eon_schema.jobs import (
    dict_to_results_dat,
    job_result_capnp_path,
    job_result_dumps,
    job_result_from_wire,
    job_result_legacy_dict,
    job_result_loads,
    job_result_scalars_from_results_dat,
    job_result_to_wire,
    results_dat_to_dict,
)


def test_job_result_capnp_exists():
    path = job_result_capnp_path()
    assert path.is_file()
    text = path.read_text(encoding="utf-8")
    assert "struct JobResult" in text
    assert "struct Geometry" in text
    assert "struct JobRequest" in text
    assert "positions" in text
    assert "statusCode" in text
    assert "enum TerminationCode" in text
    assert "dimerRestoredBest @21" in text
    assert "termination @30" in text
    assert "body :union" in text
    assert "struct MinimizationBody" in text
    assert "struct NEBBody" in text
    assert "struct ProcessSearchBody" in text
    assert "struct EngineCompatibility" in text
    assert "struct LandfoldArtifact" in text
    assert "landfoldArtifacts @35 :List(LandfoldArtifact);" in text
    # Body union already owns @31-@34; the artifact list is append-only.
    assert "unset @31" in text
    assert "forces @8 :List(Float64);" in text
    assert "atomId @9 :List(UInt64);" in text
    assert "fixedAxes @10 :List(UInt8);" in text
    assert "struct OptimizerProvenance" in text
    assert "optimizer @36 :OptimizerProvenance;" in text
    assert "struct EindirAbi" in text
    assert "rgpot @38 :RgpotIdentity;" in text


def test_results_dat_roundtrip_scalars():
    sample = (
        "0 termination_reason\n"
        "good termination_reason_text\n"
        "process_search job_type\n"
        "lj potential_type\n"
        "42 total_force_calls\n"
        "1.234567890123e+00 potential_energy_saddle\n"
        "1.000000000000e+00 potential_energy_reactant\n"
        "1.100000000000e+00 potential_energy_product\n"
        "2.345678901234e-01 barrier_reactant_to_product\n"
    )
    d = results_dat_to_dict(sample)
    assert d["termination_reason"] == 0
    assert d["job_type"] == "process_search"
    assert abs(d["potential_energy_saddle"] - 1.234567890123) < 1e-12
    mapped = job_result_scalars_from_results_dat(sample)
    assert mapped["status_code"] == 0
    assert mapped["force_calls"]["total"] == 42
    assert abs(mapped["barrier_reactant_to_product"] - 0.2345678901234) < 1e-10
    # round-trip text
    again = dict_to_results_dat(
        {
            "termination_reason": 0,
            "termination_reason_text": "good",
            "total_force_calls": 42,
        }
    )
    assert "0 termination_reason" in again
    assert "42 total_force_calls" in again


@pytest.mark.parametrize(
    "text", ["Success", "Barrier too high", "Nonnegative initial mode, aborting"]
)
def test_status_text_keeps_all_its_words(text):
    sample = (
        "3 termination_reason\n"
        f"{text} termination_reason_text\n"
        "7 total_force_calls\n"
    )
    assert results_dat_to_dict(sample) == {
        "termination_reason": 3,
        "termination_reason_text": text,
        "total_force_calls": 7,
    }
    assert job_result_scalars_from_results_dat(sample)["status_text"] == text


@pytest.mark.parametrize("commit", ["12345678", "1234e567", "abc123de"])
def test_build_identity_stays_text(commit):
    assert results_dat_to_dict(f"{commit} engine_build_identity\n") == {
        "engine_build_identity": commit
    }


def test_values_that_are_not_finite_are_floats():
    parsed = results_dat_to_dict("nan prefactor\n-inf barrier\n")
    assert math.isnan(parsed["prefactor"])
    assert parsed["barrier"] == -math.inf


def test_job_result_wire_roundtrip():
    src = {
        "job_type": "minimization",
        "status_code": 0,
        "status_text": "good",
        "potential_energy": 1.25,
        "force_calls": {"total": 7, "minimization": 7},
    }
    wire = job_result_to_wire(src)
    assert wire["jobType"] == "minimization"
    assert wire["statusCode"] == 0
    assert wire["forceCalls"]["total"] == 7
    back = job_result_from_wire(wire)
    assert back["job_type"] == "minimization"
    assert back["status_code"] == 0
    assert back["force_calls"]["total"] == 7
    blob = job_result_dumps(src)
    again = job_result_loads(blob)
    assert again["job_type"] == "minimization"
    assert again["force_calls"]["total"] == 7


def test_landfold_artifact_roundtrip():
    src = {
        "job_type": "minimization",
        "status_code": 0,
        "landfold_artifacts": [
            {
                "schema": "landfold.analysis.v1",
                "source_run_id": "run-7",
                "input_digest": "sha256:abc",
                "engine_compatibility": {
                    "schema": "eon.compatibility.v1",
                    "engine_id": "eon",
                    "protocol_family": "eindir",
                    "protocol_major": 1,
                    "protocol_minor": 2,
                    "abi_major": 3,
                    "abi_minor": 4,
                    "layout_revision": 9,
                    "build_identity": "eon-schema",
                },
            }
        ],
    }
    wire = job_result_to_wire(src)
    assert wire["landfoldArtifacts"][0]["sourceRunId"] == "run-7"
    assert wire["landfoldArtifacts"][0]["engineCompatibility"]["engineId"] == "eon"
    back = job_result_from_wire(wire)
    assert back["landfold_artifacts"] == src["landfold_artifacts"]
    again = job_result_loads(job_result_dumps(src))
    arts = again["landfold_artifacts"]
    assert arts[0]["schema"] == "landfold.analysis.v1"
    assert arts[0]["source_run_id"] == "run-7"
    assert arts[0]["input_digest"] == "sha256:abc"
    compat = arts[0]["engine_compatibility"]
    assert compat["schema"] == "eon.compatibility.v1"
    assert compat["engine_id"] == "eon"
    assert compat["protocol_family"] == "eindir"
    assert int(compat["protocol_major"]) == 1
    assert int(compat["protocol_minor"]) == 2
    assert int(compat["abi_major"]) == 3
    assert int(compat["abi_minor"]) == 4
    assert int(compat["layout_revision"]) == 9
    assert compat["build_identity"] == "eon-schema"


def test_legacy_backend_omits_engine_compatibility():
    parsed = job_result_scalars_from_results_dat(
        "cg optimizer_backend\n"
        "eon.optimizer.v1 optimizer_provenance_schema\n"
        "eon.compatibility.v1 compatibility_schema\n"
        "eon engine_id\n"
    )
    assert parsed["optimizer"]["backend"] == "cg"
    assert parsed["optimizer"]["xts_abi"]["major"] == 0
    assert "engine_compatibility" not in parsed["compatibility"]


def test_xtsci_backend_round_trips_abi_fields():
    parsed = job_result_scalars_from_results_dat(
        "xtsci optimizer_backend\n"
        "eon.optimizer.v1 optimizer_provenance_schema\n"
        "eon.compatibility.v1 compatibility_schema\n"
        "eon engine_id\n"
        "eon.objective compatibility_engine_protocol_family\n"
        "1 compatibility_engine_protocol_major\n"
        "0 compatibility_engine_protocol_minor\n"
        "1 compatibility_engine_abi_major\n"
        "10 compatibility_engine_abi_minor\n"
        "2 compatibility_engine_layout_revision\n"
        "build engine_build_identity\n"
        "1 optimizer_xts_abi_major\n"
        "10 optimizer_xts_abi_minor\n"
        "2 optimizer_xts_abi_layout\n"
        "1 optimizer_eindir_abi_major\n"
        "0 optimizer_eindir_abi_minor\n"
        "1 optimizer_eindir_objective_layout\n"
        "64 optimizer_eindir_objective_size\n"
        "8 optimizer_eindir_objective_align\n"
        "1 optimizer_eindir_dlpack_major\n"
        "0 optimizer_eindir_dlpack_minor\n"
        "1 optimizer_eindir_features\n"
        "lj rgpot_name\n"
        "3.2.0 rgpot_version\n"
        "eon.rgpot.v1 rgpot_schema\n"
    )
    assert parsed["optimizer"]["xts_abi"] == {"major": 1, "minor": 10, "layout": 2}
    assert parsed["optimizer"]["eindir"]["objective_layout"] == 1
    assert parsed["compatibility"]["engine_compatibility"]["abiMinor"] == 10
    assert parsed["rgpot"]["version"] == "3.2.0"
    wire = job_result_to_wire({"optimizer": parsed["optimizer"], "rgpot": parsed["rgpot"]})
    again = job_result_from_wire(wire)
    assert again["optimizer"]["backend"] == "xtsci"
    assert again["optimizer"]["has_eindir"] is True


def test_rgpot_engine_survives_native_result_wire_round_trip():
    parsed = job_result_scalars_from_results_dat(
        "rgpot potential_type\nrgpot rgpot_name\norca rgpot_backend\n"
        "3.5.1 rgpot_version\norca/3.6.0 rgpot_engine_version\n"
    )
    identity = parsed["rgpot"]
    assert identity["name"] == "rgpot"
    assert identity["backend"] == "orca"
    assert identity["version"] == "3.5.1"
    assert identity["engine_version"] == "orca/3.6.0"
    assert job_result_from_wire(job_result_to_wire({"rgpot": identity}))["rgpot"] == identity
    assert job_result_loads(job_result_dumps({"rgpot": identity}))["rgpot"] == identity


def struct_fields(struct: str) -> dict[str, str]:
    """Names and types of the fields of one struct, read from the schema file."""
    text = job_result_capnp_path().read_text(encoding="utf-8")
    body = re.search(rf"^struct {struct} {{\n(.*?)^}}", text, re.S | re.M).group(1)
    return dict(re.findall(r"^  (\w+) @\d+ :(\w+)", body, re.M))


def snake(name: str) -> str:
    return re.sub(r"[A-Z]", lambda upper: "_" + upper[0].lower(), name)


FORCE_CALLS = {name: n for n, name in enumerate(struct_fields("ForceCalls"), 3)}
STAMP = {
    name: "eon.compatibility.v1" if kind == "Text" else n
    for n, (name, kind) in enumerate(struct_fields("EngineCompatibility").items(), 1)
}


@pytest.fixture(params=["packed", "json"])
def encoding(request, monkeypatch):
    """Both forms of ``job_result_dumps``: with pycapnp and without it."""
    if request.param == "packed":
        pytest.importorskip("capnp")
    else:
        monkeypatch.setitem(sys.modules, "capnp", None)


def test_every_scalar_of_the_schema_has_a_wire_name():
    kinds = {"Text", "Bool", "Int32", "Int64", "Float64"}
    scalars = [name for name, kind in struct_fields("JobResult").items() if kind in kinds]
    assert "statusCode" in scalars and "hasDynamics" in scalars
    for name in scalars:
        assert job_result_to_wire({snake(name): 1}) == {name: 1}
        assert job_result_from_wire({name: 1}) == {snake(name): 1}


def test_every_part_of_a_result_survives_the_encoding(encoding):
    result = {
        "job_type": "process_search",
        "status_code": 3,
        "status_text": "Barrier too high",
        "potential_energy_saddle": 1.5,
        "force_calls": FORCE_CALLS,
        "optimizer": {
            "schema": "eon.optimizer.v1",
            "backend": "xtsci",
            "xts_abi": {"major": 1, "minor": 78, "layout": 2},
            "has_eindir": True,
            "eindir": {
                snake(name): n for n, name in enumerate(struct_fields("EindirAbi"), 1)
            },
        },
        "compatibility": {"engine_compatibility": STAMP},
        "rgpot": {"schema": "eon.rgpot.v1", "name": "lj", "version": "3.7.0"},
        "landfold_artifacts": [
            {
                "schema": "landfold.fes.v1",
                "source_run_id": "run-7",
                "input_digest": "sha256:abc",
                "engine_compatibility": {snake(name): val for name, val in STAMP.items()},
            }
        ],
        "extras": [{"key": "final_eigenvalue", "value": -0.5}],
        "saddle": {
            "positions": [0.0, 0.5, 1.0],
            "box": [9.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 9.0],
            "atomicNumbers": [78],
            "energy": 1.5,
            "hasEnergy": True,
        },
        "mode": [0.0, 1.0, 0.0],
    }
    again = job_result_loads(job_result_dumps(result))
    assert {name: again[name] for name in result} == result


def test_every_force_call_count_has_a_results_dat_key():
    names = {part: f"force_calls_{part}" for part in FORCE_CALLS} | {
        "total": "total_force_calls"
    }
    legacy = {key: FORCE_CALLS[part] for part, key in names.items()}
    assert job_result_legacy_dict({"force_calls": FORCE_CALLS}) == legacy
    read = job_result_scalars_from_results_dat(dict_to_results_dat(legacy))
    assert read["force_calls"] == FORCE_CALLS


def test_replica_dynamics_minimization_calls_are_read():
    read = job_result_scalars_from_results_dat(
        "9 total_force_calls\n4 force_calls_minimize\n5 force_calls_dynamics\n"
    )["force_calls"]
    assert (read["total"], read["minimization"], read["dynamics"]) == (9, 4, 5)


def test_extras_and_a_plain_call_count_are_encoded(encoding):
    again = job_result_loads(
        job_result_dumps({"force_calls": 12, "extras": {"final_eigenvalue": -0.5}})
    )
    assert again["force_calls"]["total"] == 12
    assert again["extras"] == [{"key": "final_eigenvalue", "value": -0.5}]


def test_numpy_values_are_encoded(encoding):
    np = pytest.importorskip("numpy")
    again = job_result_loads(
        job_result_dumps(
            {
                "status_code": np.int64(3),
                "potential_energy": np.float32(1.5),
                "mode": np.array([0.0, 1.0, 0.0]),
            }
        )
    )
    assert again["status_code"] == 3
    assert again["potential_energy"] == 1.5
    assert again["mode"] == [0.0, 1.0, 0.0]


def test_a_value_that_cannot_be_encoded_is_an_error(encoding):
    with pytest.raises(ValueError, match="JobResult.* cannot hold <object"):
        job_result_dumps({"status_code": 0, "saddle": object()})


def test_the_packed_form_names_the_field_that_does_not_fit():
    pytest.importorskip("capnp")
    with pytest.raises(ValueError, match=r"JobResult\.extras\[0\]\.value cannot hold 'yes'"):
        job_result_dumps({"extras": {"connected": "yes"}})
    with pytest.raises(ValueError, match=r"JobResult\.statusCode cannot hold 'good'"):
        job_result_dumps({"status_code": "good"})
