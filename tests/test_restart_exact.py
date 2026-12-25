"""Client and server CON bytes against the restart golden."""

from __future__ import annotations

import inspect
import math
from pathlib import Path

import numpy as np
import pytest

from eon import fileio as io
from eon import process_catalog
from eon.concorpus import (
    blob_id,
    corpus_buffered_frames,
    flush_corpus_appends,
    generation_id,
    note_corpus_append,
)
from eon.structure import Structure

_PI = 3.14159265358979323846
_BETA = float.fromhex("0x1.2c00000000001p+6")
_GOLDEN = (
    Path(__file__).resolve().parents[1]
    / "client"
    / "unit_tests"
    / "data"
    / "restart"
)
_BLOB_ID = 10713101950971778497
_GENERATION_1_ID = 16863591607129263014


def _subnormal() -> float:
    return float(np.array([1], dtype=np.uint64).view(np.float64)[0])


def _restart_box() -> np.ndarray:
    alpha = 80.0 * _PI / 180.0
    beta = _BETA * _PI / 180.0
    gamma = 100.0 * _PI / 180.0
    box = np.zeros((3, 3), dtype=float)
    box[0, 0] = 1.0
    box[1, 0] = math.cos(gamma)
    box[1, 1] = math.sin(gamma)
    box[2, 0] = math.cos(beta)
    box[2, 1] = (math.cos(alpha) - box[1, 0] * box[2, 0]) / box[1, 1]
    box[2, 2] = math.sqrt(1.0 - box[2, 0] ** 2 - box[2, 1] ** 2)
    box[0, :] *= 10.0
    box[1, :] *= 11.0
    box[2, :] *= 12.0
    return box


def _restart_structure(*, velocities: bool) -> Structure:
    sub = _subnormal()
    structure = Structure(4)
    structure.box = _restart_box()
    structure.names = ["Cu", "H", "Cu", "H"]
    structure.mass[:] = [63.546, 1.008, 63.546, 1.008]
    structure.r[:, 0] = np.array([-0.0, 1.0, 2.0, 3.0])
    structure.r[:, 1] = [0.5, 1.5, 2.5, 3.5]
    structure.r[0, 2] = sub
    structure.r[1:, 2] = [1.5, 2.5, 3.5]
    structure.free[0, 0] = 0.0
    structure.con_energy = -1.25
    if velocities:
        structure.velocities = np.array(
            [
                [0.0, -0.0, sub],
                [0.01, -0.02, 0.03],
                [-0.04, 0.05, -0.06],
                [0.07, 0.08, -0.09],
            ],
            dtype=float,
        )
    else:
        structure.forces = np.array(
            [
                [0.0, 0.1, -0.2],
                [0.3, -0.0, 0.4],
                [-0.5, 0.2, 0.1],
                [0.05, -0.3, 0.25],
            ],
            dtype=float,
        )
    return structure


def _u64(values: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(values, dtype=np.float64).view(np.uint64)


def test_savecon_matches_restart_golden(tmp_path: Path):
    golden = _GOLDEN / "restart_exact.con"
    out = tmp_path / "restart_exact.con"
    io.savecon(str(out), _restart_structure(velocities=False))
    assert out.read_bytes() == golden.read_bytes()


def test_savecon_matches_velocity_golden(tmp_path: Path):
    golden = _GOLDEN / "restart_exact_vel.con"
    out = tmp_path / "restart_exact_vel.con"
    io.savecon(str(out), _restart_structure(velocities=True))
    assert out.read_bytes() == golden.read_bytes()


def _convel_text(version: int, time: str) -> str:
    """One free Cu atom with the velocity (0.1, -0.2, 0.3)."""
    return (
        f'unit\n{{"con_spec_version":{version},"sections":["velocities"],'
        f'"units":{{"energy":"eV","length":"angstrom","time":"{time}"}}}}\n'
        "10.0 10.0 10.0\n90.0 90.0 90.0\n\n\n1\n1\n63.546\n"
        "Cu\nCoordinates of Component 1\n1.0 2.0 3.0 0 1\n\n"
        "Cu\nVelocities of Component 1\n0.1 -0.2 0.3 0 1\n"
    )


# CON-units.18: the natural time unit is 10.180505710759414 fs.
@pytest.mark.parametrize(
    "version, unit, factor",
    [
        (4, "fs", 10.180505710759414),
        (4, "femtosecond", 10.180505710759414),
        (4, "ps", 10.180505710759414e-3),
        (4, "picosecond", 10.180505710759414e-3),
        (4, "ns", 10.180505710759414e-6),
        (4, "nanosecond", 10.180505710759414e-6),
        (4, "s", 10.180505710759414e-15),
        (4, "second", 10.180505710759414e-15),
        (4, "(u*\u00c5^2/eV)^0.5", 1.0),
        (4, "(amu*angstrom^2/eV)^0.5", 1.0),
        (4, "(amu * angstrom^2 / eV) ^0.5", 1.0),
        # Before version 4 the label does not count (CON-units.9).
        (3, "fs", 1.0),
    ],
)
def test_velocities_come_in_the_unit_the_frame_names(version, unit, factor):
    import readcon

    frame = readcon.read_con_string(_convel_text(version, unit))[0]
    got = Structure.from_conframe(frame).velocities[0]
    expect = np.array([0.1, -0.2, 0.3]) * factor
    if factor == 1.0:
        assert got.tolist() == expect.tolist()
    else:
        # Fewer than 13 roundings of at most 2^-53 separate the two sides.
        np.testing.assert_allclose(got, expect, rtol=13 * 2.0**-53, atol=0.0)


def test_velocities_in_an_unknown_time_unit_are_refused():
    import readcon

    frame = readcon.read_con_string(_convel_text(4, "(u*bohr^2/hartree)^0.5"))[0]
    with pytest.raises(ValueError, match="bohr"):
        Structure.from_conframe(frame)


def test_velocities_keep_their_bits_through_a_frame_in_memory():
    structure = _restart_structure(velocities=True)
    again = Structure.from_conframe(structure.to_conframe())
    assert _u64(again.velocities).tolist() == _u64(structure.velocities).tolist()


def test_from_conframe_xyz_keeps_signed_zero_and_subnormal():
    import readcon

    frame = readcon.read_con(str(_GOLDEN / "restart_exact.con"))[0]
    structure = Structure.from_conframe(frame)
    got = _u64(structure.r)
    expect = _u64(_restart_structure(velocities=False).r)
    assert got.tolist() == expect.tolist()
    src = inspect.getsource(Structure.from_conframe)
    assert "frame.xyz" in src
    assert "coords_array" not in src


def test_loaded_golden_rewrites_the_same_bytes(tmp_path: Path):
    golden = (_GOLDEN / "restart_exact.con").read_bytes()
    structure = io.loadcon(str(_GOLDEN / "restart_exact.con"))
    out = tmp_path / "again.con"
    io.savecon(str(out), structure)
    assert out.read_bytes() == golden


def test_isotopes_keep_their_masses_and_order(tmp_path: Path):
    """H and D interleave, so the file has them in another order."""
    structure = Structure(4)
    structure.names = ["H", "H", "O", "H"]
    structure.mass[:] = [2.014, 1.008, 15.995, 2.014]
    structure.r[:, 0] = [0.0, 1.0, 2.0, 3.0]
    structure.box = np.eye(3) * 10.0
    path = tmp_path / "isotopes.con"
    io.savecon(str(path), structure)
    lines = path.read_text(encoding="utf-8").splitlines()
    assert [int(word) for word in lines[7].split()] == [2, 1, 1]
    assert [float(word) for word in lines[8].split()] == [2.014, 1.008, 15.995]
    again = io.loadcon(str(path))
    assert list(again.names) == structure.names
    assert again.mass.tolist() == structure.mass.tolist()
    assert again.r[:, 0].tolist() == structure.r[:, 0].tolist()


def test_a_missing_mass_beside_a_mass_is_refused(tmp_path: Path):
    structure = Structure(2)
    structure.names = ["H", "H"]
    structure.mass[:] = [1.008, 0.0]
    structure.box = np.eye(3) * 10.0
    with pytest.raises(ValueError, match="mass"):
        io.savecon(str(tmp_path / "missing.con"), structure)


def test_generation_zero_is_the_blob_and_later_ones_add_the_number():
    path = "/var/eon/restart_exact.con"
    assert generation_id(path, "frame\n") == _BLOB_ID
    assert generation_id(path, "frame\n", 1) == _GENERATION_1_ID
    assert generation_id(path, "frame\n", 2) != _GENERATION_1_ID


def test_blob_id_is_the_path_a_nul_and_the_text():
    path = "/var/eon/restart_exact.con"
    assert blob_id(path, "frame\n") == _BLOB_ID
    assert blob_id(path, "frame 2\n") != _BLOB_ID


def _hold_generation(monkeypatch, path: Path, tid: int = 7) -> None:
    from eon import concorpus

    monkeypatch.setitem(concorpus._generations, str(path.resolve()), tid)


def test_corpus_appends_flush_in_groups_of_64(tmp_path: Path, monkeypatch):
    calls: list[tuple[str, int, list[str]]] = []

    def _fake(resolved: str, tid: int, frames: list[str]) -> None:
        calls.append((resolved, tid, list(frames)))

    flush_corpus_appends()
    monkeypatch.setattr("eon.concorpus._extend_batch", _fake)
    path = tmp_path / "movie.con"
    _hold_generation(monkeypatch, path)
    for _ in range(63):
        note_corpus_append(path, "frame\n")
    assert corpus_buffered_frames(path) == 63
    assert calls == []
    note_corpus_append(path, "frame\n")
    assert corpus_buffered_frames(path) == 0
    assert len(calls) == 1
    assert calls[0][1] == 7
    assert len(calls[0][2]) == 64
    note_corpus_append(path, "frame\n")
    assert corpus_buffered_frames(path) == 1
    flush_corpus_appends()
    assert corpus_buffered_frames(path) == 0
    assert len(calls) == 2
    assert len(calls[1][2]) == 1


def test_reading_the_corpus_flushes(tmp_path: Path, monkeypatch):
    from eon.concorpus import stored_frame_text

    calls: list[int] = []

    def _fake(_resolved: str, _tid: int, frames: list[str]) -> None:
        calls.append(len(frames))

    flush_corpus_appends()
    monkeypatch.setattr("eon.concorpus._extend_batch", _fake)
    path = tmp_path / "one.con"
    _hold_generation(monkeypatch, path)
    note_corpus_append(path, "frame\n")
    assert corpus_buffered_frames(path) == 1
    stored_frame_text(path)
    assert calls == [1]
    assert corpus_buffered_frames(path) == 0


def test_catalog_omits_precision_17():
    src = inspect.getsource(process_catalog._saddle_text_with_mode)
    assert "write_con_string([frame])" in src
    assert ", 17)" not in src


def test_append_once_then_read(tmp_path: Path):
    import readcon

    structure = Structure(1)
    structure.names = ["Cu"]
    structure.mass[:] = [63.546]
    structure.box = np.eye(3) * 10.0
    structure.r[0] = [1.0, 2.0, 3.0]
    out = tmp_path / "movie.con"
    io.savecon(str(out), structure, w="w")
    structure.r[0, 0] = 1.5
    io.savecon(str(out), structure, w="a")
    frames = readcon.read_con(str(out))
    assert len(frames) == 2
    assert frames[1].atoms[0].x == pytest.approx(1.5)
