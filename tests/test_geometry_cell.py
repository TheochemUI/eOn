"""CON cell angles are crystallographic alpha, beta, gamma."""

from __future__ import annotations

import numpy as np
import pytest

from eon.geometry.cell import (
    box_to_length_angle,
    length_angle_to_box,
    turn_negative_edges,
)


def test_length_angle_roundtrip_triclinic():
    lengths = np.array([4.0, 5.0, 6.0])
    angles = np.array([80.0, 85.0, 95.0])  # alpha, beta, gamma
    box = length_angle_to_box(lengths, angles)
    back_len, back_ang = box_to_length_angle(box)
    np.testing.assert_allclose(back_len, lengths, atol=1e-10)
    np.testing.assert_allclose(back_ang, angles, atol=1e-10)


def test_box_vectors_match_crystallographic_definition():
    box = length_angle_to_box([10.0, 11.0, 12.0], [80.0, 85.0, 95.0])
    a, b, c = box

    def ang(u, v):
        return float(
            np.degrees(
                np.arccos(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
            )
        )

    assert ang(b, c) == pytest.approx(80.0, abs=1e-8)
    assert ang(a, c) == pytest.approx(85.0, abs=1e-8)
    assert ang(a, b) == pytest.approx(95.0, abs=1e-8)
    # a along x, b in the xy plane at gamma from a
    assert a[1] == pytest.approx(0.0, abs=1e-12)
    assert a[2] == pytest.approx(0.0, abs=1e-12)
    assert b[2] == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize("angles", [[90.0, 90.0, 90.0], [80.0, 85.0, 95.0]])
def test_negative_edges_survive_a_round_trip(angles):
    lengths = np.array([-4.0, 5.0, -6.0])
    box = length_angle_to_box(lengths, angles)
    back_len, back_ang = box_to_length_angle(box)
    np.testing.assert_allclose(back_len, lengths, atol=1e-10)
    np.testing.assert_allclose(back_ang, angles, atol=1e-10)


def test_turning_never_makes_a_cell_left_handed():
    rotated = np.array([[-0.1, 1.0, 0.0], [-1.0, 0.1, 0.0], [0.0, 0.0, 1.0]])
    turned, sign = turn_negative_edges(rotated)
    np.testing.assert_array_equal(turned, rotated)
    assert sign.tolist() == [1, 1, 1]
    turned, sign = turn_negative_edges(np.diag([-10.0, 10.0, 10.0]))
    np.testing.assert_array_equal(turned, np.eye(3) * 10.0)
    assert sign.tolist() == [-1, 1, 1]
