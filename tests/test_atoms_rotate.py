"""Rotation helpers used to call bare cos/sin/acos (NameError)."""

import numpy as np
import pytest

pytest.importorskip("vesin")

from eon.atoms import get_mappings, get_rotation_matrix, internal_motion, rotm
from eon.structure import Structure


def test_rotm_identity_for_zero_angle():
    R = rotm(np.array([0.0, 0.0, 1.0]), 0.0)
    np.testing.assert_allclose(R, np.eye(3))


def test_get_rotation_matrix_z_90():
    R = get_rotation_matrix(np.array([0.0, 0.0, 1.0]), np.pi / 2)
    # rotate() left-multiplies row vectors: new_r = r @ R
    got = np.array([1.0, 0.0, 0.0]) @ R
    np.testing.assert_allclose(got, [0.0, 1.0, 0.0], atol=1e-12)


def test_internal_motion_aligns_atom_zero_with_the_reference():
    # A pure shift of (2, -1, 0.5). Atom 0 and the frame land on the reference.
    a = Structure(3)
    a.r = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    b = a.copy()
    b.r = a.r + np.array([2.0, -1.0, 0.5])
    moved = internal_motion(a, b)
    np.testing.assert_allclose(moved.r[0], a.r[0], atol=1e-12)
    np.testing.assert_allclose(moved.r, a.r, atol=1e-12)


def test_get_mappings_identity():
    p = Structure(3)
    p.r = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [0.0, 1.5, 0.0]])
    p.box = np.eye(3) * 20.0
    p.names = ["H", "H", "H"]
    m = get_mappings(p, p.copy(), 1e-6, 2.0)
    assert m is not None
    assert len(m) == 3


def test_get_mappings_above_recursion_limit():
    nx, ny, nz = 11, 10, 10
    n = nx * ny * nz
    p = Structure(n)
    grid = np.mgrid[0:nx, 0:ny, 0:nz].reshape(3, -1).T.astype(float)
    idx = np.arange(n, dtype=float)
    # Small deterministic asymmetric offsets keep pairwise distances distinct.
    jitter = np.column_stack(
        [0.17 * np.sin(idx * 0.7), 0.19 * np.cos(idx * 1.1), 0.13 * np.sin(idx * 1.9)]
    )
    p.r = grid * 3.0 + 2.0 + jitter
    p.box = np.eye(3) * 40.0
    p.names = ["H"] * n
    perm = np.roll(np.arange(n), 7)
    q = p.copy()
    q.r = p.r[perm].copy()
    mapping = get_mappings(p, q, 1e-6, 3.2)
    assert mapping is not None
    assert len(mapping) == n
    assert set(mapping.values()) == set(range(n))
    for i, j in mapping.items():
        np.testing.assert_allclose(p.r[i], q.r[j], atol=1e-6)


def test_get_mappings_single_atom_and_backtracking():
    one = Structure(1)
    one.r = np.array([[1.0, 2.0, 3.0]])
    one.box = np.eye(3) * 10.0
    one.names = ["Pt"]
    assert get_mappings(one, one.copy(), 1e-6, 2.0) == {0: 0}

    # Square with an asymmetric fifth atom forces DFS to backtrack when the
    # first symmetric corner choice fails to place atom 4.
    a = Structure(5)
    a.r = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.2, 0.1, 1.2],
        ]
    )
    a.box = np.eye(3) * 20.0
    a.names = ["H"] * 5
    b = a.copy()
    b.r = a.r[[2, 3, 0, 1, 4]].copy()
    m = get_mappings(a, b, 1e-6, 1.5)
    assert m is not None
    assert len(m) == 5
    assert set(m.values()) == set(range(5))
