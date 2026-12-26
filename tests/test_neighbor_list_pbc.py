"""neighbor_list honors per-axis periodic flags."""

import numpy as np
import pytest

pytest.importorskip("vesin")

from eon.geometry.neighbors import (
    neighbor_list,
    neighbor_list_pairs,
    neighbor_list_vectors,
)
from eon.structure import Structure


def _pair_across_x(box=10.0):
    p = Structure(2)
    p.r = np.array([[0.1, 5.0, 5.0], [9.9, 5.0, 5.0]])
    p.box = np.eye(3) * box
    p.names = ["Al", "Al"]
    return p


def test_structure_defaults_all_periodic():
    p = Structure(1)
    assert p.periodic.tolist() == [True, True, True]
    assert p.pbc.tolist() == [True, True, True]


def test_pbc_alias_drives_neighbor_list():
    p = _pair_across_x()
    p.pbc = np.array([False, True, True])
    nl = neighbor_list(p, cutoff=0.5)
    assert nl[0] == []
    assert nl[1] == []


def test_wrap_pair_is_neighbor_when_periodic():
    p = _pair_across_x()
    nl = neighbor_list(p, cutoff=0.5)
    assert 1 in nl[0]
    assert 0 in nl[1]


def test_wrap_pair_dropped_when_x_open():
    p = _pair_across_x()
    p.periodic = np.array([False, True, True])
    nl = neighbor_list(p, cutoff=0.5)
    assert nl[0] == []
    assert nl[1] == []


def test_explicit_periodic_overrides_structure():
    p = _pair_across_x()
    p.periodic = np.array([False, True, True])
    nl = neighbor_list(p, cutoff=0.5, periodic=True)
    assert 1 in nl[0]


@pytest.mark.parametrize("negative", range(8))
def test_negative_edge_keeps_the_pair_across_the_face(negative):
    sign = np.array([-1.0 if negative >> k & 1 else 1.0 for k in range(3)])
    p = Structure(2)
    p.names = ["Al", "Al"]
    p.r = np.array([[-0.5, -0.4, -0.3], [-9.4, -9.6, -9.7]])
    p.box = np.eye(3) * 10.0
    expected = neighbor_list_vectors(p, 4.0)
    assert [len(v) for v in expected] == [1, 1]
    p.box = p.box * sign[:, None]
    assert neighbor_list(p, 4.0) == [[1], [0]]
    np.testing.assert_allclose(neighbor_list_vectors(p, 4.0), expected, atol=1e-12)
    i, j, shift = neighbor_list_pairs(p, 4.0)
    d = p.r[j] - p.r[i] + shift @ p.box
    np.testing.assert_allclose(d, np.concatenate(expected), atol=1e-12)
