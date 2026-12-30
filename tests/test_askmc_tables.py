"""AS-KMC substitutes a modified rate and counts a first visit."""

from pathlib import Path

import numpy as np

from eon.askmc import ASKMC


class _State:
    def __init__(self, number, path, procs):
        self.number = number
        self.path = path
        self.procs = procs

    def load_process_table(self):
        return None


def _ask(path):
    return ASKMC(
        300.0 / 11604.5,
        None,
        0.9,
        1.5,
        2.0,
        False,
        False,
        False,
        path,
        20.0,
        None,
    )


def _proc():
    return {
        3: {
            "saddle_energy": -0.5,
            "prefactor": 1.0e12,
            "product": 1,
            "product_energy": -1.0,
            "product_prefactor": 1.0e12,
            "barrier": 0.2,
            "rate": 1.0e6,
        }
    }


def test_modified_rate_replaces_the_table_rate(tmp_path):
    state_dir = tmp_path / "state0"
    state_dir.mkdir()
    state = _State(0, state_dir, _proc())
    ask = _ask(tmp_path)
    compiled = ask.compile_process_table(state)
    assert compiled[3]["rate"] == 1.0e6
    ask.append_modified_process_table(
        state, 3, -0.5, 1.0e12, 1, -1.0, 1.0e12, 0.2, 4.0, 2
    )
    compiled = ask.compile_process_table(state)
    assert compiled[3]["rate"] == 4.0
    assert compiled[3]["view_count"] == 2
    table = ask.get_ratetable(state)
    assert table == [(3, 4.0)]


def test_first_visit_records_a_view_count(tmp_path):
    left_dir = tmp_path / "left"
    right_dir = tmp_path / "right"
    left_dir.mkdir()
    right_dir.mkdir()
    left = _State(0, left_dir, _proc())
    right = _State(1, right_dir, {})
    ask = _ask(tmp_path)
    ask.register_transition(left, right)
    modified = ask.get_modified_process_table(left)
    assert modified[3]["view_count"] == 1
    assert modified[3]["product"] == 1
    ask.register_transition(left, left)
    assert ask.get_modified_process_table(left)[3]["view_count"] == 1


def test_edge_helpers_use_numpy_equality(tmp_path):
    ask = _ask(tmp_path)
    ask.edgelist = [(0, 1), (1, 2), (0, 1)]
    assert ask.edgelist_to_statelist() == [0, 1, 2]
    assert ask.is_equal(1.0, 1.0 + 1.0e-8) is True
    assert ask.is_equal(1.0, 1.1) is False
    assert ask.in_array([0, 1], np.array([[2, 3], [0, 1]])) == 1
    assert ask.in_array([4, 5], np.array([[2, 3]])) == 0


def test_ratetable_windows_on_unraised_barriers_with_inclusive_cutoff(tmp_path):
    kT = 0.025
    thermal_window = 20.0
    cutoff = 0.1 + kT * thermal_window
    procs = {
        1: {
            "saddle_energy": -0.9,
            "prefactor": 1.0e12,
            "product": 1,
            "product_energy": -1.0,
            "product_prefactor": 1.0e12,
            "barrier": 0.1,
            "rate": 1.0e6,
        },
        2: {
            "saddle_energy": -1.0 + cutoff,
            "prefactor": 1.0e12,
            "product": 2,
            "product_energy": -1.0,
            "product_prefactor": 1.0e12,
            "barrier": cutoff,
            "rate": 1.0e4,
        },
        3: {
            "saddle_energy": -1.0 + cutoff + 0.05,
            "prefactor": 1.0e12,
            "product": 3,
            "product_energy": -1.0,
            "product_prefactor": 1.0e12,
            "barrier": cutoff + 0.05,
            "rate": 1.0e2,
        },
    }
    state_dir = tmp_path / "state_window"
    state_dir.mkdir()
    state = _State(0, state_dir, procs)
    ask = ASKMC(kT, None, 0.9, 1.5, 2.0, False, False, False, tmp_path, thermal_window, None)
    # Raise process 1 above its original barrier; its unraised barrier must still
    # anchor the thermal window so process 3 stays excluded and process 2 on the
    # inclusive boundary stays included.
    ask.append_modified_process_table(
        state, 1, -0.5, 1.0e12, 1, -1.0, 1.0e12, 0.5, 5.0e5, 4
    )
    table = dict(ask.get_ratetable(state))
    assert set(table) == {1, 2}
    assert table[1] == 5.0e5
    assert table[2] == 1.0e4
