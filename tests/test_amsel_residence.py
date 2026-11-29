"""The residence weight of uncertified states is reported, not enforced."""

import sys
import types

import pytest

from eon.amsel_residence import residence_report, visited_network


class _State:
    def __init__(self, number, procs, confidence):
        self.number, self.procs, self._confidence = number, procs, confidence

    def get_ratetable(self):
        return [(key, proc["rate"], 1.0e13) for key, proc in self.procs.items()]

    def get_confidence(self):
        return self._confidence


class _States(list):
    def get_num_states(self):
        return len(self)

    def get_state(self, number):
        return self[number]


def _network(confidences=(0.99, 0.2)):
    # 0 <-> 1 by a fast hop; each has a slow process to a state never entered.
    return _States(
        [
            _State(
                0,
                {
                    11: {"product": 1, "rate": 4.0},
                    12: {"product": -1, "rate": 0.5},
                    13: {"product": 0, "rate": 9.0},
                    14: {"product": -1, "rate": 0.0},
                },
                confidences[0],
            ),
            _State(
                1,
                {21: {"product": 0, "rate": 6.0}, 22: {"product": -1, "rate": 2.0}},
                confidences[1],
            ),
        ]
    )


def test_the_network_is_the_visited_states_and_the_ways_out():
    transient, absorbing, rates = visited_network(_network())
    assert transient == [0, 1]
    assert len(absorbing) == 2 and min(absorbing) >= 1 << 31
    # A self-loop and a zero rate are no edges.
    assert rates == [
        (0, 1, 4.0),
        (0, absorbing[0], 0.5),
        (1, 0, 6.0),
        (1, absorbing[1], 2.0),
    ]


def test_the_report_passes_the_uncertified_states_to_amsel(monkeypatch, caplog):
    seen = []

    def share(transient, absorbing, rates, entry, uncertified):
        seen.append((transient, entry, uncertified))
        return {"share": 0.25, "mean_time": 2.0, "uncertified_time": 0.5}

    monkeypatch.setitem(
        sys.modules, "amsel", types.SimpleNamespace(uncertified_residence_share=share)
    )
    config = types.SimpleNamespace(akmc_confidence=0.95)
    with caplog.at_level("INFO", logger="amsel"):
        report = residence_report(_network(), config)
    assert seen == [([0, 1], 0, [1])]
    assert report["eta_res"] == 0.25 and report["uncertified"] == [1]
    assert report["enforced"] is False
    assert "reported, not enforced" in caplog.text and "eta_res=0.25" in caplog.text
    # Every state certified: nothing is uncertified, and amsel is still asked.
    residence_report(_network((0.99, 0.99)), config)
    assert seen[-1][2] == []


def test_a_network_with_no_way_out_has_no_report(monkeypatch):
    monkeypatch.setitem(
        sys.modules,
        "amsel",
        types.SimpleNamespace(uncertified_residence_share=lambda *a: pytest.fail("asked")),
    )
    closed = _States([_State(0, {}, 0.0)])
    assert residence_report(closed, types.SimpleNamespace(akmc_confidence=0.95)) is None


def test_the_real_share_of_a_two_state_network():
    amsel = pytest.importorskip("amsel", reason="amsel is optional")
    if not hasattr(amsel, "uncertified_residence_share"):
        pytest.skip("amsel without uncertified_residence_share")
    config = types.SimpleNamespace(akmc_confidence=0.95)
    report = residence_report(_network(), config)
    # Time in state 1 over the mean time to leave {0, 1} from state 0.
    assert 0.0 < report["eta_res"] < 1.0
    assert report["uncertified_time"] == pytest.approx(report["eta_res"] * report["mean_time"])
    assert residence_report(_network((0.99, 0.99)), config)["eta_res"] == 0.0
    assert residence_report(_network((0.1, 0.1)), config)["eta_res"] == pytest.approx(1.0)
