"""[AKMC] confidence_scheme = amsel and the catalogue it hands to amsel."""

from __future__ import annotations

import sys
import textwrap
import types

import pytest

from eon.amsel_confidence import (
    STATE_CONFIDENCE_SCHEMES,
    _catalogue,
    amsel_state_confidence,
)
from eon.config import ConfigClass
from tests.test_library_bodies import _atoms, _result, _states


class _State:
    def __init__(self, number, procs, counts, states):
        self.number, self.procs, self._counts, self.statelist = (
            number,
            procs,
            counts,
            states,
        )

    def load_process_table(self):
        pass

    def get_proc_own_search_count(self):
        return dict(self._counts)


class _List(list):
    def get_state(self, number):
        return self[number]

    def get_num_states(self):
        return len(self)


def _network():
    states = _List()
    # 0 -> 1 was found by searching 0; 1 holds its reverse but never found it.
    states.append(
        _State(
            0, {7: {"product": 1, "rate": 3.2e11, "barrier": 0.0895}}, {7: 5}, states
        )
    )
    states.append(
        _State(
            1,
            {
                1: {"product": -1, "rate": 3.4e9, "barrier": 0.383},
                2: {"product": 0, "rate": 2.4e11, "barrier": 0.105},
            },
            {1: 400},
            states,
        )
    )
    return states


def _config(directory, extra=""):
    path = directory / "config.ini"
    path.write_text(
        textwrap.dedent(
            f"""
            [Main]
            job = akmc
            temperature = 600

            [AKMC]
            confidence_scheme = amsel

            [Paths]
            main_directory = {directory}
            results = {directory}
            states = {directory / "states"}
            """
        ).lstrip()
        + textwrap.dedent(extra)
    )
    cfg = ConfigClass()
    cfg.init(str(path))
    return cfg


def test_the_configuration_reaches_the_controller(tmp_path):
    cfg = _config(tmp_path)
    assert cfg.akmc_confidence_scheme == "amsel"
    assert cfg.amsel_state_confidence == "heuristic"
    cfg = _config(
        tmp_path,
        """
        [amsel]
        state_confidence = two-sided
        reverse_barrier_tolerance = 0.01
        """,
    )
    assert cfg.amsel_state_confidence == "two-sided"
    assert cfg.amsel_reverse_barrier_tolerance == 0.01


def test_far_side_saddles_and_own_finds_are_separated(monkeypatch):
    seen = []

    def state_confidence(scheme, **kw):
        seen.append((scheme, kw))
        return 0.25, (0, len(kw["implied"]))

    monkeypatch.setitem(
        sys.modules, "amsel", types.SimpleNamespace(state_confidence=state_confidence)
    )
    states = _network()
    value = amsel_state_confidence(
        states[1], scheme="two-sided", barrier_tolerance=0.02
    )
    assert value == 0.25
    scheme, kw = seen[-1]
    assert scheme == "two-sided"
    assert kw["hits"] == [400] and kw["barriers"] == [0.383]
    assert kw["implied"] == [(2.4e11, 0.105)]
    assert kw["network"] == (0, 2)


def test_amsel_scores_a_state_that_missed_its_entry_saddle():
    pytest.importorskip("amsel", reason="amsel is optional")
    import amsel

    if not hasattr(amsel, "state_confidence"):
        pytest.skip("amsel without state_confidence")
    states = _network()
    score = {
        s: amsel_state_confidence(states[1], scheme=s, barrier_tolerance=0.02)
        for s in STATE_CONFIDENCE_SCHEMES
    }
    assert score["good-turing"] == 1.0
    assert score["reverse-capped"] == pytest.approx(3.4e9 / (3.4e9 + 2.4e11))
    assert score["two-sided"] <= score["reverse-capped"]


def _generous(monkeypatch):
    """An amsel that would pass any catalogue, and records what it was given."""
    seen = []

    def state_confidence(scheme, **kw):
        seen.append((scheme, kw))
        return 0.9, (0, len(kw["implied"]))

    monkeypatch.setitem(
        sys.modules, "amsel", types.SimpleNamespace(state_confidence=state_confidence)
    )
    return seen


def _find(state, kind, saddle_x, energy_saddle, wuid):
    result = _result(
        state.get_reactant(), _atoms(saddle_x), _atoms(3.1), energy_saddle
    )
    result["type"] = kind
    result["wuid"] = wuid
    return state.add_process(result)


@pytest.mark.parametrize("scheme", STATE_CONFIDENCE_SCHEMES)
def test_a_state_just_entered_has_no_find_and_no_confidence(
    tmp_path, monkeypatch, scheme
):
    seen = _generous(monkeypatch)
    _cfg, _all, state, product, proc, _reactant = _states(tmp_path)
    reverse = [i for i, p in product.procs.items() if p["product"] == state.number]
    assert len(reverse) == 1
    # eOn's own schemes still see the arrival as one count of the reverse.
    assert product.get_proc_random_count() == {reverse[0]: 1}
    assert product.get_proc_own_search_count() == {}
    catalogue = _catalogue(product)
    assert catalogue["hits"] == [] and catalogue["rates"] == []
    assert catalogue["barriers"] == []
    # The entry process is known from the far side all the same.
    assert len(catalogue["implied"]) == 1
    assert catalogue["implied"][0][1] == pytest.approx(
        product.procs[reverse[0]]["barrier"]
    )
    assert amsel_state_confidence(product, scheme=scheme, barrier_tolerance=0.02) == 0.0
    # amsel was never asked to score the empty catalogue of this state.
    assert all(kw["hits"] for _scheme, kw in seen)
    # The state the trajectory left found its process by a search of its own.
    assert state.get_proc_own_search_count() == {proc: 1}


def test_own_finds_count_completed_searches_of_this_state_only(tmp_path, monkeypatch):
    seen = _generous(monkeypatch)
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    reverse = next(iter(product.get_proc_random_count()))
    # k = 5 searches of the product state end on m = 2 distinct processes.
    first = _find(product, "amsel", 2.9, -0.3, 11)
    assert first is not None
    assert _find(product, "amsel", 2.9, -0.3, 12) is None
    assert _find(product, "random", 2.9, -0.3, 13) is None
    second = _find(product, "random", 3.3, -0.2, 14)
    assert second is not None and second != first
    assert _find(product, "amsel", 3.3, -0.2, 15) is None
    assert product.get_proc_own_search_count() == {first: 3, second: 2}
    catalogue = _catalogue(product)
    assert sorted(catalogue["hits"]) == [2, 3]
    assert sum(catalogue["hits"]) == 5
    assert len(catalogue["implied"]) == 1
    # The arrival is still one count in eOn's record, and in no amsel input.
    assert product.get_proc_random_count() == {reverse: 1, first: 3, second: 2}
    value = amsel_state_confidence(product, scheme="two-sided", barrier_tolerance=0.02)
    assert value == 0.9
    scheme, kw = seen[-1]
    assert sorted(kw["hits"]) == [2, 3]


def test_a_search_that_lands_on_the_entry_process_makes_it_a_find(tmp_path):
    _cfg, _all, state, product, proc, _reactant = _states(tmp_path)
    reverse = next(iter(product.get_proc_random_count()))
    saddle = product.get_process_saddle(reverse)
    barrier = product.procs[reverse]["barrier"]
    result = _result(product.get_reactant(), saddle, _atoms(2.5), 0.0)
    energy = product.get_energy() + barrier
    result["results"]["potential_energy_saddle"] = energy
    result["type"] = "amsel"
    assert product.add_process(result) is None
    assert product.get_proc_own_search_count() == {reverse: 1}
    assert product.get_proc_random_count() == {reverse: 2}
    assert _catalogue(product)["hits"] == [1]


def test_recycled_and_catalogue_starts_are_not_finds(tmp_path):
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    for wuid, kind in enumerate(("recycling", "kdb"), start=21):
        _find(product, kind, 2.9, -0.3, wuid)
    assert product.get_proc_own_search_count() == {}
    assert _catalogue(product)["hits"] == []


@pytest.mark.parametrize("kind", ["random", "dynamics", "amsel"])
def test_every_sampled_search_type_feeds_the_repeat_counts(tmp_path, kind):
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    found = _find(product, kind, 2.9, -0.3, 31)
    assert product.get_proc_random_count()[found] == 1
    assert product.get_repeats() == 0
    _find(product, kind, 2.9, -0.3, 32)
    assert product.get_proc_random_count()[found] == 2
    assert product.get_proc_own_search_count() == {found: 2}
    assert product.get_repeats() == 1


def test_amsel_scores_a_searched_state_and_not_an_unsearched_one(tmp_path):
    pytest.importorskip("amsel", reason="amsel is optional")
    import amsel

    if not hasattr(amsel, "state_confidence"):
        pytest.skip("amsel without state_confidence")
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    for scheme in STATE_CONFIDENCE_SCHEMES:
        assert (
            amsel_state_confidence(product, scheme=scheme, barrier_tolerance=0.02)
            == 0.0
        )
    for wuid in range(3):
        _find(product, "amsel", 2.9, -0.3, 40 + wuid)
    assert (
        amsel_state_confidence(product, scheme="good-turing", barrier_tolerance=0.02)
        == 1.0
    )
    assert (
        amsel_state_confidence(product, scheme="heuristic", barrier_tolerance=0.02)
        == pytest.approx(0.6)
    )
