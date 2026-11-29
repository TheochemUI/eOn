"""[amsel] displacement = direction_cover."""

import configparser
import sys
from io import StringIO
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

from eon import fileio as io
from eon.amsel_records import SearchRecords, outcome_kind
from eon.amsel_search import AmselSearch, register_search
from eon.explorer import ClientMinModeExplorer, MinModeExplorer, ProcessSearch
from tests.test_library_bodies import _atoms, _result, _states


class _Info(dict):
    def get(self, section, key, default=None):
        return dict.get(self, (section, key), default)

    def set(self, section, key, value):
        self[(section, key)] = value


def _amsel(monkeypatch, mask, calls, status="localized_defects"):
    module = ModuleType("amsel")

    def select_active_atoms(positions, cell, **kwargs):
        calls.append(("select", kwargs["rule"]))
        return SimpleNamespace(
            mask=mask, status=status, cluster_method="decaf"
        )

    def plan_generic_directions(positions, *, active_mask, cell_matrix, seed, budget):
        calls.append(("plan", seed, budget))
        atoms = [i for i, m in enumerate(active_mask) if m]
        return SimpleNamespace(
            proposals=tuple(
                SimpleNamespace(
                    atom=atoms[k % len(atoms)], direction=(0.0, 0.6, 0.8), arm_index=k
                )
                # amsel ends a plan at 64 starts per active atom.
                for k in range(min(budget, 64 * len(atoms)))
            )
        )

    module.select_active_atoms = select_active_atoms
    module.plan_generic_directions = plan_generic_directions
    monkeypatch.setitem(sys.modules, "amsel", module)


def _search(tmp_path):
    cfg, _all, state, _product, _proc, _reactant = _states(tmp_path)
    cfg.amsel_active_atoms = "decaf_clustering"
    cfg.amsel_direction_seed = 5
    cfg.disp_magnitude = 0.1
    reactant = state.get_reactant()
    home = tmp_path / "states" / "3"
    home.mkdir(parents=True, exist_ok=True)
    holder = SimpleNamespace(number=3, info=_Info(), path=str(home))
    return AmselSearch(holder, reactant, cfg), holder, reactant, cfg


def _text(structure):
    out = StringIO()
    io.savecon(out, structure)
    return out.getvalue()


def _take(search, count, first_wuid=0):
    """Hand out ``count`` starts the way the explorer does: plan, then record."""
    taken = []
    for wuid in range(first_wuid, first_wuid + count):
        start = search.make_displacement()
        if start is None:
            return taken
        search.hand_out(wuid, _text(start[0]))
        taken.append(start)
    return taken


def test_the_start_is_on_an_active_atom_along_the_planned_direction(
    tmp_path, monkeypatch
):
    calls = []
    _amsel(monkeypatch, [False, True], calls)
    search, holder, reactant, _cfg = _search(tmp_path)
    displaced, mode = search.make_displacement()
    assert np.allclose(mode[0], 0.0)
    assert np.allclose(mode[1], (0.0, 0.6, 0.8))
    assert np.allclose(displaced.r - reactant.r, 0.1 * mode)
    assert calls[0] == ("select", "decaf_clustering")
    assert calls[1][:2] == ("plan", 8)
    # Planning a start records nothing. The record is made with the job.
    assert search.records.handed_out() == 0
    search.hand_out(7, _text(displaced))
    assert search.records.handed_out() == 1


def test_a_second_process_resumes_the_plan(tmp_path, monkeypatch):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    search, holder, reactant, cfg = _search(tmp_path)
    _take(search, 3)
    again = AmselSearch(holder, reactant, cfg)
    assert again.records.handed_out() == 3
    (_displaced, mode), = _take(again, 1, first_wuid=3)
    assert again.records.handed_out() == 4
    assert np.allclose(mode[1], (0.0, 0.6, 0.8))
    # The fourth start is the fourth of the plan: its atom alternates.
    assert [row["start"]["plan_index"] for row in again.records.records()] == [0, 1, 2, 3]
    assert [row["start"]["atom"] for row in again.records.records()] == [0, 1, 0, 1]


def test_the_plan_grows_past_its_first_chunk(tmp_path, monkeypatch):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    search, holder, reactant, cfg = _search(tmp_path)
    _take(search, 40)
    # A server that starts again plans from the 41st start in one request.
    AmselSearch(holder, reactant, cfg).make_displacement()
    assert calls[-1] == ("plan", 8, 82)


def test_a_state_without_an_active_atom_takes_the_eon_displacement(
    tmp_path, monkeypatch, caplog
):
    calls = []
    _amsel(monkeypatch, [False, False], calls, status="uniform_crystal")
    search, holder, reactant, cfg = _search(tmp_path)
    with caplog.at_level("WARNING", logger="amsel"):
        assert search.make_displacement() is None
    reason = holder.info.get("amsel", "fallback")
    assert "no free active atom" in reason and "uniform_crystal" in reason
    assert search.fallback_reason() == reason
    assert "uses the eOn displacement" in caplog.text
    assert search.records.handed_out() == 0
    # The reason is in the state, so amsel is not asked again, here or later.
    assert search.make_displacement() is None
    assert AmselSearch(holder, reactant, cfg).make_displacement() is None
    assert calls == [("select", "decaf_clustering")]


def test_a_used_up_plan_takes_the_eon_displacement(tmp_path, monkeypatch, caplog):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    search, holder, reactant, cfg = _search(tmp_path)
    # amsel plans 64 starts per active atom, whatever the budget.
    taken = _take(search, 128)
    assert len(taken) == 128
    for index, (_displaced, mode) in enumerate(taken):
        assert np.count_nonzero(np.abs(mode).sum(axis=1)) == 1, index
    assert search.records.handed_out() == 128
    with caplog.at_level("WARNING", logger="amsel"):
        assert search.make_displacement() is None
    reason = holder.info.get("amsel", "fallback")
    assert "ended after 128 starts on 2 active atoms" in reason
    assert caplog.text.count("uses the eOn displacement") == 1
    assert search.records.handed_out() == 128
    planned = len(calls)
    assert search.make_displacement() is None
    assert AmselSearch(holder, reactant, cfg).make_displacement() is None
    assert len(calls) == planned


def test_the_real_plan_of_two_atoms_ends(tmp_path):
    amsel = pytest.importorskip("amsel", reason="amsel is optional")
    search, holder, _reactant, _cfg = _search(tmp_path)
    try:
        amsel.plan_generic_directions(
            [(0.0, 0.0, 0.0)], active_mask=[True], seed=0, budget=1
        )
    except RuntimeError:
        pytest.skip("amsel without the direction cover")
    search._mask = [True, True]
    assert len(_take(search, 128)) == 128
    assert search.make_displacement() is None
    assert "ended after 128 starts" in holder.info.get("amsel", "fallback")


class _Displace:
    def make_displacement(self):
        return "eon structure", "eon mode"


def _explorer(search, config):
    explorer = MinModeExplorer.__new__(MinModeExplorer)
    explorer.config = config
    explorer.amsel_search = search
    explorer.displace = _Displace()
    explorer.state = search.state
    explorer.reactant = search.reactant
    return explorer


def _explorer_config(cfg):
    cfg.recycling_on = False
    cfg.kdb_on = False
    cfg.saddle_method = "min_mode"
    cfg.amsel_displacement = "direction_cover"
    return cfg


def test_the_explorer_marks_an_amsel_start_and_a_fallback_apart(tmp_path, monkeypatch):
    _amsel(monkeypatch, [False, True], [])
    search, holder, _reactant, cfg = _search(tmp_path)
    explorer = _explorer(search, _explorer_config(cfg))
    displacement, mode, kind = explorer.generate_displacement()
    assert kind == "amsel"
    assert np.allclose(mode[1], (0.0, 0.6, 0.8))
    holder.info.set("amsel", "fallback", "recombined")
    assert explorer.generate_displacement() == ("eon structure", "eon mode", "random")


def _client_explorer(search, cfg, root, submitted):
    explorer = ClientMinModeExplorer.__new__(ClientMinModeExplorer)
    explorer.__dict__.update(_explorer(search, cfg).__dict__)
    cfg.comm_job_buffer_size = 2
    cfg.comm_type = "local"
    cfg.process_search_known_saddles = False
    cfg.path_root = str(root)
    cfg.config_path = str(root / "config.ini")
    explorer.comm = SimpleNamespace(
        queued_search_count=lambda: 0,
        submit_jobs=lambda searches, invariants: submitted.extend(searches),
    )
    rows = []
    explorer.job_table = SimpleNamespace(add_row=rows.append, write=lambda: None)
    explorer.wuid = 0
    explorer.save_wuid = lambda: None
    explorer.nrecycled = 0
    return explorer, rows


@pytest.mark.parametrize(
    "user_config",
    [
        "[Main]\njob = akmc\n",
        "[Main]\njob = akmc\n[Saddle Search]\nclient_displace_type = load\n",
        # Config loading refuses this one. The job would still load the start.
        "[Main]\njob = akmc\n[Saddle Search]\nclient_displace_type = random\n",
    ],
)
def test_the_job_of_an_amsel_start_tells_the_client_to_load_it(
    tmp_path, monkeypatch, user_config
):
    _amsel(monkeypatch, [False, True], [])
    search, _holder, reactant, cfg = _search(tmp_path)
    root = tmp_path / "run"
    root.mkdir()
    (root / "pos.con").write_text("frame\n")
    (root / "config.ini").write_text(user_config)
    submitted = []
    explorer, rows = _client_explorer(search, _explorer_config(cfg), root, submitted)
    explorer.make_jobs()
    assert [row["type"] for row in rows] == ["amsel", "amsel"]
    assert len(submitted) == 2
    rows = search.records.records()
    assert [row["wuid"] for row in rows] == [0, 1]
    assert all(row["end"] is None for row in rows)
    for job, row in zip(submitted, rows):
        # The corpus holds the structure the client was sent.
        kept = io.loadcon(StringIO(search.records.start_text(row["wuid"])))
        sent_start = io.loadcon(StringIO(job["displacement.con"].getvalue()))
        assert np.allclose(kept.r, sent_start.r, atol=1e-12)
        assert row["start"]["atom"] == 1 and row["start"]["state"] == 3
        assert row["start"]["direction"] == [0.0, 0.6, 0.8]
    for job in submitted:
        sent = configparser.ConfigParser()
        sent.read_string(job["config.ini"].getvalue())
        assert sent["Saddle Search"]["client_displace_type"] == "load"
        assert sent["Main"]["job"] == "process_search"
        start = io.loadcon(StringIO(job["displacement.con"].getvalue()))
        direction = io.load_mode(StringIO(job["direction.dat"].getvalue()))
        assert np.allclose(direction[1], (0.0, 0.6, 0.8))
        assert np.allclose(direction[0], 0.0)
        # The file the client loads is the reactant moved along the amsel
        # direction by displace_magnitude, and nothing else.
        assert np.allclose(start.r - reactant.r, cfg.disp_magnitude * direction, atol=1e-6)


def test_the_job_of_a_fallback_start_keeps_the_user_configuration(
    tmp_path, monkeypatch
):
    _amsel(monkeypatch, [False, False], [], status="uniform_crystal")
    search, _holder, reactant, cfg = _search(tmp_path)
    root = tmp_path / "run"
    root.mkdir()
    (root / "pos.con").write_text("frame\n")
    (root / "config.ini").write_text("[Main]\njob = akmc\n")
    submitted = []
    explorer, rows = _client_explorer(search, _explorer_config(cfg), root, submitted)
    mode = np.zeros_like(reactant.r)
    mode[1, 0] = 1.0
    explorer.displace = SimpleNamespace(make_displacement=lambda: (reactant.copy(), mode))
    explorer.make_jobs()
    assert [row["type"] for row in rows] == ["random", "random"]
    sent = configparser.ConfigParser()
    sent.read_string(submitted[0]["config.ini"].getvalue())
    assert not sent.has_option("Saddle Search", "client_displace_type")
    assert "displacement.con" in submitted[0]


def test_the_server_side_search_of_an_amsel_start_is_loaded_too(tmp_path):
    cfg, _all, state, _product, _proc, reactant = _states(tmp_path)
    (tmp_path / "config.ini").write_text("[Main]\njob = akmc\n")
    cfg.config_path = str(tmp_path / "config.ini")
    for kind, expected in (("amsel", "load"), ("random", None)):
        search = ProcessSearch.__new__(ProcessSearch)
        search.config = cfg
        search.reactant = reactant
        search.displacement = reactant.copy()
        search.mode = np.ones_like(reactant.r)
        search.displacement_type = kind
        sent = configparser.ConfigParser()
        sent.read_string(search.start_search()["config.ini"].getvalue())
        got = sent.get("Saddle Search", "client_displace_type", fallback=None)
        assert got == expected


def test_a_fallback_start_leaves_no_record(tmp_path, monkeypatch):
    _amsel(monkeypatch, [False, False], [], status="uniform_crystal")
    search, _holder, reactant, cfg = _search(tmp_path)
    root = tmp_path / "run"
    root.mkdir()
    (root / "pos.con").write_text("frame\n")
    (root / "config.ini").write_text("[Main]\njob = akmc\n")
    explorer, _rows = _client_explorer(search, _explorer_config(cfg), root, [])
    mode = np.zeros_like(reactant.r)
    mode[1, 0] = 1.0
    explorer.displace = SimpleNamespace(make_displacement=lambda: (reactant.copy(), mode))
    explorer.make_jobs()
    assert search.records.handed_out() == 0
    assert search.records.records() == []


def test_the_outcome_kinds_follow_the_eon_termination():
    assert outcome_kind(0, True) == "connected"
    # A search that stopped on a known saddle is a find of that process.
    assert outcome_kind(23, True) == "connected"
    for budget in (3, 4, 5, 9, 15):
        assert outcome_kind(budget, False) == "non_converged"
    for other in (0, 6, 7, 8, 11, 18, 23):
        assert outcome_kind(other, False) == "failed"


def _amsel_result(state, saddle_x, energy_saddle, wuid):
    result = _result(state.get_reactant(), _atoms(saddle_x), _atoms(3.1), energy_saddle)
    result["type"] = "amsel"
    result["wuid"] = wuid
    result["results"]["termination_reason"] = 0
    return result


def test_a_registered_search_is_recorded_with_what_it_found(tmp_path):
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    records = SearchRecords(product)
    for wuid in (4, 5, 6):
        records.hand_out(wuid, _text(product.get_reactant()), atom=1, point=None)
    # wuid 4 finds a process, wuid 5 finds it again, wuid 6 fails.
    for wuid in (4, 5):
        before = product.get_proc_own_search_count()
        result = _amsel_result(product, 2.9, -0.3, wuid)
        product.add_process(result)
        assert register_search(product, result, before) is True
    before = product.get_proc_own_search_count()
    failed = _amsel_result(product, 2.9, -0.3, 6)
    failed["results"]["termination_reason"] = 5
    product.register_bad_saddle(failed)
    assert register_search(product, failed, before) is True
    rows = SearchRecords(product).records()
    assert [row["wuid"] for row in rows] == [4, 5, 6]
    first, again, lost = (row["end"] for row in rows)
    found = next(iter(product.get_proc_own_search_count()))
    assert first["kind"] == again["kind"] == "connected"
    assert first["process_id"] == again["process_id"] == found
    assert first["barrier"] == pytest.approx(product.procs[found]["barrier"])
    assert first["rate"] == pytest.approx(product.procs[found]["rate"])
    assert first["product"] == -1
    assert lost["kind"] == "non_converged" and lost["process_id"] is None
    assert lost["termination_reason"] == 5
    # A connected search keeps its saddle and the minimum beyond it.
    assert first["frames"] == ["saddle", "product"]
    saddle, beyond = (io.loadcon(StringIO(text)) for text in records.end_texts(4, 2))
    assert saddle.r[1, 0] == pytest.approx(2.9)
    assert beyond.r[1, 0] == pytest.approx(3.1)
    assert first["saddle_energy"] == pytest.approx(-0.3)
    assert first["product_energy"] == pytest.approx(-0.8)
    assert lost["frames"] == ["saddle"]
    # A result is recorded once, and only for a start of this state.
    assert register_search(product, failed, before) is False
    stray = _amsel_result(product, 2.9, -0.3, 99)
    assert register_search(product, stray, before) is False
    assert SearchRecords(product).handed_out() == 3


def test_a_saddle_eon_leaves_off_the_table_is_still_a_connected_search(tmp_path):
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    records = SearchRecords(product)
    records.hand_out(8, _text(product.get_reactant()), atom=1, point=None)
    before = product.get_proc_own_search_count()
    # Far above the thermal window: eOn registers no process for it.
    high = _amsel_result(product, 2.9, 5.0, 8)
    assert product.add_process(high) is None
    assert product.get_proc_own_search_count() == before
    assert register_search(product, high, before) is True
    end = records.records()[0]["end"]
    assert end["kind"] == "connected" and end["process_id"] is None
    assert end["saddle_energy"] == pytest.approx(5.0)
    assert end["barrier"] == pytest.approx(5.0 - product.get_energy())
    assert end["frames"] == ["saddle", "product"]


def test_the_records_come_back_in_work_unit_order(tmp_path):
    search, holder, reactant, _cfg = _search(tmp_path)
    for wuid in (12, 3, 40, 7):
        search.records.hand_out(wuid, _text(reactant), atom=wuid % 2, point=None)
    again = SearchRecords(holder)
    assert [row["wuid"] for row in again.records()] == [3, 7, 12, 40]
    assert [row["start"]["atom"] for row in again.records()] == [1, 1, 0, 0]


def test_a_start_cannot_be_handed_out_twice_for_one_work_unit(tmp_path):
    search, _holder, reactant, _cfg = _search(tmp_path)
    search.records.hand_out(2, _text(reactant), atom=0, point=None)
    with pytest.raises(Exception, match="already exists"):
        search.records.hand_out(2, _text(reactant), atom=1, point=None)
    assert search.records.handed_out() == 1
