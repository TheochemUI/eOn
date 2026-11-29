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


def _amsel(monkeypatch, mask, calls, status="localized_defects", points=64, kick=0.0):
    """An amsel whose cover gives each active atom ``points`` arms in turn."""
    module = ModuleType("amsel")

    def select_active_atoms(positions, cell, **kwargs):
        calls.append(("select", kwargs["rule"]))
        return SimpleNamespace(
            mask=mask, status=status, cluster_method="decaf"
        )

    def record(atom, point, kind, **fields):
        return SimpleNamespace(atom=atom, point=point, kind=kind, **fields)

    def next_search_start(positions, records, *, active_mask, cell_matrix, seed, energy):
        calls.append(("plan", seed, [(r.atom, r.point, r.kind) for r in records]))
        atoms = [i for i, m in enumerate(active_mask) if m]
        taken = {(r.atom, r.point) for r in records}
        for point in range(points):
            for atom in atoms:
                if (atom, point) in taken:
                    continue
                mode = np.zeros((len(positions), 3))
                mode[atom] = (0.0, 0.6, 0.8)
                # The seed of an arm also moves the neighbours of its centre.
                mode[(atom + 1) % len(positions)] += (kick, 0.0, 0.0)
                mode /= np.linalg.norm(mode)
                return SimpleNamespace(
                    atom=atom, point=point, direction=(0.0, 0.6, 0.8), mode=mode.tolist()
                )
        return None

    def search_confidence(positions, records, *, active_mask, cell_matrix, seed, energy, eps, alpha):
        calls.append(("score", seed, eps, alpha, [(r.atom, r.point, r.kind) for r in records]))
        atoms = [i for i, m in enumerate(active_mask) if m]
        done = [r for r in records if r.kind != "pending"]
        for r in done:
            # A saddle off the table has no rate; any other rate is positive.
            if r.kind == "connected" and r.rate is not None and not r.rate > 0.0:
                raise ValueError("connected record with a rate that is not positive")
        # The share of arms tried on the least searched atom.
        tried = min(sum(1 for r in done if r.atom == atom) for atom in atoms) / points
        return SimpleNamespace(
            confidence=tried, worst_p_missed=1.0 - tried, mean_p_missed=1.0 - tried, atoms=()
        )

    module.select_active_atoms = select_active_atoms
    module.SearchRecord = record
    module.next_search_start = next_search_start
    module.search_confidence = search_confidence
    monkeypatch.setitem(sys.modules, "amsel", module)


def _search(tmp_path):
    cfg, _all, state, _product, _proc, _reactant = _states(tmp_path)
    cfg.amsel_active_atoms = "decaf_clustering"
    cfg.amsel_direction_seed = 5
    cfg.disp_magnitude = 0.1
    reactant = state.get_reactant()
    home = tmp_path / "states" / "3"
    home.mkdir(parents=True, exist_ok=True)
    holder = SimpleNamespace(
        number=3, info=_Info(), path=str(home), get_energy=lambda: -1.0
    )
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
        search.hand_out(wuid, start[0])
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
    # The seed is direction_seed plus the state number, and no record exists.
    assert calls[1] == ("plan", 8, [])
    # Planning a start records nothing. The record is made with the job.
    assert search.records.handed_out() == 0
    search.hand_out(7, displaced)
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
    # The fourth start follows from the three on record, not from a counter.
    assert calls[-1] == ("plan", 8, [(0, 0, "pending"), (1, 0, "pending"), (0, 1, "pending")])
    arms = [(row["start"]["atom"], row["start"]["point"]) for row in again.records.records()]
    assert arms == [(0, 0), (1, 0), (0, 1), (1, 1)]


def test_the_push_is_the_seed_of_the_arm_over_all_atoms(tmp_path, monkeypatch):
    _amsel(monkeypatch, [False, True], [], kick=0.5)
    search, _holder, reactant, cfg = _search(tmp_path)
    displaced, mode = search.make_displacement()
    # Atom 1 is the centre. Atom 0 is kicked with it.
    assert np.linalg.norm(mode) == pytest.approx(1.0)
    assert np.linalg.norm(mode[0]) > 0.0 and np.linalg.norm(mode[1]) > 0.0
    assert np.allclose(mode[1] / np.linalg.norm(mode[1]), (0.0, 0.6, 0.8))
    moved = displaced.r - reactant.r
    assert np.allclose(moved, cfg.disp_magnitude * mode)
    assert np.linalg.norm(moved) == pytest.approx(cfg.disp_magnitude)
    search.hand_out(0, displaced)
    start = search.records.records()[0]["start"]
    assert (start["atom"], start["point"]) == (1, 0)
    assert start["direction"] == [0.0, 0.6, 0.8]


def test_the_plan_is_asked_with_what_each_search_ended_on(tmp_path, monkeypatch):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    _cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    cfg = _cfg
    cfg.amsel_active_atoms = "decaf_clustering"
    cfg.amsel_direction_seed = 5
    cfg.disp_magnitude = 0.1
    search = AmselSearch(product, product.get_reactant(), cfg)
    _take(search, 3, first_wuid=4)
    # wuid 4 lands on a process, wuid 5 runs out of iterations, wuid 6 is out.
    before = product.get_proc_own_search_count()
    found = _amsel_result(product, 2.9, -0.3, 4)
    product.add_process(found)
    register_search(product, found, before)
    before = product.get_proc_own_search_count()
    lost = _amsel_result(product, 2.9, -0.3, 5)
    lost["results"]["termination_reason"] = 5
    product.register_bad_saddle(lost)
    register_search(product, lost, before)

    seen = []
    amsel = sys.modules["amsel"]
    plain = amsel.next_search_start

    def keep(positions, records, **kwargs):
        seen.extend(records)
        seen.append(kwargs["energy"])
        return plain(positions, records, **kwargs)

    amsel.next_search_start = keep
    start = AmselSearch(product, product.get_reactant(), cfg).make_displacement()
    assert start is not None
    first, second, third, energy = seen
    assert energy == pytest.approx(product.get_energy())
    assert (first.atom, first.point, first.kind) == (0, 0, "connected")
    # Saddle and far minimum come from the process eOn registered.
    assert np.asarray(first.saddle)[1, 0] == pytest.approx(2.9)
    assert np.asarray(first.product)[1, 0] == pytest.approx(3.1)
    assert np.asarray(first.saddle).shape == np.asarray(product.get_reactant().r).shape
    assert first.saddle_energy == pytest.approx(-0.3)
    assert first.product_energy == pytest.approx(-0.8)
    assert first.force_calls == 7
    assert (second.atom, second.point, second.kind) == (1, 0, "non_converged")
    assert "5" in second.reason
    assert (third.atom, third.point, third.kind) == (0, 1, "pending")
    # The fourth start is the next free arm.
    assert calls[-1][2][-1] == (0, 1, "pending")


def test_a_record_without_a_cover_point_cannot_be_replayed(tmp_path, monkeypatch):
    _amsel(monkeypatch, [True, True], [])
    search, _holder, reactant, _cfg = _search(tmp_path)
    search.records.hand_out(0, reactant, [0], atom=0, point=None)
    with pytest.raises(RuntimeError, match="names no cover point"):
        search.make_displacement()


def test_an_amsel_that_cannot_plan_from_records_is_refused(tmp_path, monkeypatch):
    _amsel(monkeypatch, [True, True], [])
    monkeypatch.delattr(sys.modules["amsel"], "next_search_start")
    search, *_rest = _search(tmp_path)
    with pytest.raises(RuntimeError, match="next_search_start"):
        search.make_displacement()


def test_a_state_without_an_active_atom_takes_the_eon_displacement(
    tmp_path, monkeypatch, caplog
):
    calls = []
    _amsel(monkeypatch, [False, False], calls, status="uniform_crystal")
    search, holder, reactant, cfg = _search(tmp_path)
    with caplog.at_level("WARNING", logger="amsel"):
        assert search.make_displacement() is None
    reason = search.records.fallback()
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
    reason = search.records.fallback()
    assert "no arm left after 128 starts on 2 active atoms" in reason
    assert caplog.text.count("uses the eOn displacement") == 1
    assert search.records.handed_out() == 128
    planned = len(calls)
    assert search.make_displacement() is None
    assert AmselSearch(holder, reactant, cfg).make_displacement() is None
    assert len(calls) == planned


def test_the_real_cover_of_two_atoms_runs_out(tmp_path):
    amsel = pytest.importorskip("amsel", reason="amsel is optional")
    if not hasattr(amsel, "next_search_start"):
        pytest.skip("amsel without next_search_start")
    if not amsel.direction_cover_available():
        pytest.skip("amsel without the direction cover")
    search, holder, reactant, _cfg = _search(tmp_path)
    search._mask = [True, True]
    taken = _take(search, 1000)
    arms = [(r["start"]["atom"], r["start"]["point"]) for r in search.records.records()]
    assert len(taken) == len(arms) == len(set(arms)) > 2
    assert {atom for atom, _point in arms} == {0, 1}
    # Each start is the reactant pushed by displace_magnitude along a unit mode.
    for displaced, mode in taken[:8]:
        assert np.linalg.norm(mode) == pytest.approx(1.0)
        assert np.linalg.norm(displaced.r - reactant.r) == pytest.approx(0.1)
    assert search.make_displacement() is None
    assert f"no arm left after {len(arms)} starts" in search.records.fallback()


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
    search.records.set_fallback("recombined", search.reactant)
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
        start = row["start"]
        assert start["atom"] == 1 and start["state"] == 3
        assert start["direction"] == [0.0, 0.6, 0.8]
        # The record holds the atoms the push moves and the push. The
        # structure the client was sent is the reactant plus that push.
        assert start["atoms"] == [1]
        kept = io.loadcon(StringIO(search.records.frame_text(row["wuid"])))
        sent_start = io.loadcon(StringIO(job["displacement.con"].getvalue()))
        assert len(kept) == 1
        assert np.allclose(kept.r[0], sent_start.r[1], atol=1e-12)
        rebuilt = reactant.r.copy()
        for atom, x, y, z in start["mode"]:
            rebuilt[atom] += start["magnitude"] * np.array((x, y, z))
        assert np.allclose(rebuilt, sent_start.r, atol=1e-12)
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
        records.hand_out(wuid, product.get_reactant(), [1], atom=1, point=None)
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
    # A connected search names its process. The saddle and the minimum
    # beyond it are the ones eOn keeps with that process, and the record
    # holds no copy of either: its frame is the atoms the push moved.
    assert first["atoms"] == [1]
    kept = io.loadcon(StringIO(records.frame_text(4, end=True)))
    assert len(kept) == 1 and kept.r[0, 0] == pytest.approx(2.9)
    assert product.get_process_saddle(found).r[1, 0] == pytest.approx(2.9)
    assert product.get_process_product(found).r[1, 0] == pytest.approx(3.1)
    assert first["saddle_energy"] == pytest.approx(product.procs[found]["saddle_energy"])
    assert first["product_energy"] == pytest.approx(product.procs[found]["product_energy"])
    assert "retained" not in first and "retained" not in lost
    # Two 2-atom states would fit in one start frame of the old layout.
    assert len(records.frame_text(4)) < 600 and len(records.frame_text(4, end=True)) < 900
    # A result is recorded once, and only for a start of this state.
    assert register_search(product, failed, before) is False
    stray = _amsel_result(product, 2.9, -0.3, 99)
    assert register_search(product, stray, before) is False
    assert SearchRecords(product).handed_out() == 3


def test_a_saddle_eon_leaves_off_the_table_is_a_connected_search_with_no_exit(tmp_path):
    cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    records = SearchRecords(product)
    records.hand_out(8, product.get_reactant(), [1], atom=1, point=None)
    before = product.get_proc_own_search_count()
    # Far above the thermal window: eOn registers no process and keeps no
    # file of it. The direction led to a saddle all the same.
    high = _amsel_result(product, 2.9, 5.0, 8)
    assert product.add_process(high) is None
    assert product.get_proc_own_search_count() == before
    assert register_search(product, high, before) is True
    end = records.records()[0]["end"]
    assert end["kind"] == "connected" and end["off_table"] is True
    assert end["process_id"] is None and "rate" not in end
    assert end["saddle_energy"] == pytest.approx(5.0)
    assert end["product_energy"] == pytest.approx(-0.8)
    assert end["barrier"] == pytest.approx(5.0 - product.get_energy())
    # eOn has no file of it, so the moved atoms of the saddle and of the far
    # minimum ride on the record: two small frames.
    assert end["frames"] == ["saddle", "far minimum"] and end["atoms"] == [1]
    saddle = io.loadcon(StringIO(records.frame_text(8, end=True, frame=0)))
    beyond = io.loadcon(StringIO(records.frame_text(8, end=True, frame=1)))
    assert len(saddle) == len(beyond) == 1
    assert saddle.r[0, 0] == pytest.approx(2.9) and beyond.r[0, 0] == pytest.approx(3.1)
    # A search whose budget ran out found nothing; with keep_bad_saddles eOn
    # keeps its files and the record says where.
    cfg.debug_keep_bad_saddles = True
    records.hand_out(9, product.get_reactant(), [1], atom=1, point=None)
    lost = _amsel_result(product, 2.9, -0.3, 9)
    lost["results"]["termination_reason"] = 5
    product.register_bad_saddle(lost, store=False)
    assert register_search(product, lost, before) is True
    end = records.records()[1]["end"]
    assert end["kind"] == "non_converged" and "off_table" not in end
    assert end["frames"] == ["end"]
    assert end["retained"] == str(product.bad_procdata_path)


def test_the_records_come_back_in_work_unit_order(tmp_path):
    search, holder, reactant, _cfg = _search(tmp_path)
    for wuid in (12, 3, 40, 7):
        search.records.hand_out(wuid, reactant, [wuid % 2], atom=wuid % 2, point=None)
    again = SearchRecords(holder)
    assert [row["wuid"] for row in again.records()] == [3, 7, 12, 40]
    assert [row["start"]["atom"] for row in again.records()] == [1, 1, 0, 0]


def test_a_start_cannot_be_handed_out_twice_for_one_work_unit(tmp_path):
    search, _holder, reactant, _cfg = _search(tmp_path)
    search.records.hand_out(2, reactant, [0], atom=0, point=None)
    with pytest.raises(Exception, match="already exists"):
        search.records.hand_out(2, reactant, [1], atom=1, point=None)
    assert search.records.handed_out() == 1


def _coverage_state(tmp_path, monkeypatch, mask=(True, True), points=4, status="localized_defects"):
    calls = []
    _amsel(monkeypatch, list(mask), calls, points=points, status=status)
    cfg, _all, _state, product, _proc, _reactant = _states(tmp_path)
    cfg.amsel_active_atoms = "decaf_clustering"
    cfg.amsel_direction_seed = 5
    cfg.disp_magnitude = 0.1
    cfg.amsel_relevant_rate_share = 0.02
    cfg.amsel_category_alpha = 0.5
    cfg.akmc_confidence_scheme = "amsel"
    cfg.amsel_state_confidence = "coverage"
    cfg.amsel_displacement = "direction_cover"
    return cfg, product, calls


def _run_search(search, product, wuid, saddle_x=2.9, energy=-0.3, termination=0):
    (_displaced, _mode), = _take(search, 1, first_wuid=wuid)
    before = product.get_proc_own_search_count()
    result = _amsel_result(product, saddle_x, energy, wuid)
    result["results"]["termination_reason"] = termination
    if termination == 0:
        product.add_process(result)
    else:
        product.register_bad_saddle(result)
    register_search(product, result, before)


def test_the_coverage_confidence_of_a_state_follows_its_records(tmp_path, monkeypatch):
    cfg, product, calls = _coverage_state(tmp_path, monkeypatch)
    # Just entered: the reverse of the entry process is on the table, no
    # search of this state has returned, and the score says so.
    assert product.get_confidence() == 0.0
    assert calls[-1] == ("score", 5 + product.number, 0.02, 0.5, [])
    search = AmselSearch(product, product.get_reactant(), cfg)
    seen = []
    for wuid in range(10, 18):
        _run_search(search, product, wuid)
        seen.append(product.get_confidence())
    # Two atoms, four arms each: every pair of searches adds an arm to both.
    assert seen == [0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0]
    scored = [call for call in calls if call[0] == "score"]
    assert scored[-1][4] == [(a, p, "connected") for p in range(4) for a in (0, 1)]


def test_a_pending_and_a_failed_search_reach_the_score_as_they_are(tmp_path, monkeypatch):
    cfg, product, calls = _coverage_state(tmp_path, monkeypatch)
    search = AmselSearch(product, product.get_reactant(), cfg)
    _run_search(search, product, 10)
    _run_search(search, product, 11, termination=5)
    _take(search, 1, first_wuid=12)
    product.get_confidence()
    assert calls[-1][4] == [(0, 0, "connected"), (1, 0, "non_converged"), (0, 1, "pending")]


def test_the_score_is_asked_once_per_change_of_the_records(tmp_path, monkeypatch):
    cfg, product, calls = _coverage_state(tmp_path, monkeypatch)
    search = AmselSearch(product, product.get_reactant(), cfg)
    _run_search(search, product, 10)

    def scores():
        return sum(1 for call in calls if call[0] == "score")

    product.get_confidence()
    asked = scores()
    for _ in range(5):
        product.get_confidence()
    assert scores() == asked
    _run_search(search, product, 11)
    product.get_confidence()
    assert scores() == asked + 1


def test_a_saddle_off_the_table_reaches_the_plan_and_the_score_as_connected(
    tmp_path, monkeypatch
):
    cfg, product, calls = _coverage_state(tmp_path, monkeypatch)
    search = AmselSearch(product, product.get_reactant(), cfg)
    _run_search(search, product, 10, energy=5.0)
    seen = []
    amsel = sys.modules["amsel"]
    plain = amsel.search_confidence

    def keep(positions, records, **kwargs):
        seen.extend(records)
        return plain(positions, records, **kwargs)

    amsel.search_confidence = keep
    product.get_confidence()
    assert calls[-1][4] == [(0, 0, "connected")]
    (record,) = seen
    # No rate: the saddle is a direction that led somewhere and no exit.
    assert record.rate is None
    assert record.saddle_energy == pytest.approx(5.0)
    # The moved atom of the saddle and of the far minimum, every other atom
    # where the state has it.
    reactant = product.get_reactant().r
    saddle, beyond = np.asarray(record.saddle), np.asarray(record.product)
    assert saddle.shape == beyond.shape == reactant.shape
    assert saddle[1, 0] == pytest.approx(2.9) and beyond[1, 0] == pytest.approx(3.1)
    assert np.array_equal(saddle[0], reactant[0]) and np.array_equal(beyond[0], reactant[0])


def test_a_state_with_no_active_atom_is_scored_as_eon_scores_it(tmp_path, monkeypatch):
    cfg, product, calls = _coverage_state(
        tmp_path, monkeypatch, mask=(False, False), status="uniform_crystal"
    )
    # No cover, so no coverage: amsel is not asked to score it.
    assert product.get_confidence() == 0.0
    assert not [call for call in calls if call[0] == "score"]
    assert "no free active atom" in SearchRecords(product).fallback()
    # Searched with the eOn displacement, it gains confidence the eOn way.
    for wuid in (30, 31, 32):
        result = _amsel_result(product, 2.9, -0.3, wuid)
        result["type"] = "random"
        product.add_process(result)
    cfg.akmc_confidence_scheme = "new"
    expected = product.get_confidence()
    cfg.akmc_confidence_scheme = "amsel"
    assert expected > 0.0
    assert product.get_confidence() == expected


def test_an_amsel_that_cannot_score_records_is_refused(tmp_path, monkeypatch):
    cfg, product, _calls = _coverage_state(tmp_path, monkeypatch)
    monkeypatch.delattr(sys.modules["amsel"], "search_confidence")
    with pytest.raises(RuntimeError, match="search_confidence"):
        product.get_confidence()


def test_the_reason_a_state_takes_no_amsel_start_is_in_its_records(tmp_path, monkeypatch):
    _amsel(monkeypatch, [False, False], [], status="uniform_crystal")
    search, holder, reactant, cfg = _search(tmp_path)
    assert search.records.fallback() is None
    assert search.make_displacement() is None
    reason = SearchRecords(holder).fallback()
    assert "no free active atom" in reason
    # The state info file holds nothing of amsel.
    assert holder.info == {}
    # The reason is kept once: a second one does not replace it.
    search.records.set_fallback("something else", reactant)
    assert SearchRecords(holder).fallback() == reason
    # It is a record of its own kind and no start.
    assert search.records.handed_out() == 0 and search.records.records() == []


def test_the_push_reads_back_from_the_record_bit_for_bit(tmp_path, monkeypatch):
    _amsel(monkeypatch, [False, True], [], kick=1.0 / 3.0)
    search, holder, reactant, cfg = _search(tmp_path)
    cfg.disp_magnitude = 0.1 + 0.2  # 0.30000000000000004
    displaced, mode = search.make_displacement()
    search.hand_out(0, displaced)
    start = SearchRecords(holder).records()[0]["start"]
    assert start["magnitude"] == cfg.disp_magnitude
    assert [row[0] for row in start["mode"]] == [0, 1]
    back = np.zeros_like(mode)
    for atom, x, y, z in start["mode"]:
        back[atom] = (x, y, z)
    # Equal as numbers, not within a tolerance.
    assert np.array_equal(back, mode)
    assert np.array_equal(reactant.r + start["magnitude"] * back, displaced.r)


def test_a_server_stopped_before_the_start_is_recorded_plans_it_again(tmp_path, monkeypatch):
    _amsel(monkeypatch, [True, True], [])
    search, holder, reactant, cfg = _search(tmp_path)
    planned = search.make_displacement(0)
    # Stopped here: no record, and the work-unit counter was never written.
    again = AmselSearch(holder, reactant, cfg)
    assert again.records.handed_out() == 0
    _displaced, mode = again.make_displacement(0)
    assert np.array_equal(mode, planned[1])
    again.hand_out(0, _displaced)
    assert again.records.handed_out() == 1


def test_a_server_stopped_after_the_start_is_recorded_sends_that_start(
    tmp_path, monkeypatch, caplog
):
    calls = []
    _amsel(monkeypatch, [True, True], calls, kick=0.25)
    search, holder, reactant, cfg = _search(tmp_path)
    _take(search, 2)
    displaced, mode = search.make_displacement(2)
    search.hand_out(2, displaced)
    # Stopped here: the record of work unit 2 is on disk, its job was never
    # submitted, and the counter on disk still says 2.
    again = AmselSearch(holder, reactant, cfg)
    asked = len(calls)
    with caplog.at_level("WARNING", logger="amsel"):
        resumed, resumed_mode = again.make_displacement(2)
    assert "recorded and not sent" in caplog.text
    # The same start, from the record, with no new plan and no second arm.
    assert np.array_equal(resumed_mode, mode)
    assert np.array_equal(resumed.r, displaced.r)
    assert len(calls) == asked
    again.hand_out(2, resumed)
    assert again.records.handed_out() == 3
    arms = [(r["start"]["atom"], r["start"]["point"]) for r in again.records.records()]
    assert len(set(arms)) == 3
    # The next work unit is planned as usual, past the three on record.
    _fresh, _mode = again.make_displacement(3)
    assert calls[-1][2] == [(a, p, "pending") for a, p in arms]


def test_a_server_stopped_before_a_result_is_recorded_keeps_the_arm_out(tmp_path, monkeypatch):
    cfg, product, calls = _coverage_state(tmp_path, monkeypatch)
    search = AmselSearch(product, product.get_reactant(), cfg)
    _run_search(search, product, 10)
    # Work unit 11 comes back and eOn registers the process it found. The
    # server stops before the end of the search is recorded.
    _take(search, 1, first_wuid=11)
    result = _amsel_result(product, 3.3, -0.2, 11)
    assert product.add_process(result) is not None
    again = AmselSearch(product, product.get_reactant(), cfg)
    rows = again.records.records()
    assert [row["wuid"] for row in rows] == [10, 11]
    assert rows[0]["end"]["kind"] == "connected" and rows[1]["end"] is None
    # The corpus reads, the arm of work unit 11 is not planned again, and
    # the score counts it as out: lower, never higher, than with its result.
    _displaced, _mode = again.make_displacement(12)
    taken = calls[-1][2]
    assert taken == [(0, 0, "connected"), (1, 0, "pending")]
    assert (again._arm["atom"], again._arm["point"]) not in [(0, 0), (1, 0)]
    assert product.get_confidence() == 0.0
    assert [call for call in calls if call[0] == "score"][-1][4] == taken


def test_a_record_goes_through_readcon_and_keeps_its_atoms(tmp_path):
    """The record is frame metadata; readcon builds, writes and reads it."""
    import readcon

    from eon.amsel_records import _record_of, subset_text

    cfg, _all, state, _product, _proc, _reactant = _states(tmp_path)
    full = state.get_reactant().copy()
    # Atom 0 fixed along x and z only, atom 1 free.
    full.free = np.array([[0.0, 1.0, 0.0], [1.0, 1.0, 1.0]])
    record = {"atom": 1, "mode": [[1, 0.1 + 0.2, -1.0 / 3.0, 2.0**-40]], "kind": "pending"}
    for rows in ([0], [1], [0, 1], [1, 0]):
        text = subset_text(full, rows, record)
        assert _record_of(text) == record
        frame = readcon.read_con_string(text)[0]
        assert "eon_search" in frame.metadata and len(frame.atoms) == len(rows)
        back = io.loadcon(StringIO(text))
        # eOn reads the atoms back in id order, with what they had.
        order = sorted(rows)
        assert np.array_equal(back.r, full.r[order])
        assert np.array_equal(back.free, full.free[order])
        assert list(back.names) == [full.names[row] for row in order]
        assert list(back.atom_ids) == list(full.ids_or_sequential()[order])
        assert np.array_equal(back.box, full.box)
    with pytest.raises(ValueError, match="without a search record"):
        _record_of(_text(full))
