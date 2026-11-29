"""[amsel] displacement = direction_cover."""

import configparser
import sys
from io import StringIO
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

from eon import fileio as io
from eon.amsel_search import AmselSearch
from eon.explorer import ClientMinModeExplorer, MinModeExplorer, ProcessSearch
from tests.test_library_bodies import _states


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
    holder = SimpleNamespace(number=3, info=_Info())
    return AmselSearch(holder, reactant, cfg), holder, reactant, cfg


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
    assert holder.info.get("amsel", "directions_used") == 1


def test_a_second_process_resumes_the_plan(tmp_path, monkeypatch):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    search, holder, reactant, cfg = _search(tmp_path)
    for _ in range(3):
        search.make_displacement()
    again = AmselSearch(holder, reactant, cfg)
    _displaced, mode = again.make_displacement()
    assert holder.info.get("amsel", "directions_used") == 4
    assert np.allclose(mode[1], (0.0, 0.6, 0.8))


def test_the_plan_grows_past_its_first_chunk(tmp_path, monkeypatch):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    search, holder, _reactant, _cfg = _search(tmp_path)
    holder.info.set("amsel", "directions_used", 40)
    search.make_displacement()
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
    assert holder.info.get("amsel", "directions_used") is None
    # The reason is in the state, so amsel is not asked again, here or later.
    assert search.make_displacement() is None
    assert AmselSearch(holder, reactant, cfg).make_displacement() is None
    assert calls == [("select", "decaf_clustering")]


def test_a_used_up_plan_takes_the_eon_displacement(tmp_path, monkeypatch, caplog):
    calls = []
    _amsel(monkeypatch, [True, True], calls)
    search, holder, reactant, cfg = _search(tmp_path)
    # amsel plans 64 starts per active atom, whatever the budget.
    for index in range(128):
        displaced, mode = search.make_displacement()
        assert np.count_nonzero(np.abs(mode).sum(axis=1)) == 1, index
    assert holder.info.get("amsel", "directions_used") == 128
    with caplog.at_level("WARNING", logger="amsel"):
        assert search.make_displacement() is None
    reason = holder.info.get("amsel", "fallback")
    assert "ended after 128 starts on 2 active atoms" in reason
    assert caplog.text.count("uses the eOn displacement") == 1
    assert holder.info.get("amsel", "directions_used") == 128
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
    holder.info.set("amsel", "directions_used", 127)
    assert search.make_displacement() is not None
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
