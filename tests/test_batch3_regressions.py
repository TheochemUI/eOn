"""Regression tests for AS-KMC parallel-process keying and BasinHopping lazy table load."""

from pathlib import Path

from eon import askmc, fileio


class _DummyState:
    def __init__(self, number: int, path: Path, procs: dict):
        self.number = number
        self.path = str(path)
        self.procs = procs

    def load_process_table(self):
        return None


def test_askmc_register_transition_keeps_parallel_processes_distinct(tmp_path: Path):
    """Two distinct processes between the same (state_a, state_b) keep independent counts."""
    state_dir = tmp_path / "state0"
    state_dir.mkdir()
    askmc_dir = tmp_path / "askmc"
    askmc_dir.mkdir()

    procs = {
        10: {
            "saddle_energy": -10.0,
            "prefactor": 1e12,
            "product": 1,
            "product_energy": -11.0,
            "product_prefactor": 1e12,
            "barrier": 0.4,
            "rate": 1e5,
            "repeats": 0,
        },
        20: {
            "saddle_energy": -9.7,
            "prefactor": 1e12,
            "product": 1,
            "product_energy": -11.0,
            "product_prefactor": 1e12,
            "barrier": 0.7,
            "rate": 1e2,
            "repeats": 0,
        },
    }
    s0 = _DummyState(0, state_dir, procs)
    s1 = _DummyState(1, tmp_path / "state1", {})

    kmc = askmc.ASKMC(
        kT=0.05,
        states=None,
        confidence=0.95,
        alpha=1.5,
        gamma=2.0,
        barrier_test_on=False,
        connection_test_on=False,
        sb_recycling_on=False,
        path_root=str(askmc_dir),
        thermal_window=10.0,
        recycle_path=str(tmp_path / "recycle"),
    )

    kmc.register_transition(s0, s1, process_id=10)
    kmc.register_transition(s0, s1, process_id=10)
    kmc.register_transition(s0, s1, process_id=20)

    mod = kmc.get_modified_process_table(s0)
    assert set(mod.keys()) == {10, 20}
    assert mod[10]["view_count"] == 2
    assert mod[20]["view_count"] == 1


def test_table_len_triggers_lazy_load_from_disk(tmp_path: Path):
    """len(Table) loads existing rows from disk even before rows is accessed."""
    table_path = tmp_path / "energy_table"
    t_write = fileio.Table(str(table_path), ["step", "energy"])
    t_write.add_row({"step": 0, "energy": -12.5})
    t_write.write()

    t_read = fileio.Table(str(table_path), ["step", "energy"])
    assert t_read.rows == []
    assert len(t_read) == 1
    assert t_read.get_row("step", 0)["energy"] == -12.5
