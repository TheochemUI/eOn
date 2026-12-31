"""The exit status of the server says whether its clients finished their jobs."""

from __future__ import annotations

import logging
import os
import subprocess
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from eon import communicator_inprocess as inprocess
from eon.communicator import Local

REPO = Path(__file__).resolve().parents[1]

# Fails in the job directories named in $FAILING.
CLIENT = """#!/bin/sh
case " $FAILING " in
  *" ${PWD##*/} "*) echo "no such potential" >&2; exit 1 ;;
esac
echo "0 termination_reason" > results.dat
"""


def _client(tmp_path):
    client = tmp_path / "client.sh"
    client.write_text(CLIENT)
    client.chmod(0o755)
    return client


# A minimization is one client job in the directory "output". Basin hopping
# hands out num_jobs of them, numbered from 0.
@pytest.mark.parametrize(
    ("job", "failing", "status"),
    [
        ("minimization", "output", 1),
        ("minimization", "", 0),
        ("basin_hopping", "0 1", 1),
        ("basin_hopping", "0", 0),
        ("basin_hopping", "", 0),
    ],
)
def test_server_status_follows_its_clients(tmp_path, job, failing, status):
    _client(tmp_path)
    (tmp_path / "pos.con").write_text("the client does not read this\n")
    (tmp_path / "config.ini").write_text(
        f"[Main]\njob = {job}\nrandom_seed = 1\n"
        "[Potential]\npotential = lj\n"
        "[Communicator]\ntype = local\nclient_path = ./client.sh\nnum_jobs = 2\n"
    )
    path = os.pathsep.join(filter(None, [str(REPO), os.environ.get("PYTHONPATH")]))
    proc = subprocess.run(
        [sys.executable, "-m", "eon.server", "config.ini"],
        cwd=tmp_path,
        env={**os.environ, "PYTHONPATH": path, "FAILING": failing},
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert proc.returncode == status, proc.stdout + proc.stderr
    assert ("no client finished its job" in proc.stderr) == (status == 1)
    assert ("no such potential" in proc.stderr) == bool(failing)


def test_a_client_is_checked_once(tmp_path, monkeypatch, caplog):
    monkeypatch.setenv("FAILING", "0_1")
    config = SimpleNamespace(path_pot="", debug_keep_all_results=False)
    comm = Local(tmp_path / "scratch", str(_client(tmp_path)), 3, 1, config=config)
    with caplog.at_level(logging.INFO, logger="communicator"):
        comm.submit_jobs([{"id": "0_0"}, {"id": "0_1"}], {})
        comm.submit_jobs([{"id": "0_2"}], {})
    checked = [
        record.getMessage()
        for record in caplog.records
        if record.getMessage().lower().startswith(("job finished", "job failed"))
    ]
    assert len(checked) == 3, checked
    assert (comm.jobs_finished, comm.jobs_failed) == (2, 1)


def test_an_exception_in_process_is_a_failed_job(tmp_path, monkeypatch):
    bridge = ModuleType("pyeonclient.bridge")
    bridge.structure_to_matter = lambda *args: SimpleNamespace()
    bridge.matter_to_structure = lambda matter: None
    monkeypatch.setitem(sys.modules, "pyeonclient.bridge", bridge)
    client = SimpleNamespace(
        JobType=SimpleNamespace(Minimization="minimization"),
        make_potential=lambda params: None,
    )
    monkeypatch.setattr(inprocess, "_require_pyeonclient", lambda: client)
    monkeypatch.setattr(
        inprocess, "_params_from_invariants", lambda pc, invariants: SimpleNamespace()
    )
    monkeypatch.setattr(
        inprocess, "_structure_from_job", lambda job, invariants: object()
    )

    def fail(*args, **kwargs):
        raise RuntimeError("no such potential")

    monkeypatch.setattr(inprocess, "_run_inprocess_job", fail)
    comm = inprocess.LocalInProcess(tmp_path / "scratch", config=object())
    with pytest.raises(RuntimeError, match="no such potential"):
        comm.submit_jobs([{"id": "0_0"}], {})
    assert (comm.jobs_finished, comm.jobs_failed) == (0, 1)
