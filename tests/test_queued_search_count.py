"""queued_search_count uses the communicator's own bundle size."""

import os
import sys
from types import ModuleType, SimpleNamespace

from eon.communicator import MPI, Communicator


class _FakeComm:
    bundle_size = 4

    def get_queue_size(self):
        return 3

    def get_number_in_progress(self):
        return 2

    queued_search_count = Communicator.queued_search_count
    in_progress_search_count = Communicator.in_progress_search_count


def test_queued_search_count_uses_frozen_bundle_size():
    assert _FakeComm().queued_search_count() == 12


def test_in_progress_search_count_uses_frozen_bundle_size():
    assert _FakeComm().in_progress_search_count() == 8


def test_mpi_buffer_size_scales_with_bundle_size(tmp_path, monkeypatch):
    ready_ranks = {3, 4}

    class _FakeWorld:
        def Iprobe(self, rank, tag=1):
            return rank in ready_ranks

    mpi_pkg = ModuleType("mpi4py")
    mpi_sub = ModuleType("mpi4py.MPI")
    mpi_sub.COMM_WORLD = _FakeWorld()
    mpi_pkg.MPI = mpi_sub
    monkeypatch.setitem(sys.modules, "mpi4py", mpi_pkg)
    monkeypatch.setitem(sys.modules, "mpi4py.MPI", mpi_sub)
    monkeypatch.setenv("EON_CLIENT_RANKS", os.pathsep.join(["1", "2", "3", "4"]))

    cfg = SimpleNamespace(comm_job_buffer_size=1)
    comm = MPI(str(tmp_path / "scratch"), bundle_size=3, config=cfg)
    assert cfg.comm_job_buffer_size == 12
    assert comm.get_queue_size() == 2
    assert comm.queued_search_count() == 6
    assert max(cfg.comm_job_buffer_size - comm.queued_search_count(), 0) == 6
