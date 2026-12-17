"""Focused regression: eon-server CLI config path peel, staging, and dispatch."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import pytest

_LINEB = (
    "[Main]\njob = lineb\n[Potential]\npotential = morse_pt\n"
    "[Lineb]\ninitial_path = seed.con\nenergy = -0.55\n"
    "opt_tol = 0.01\nperp_tol = 0.01\nbeads = 0\nmolecular = false\n"
)


def test_positional_peel_movie_help_and_mixed_order():
    from eon.runner_cli import positional_config_args as peel

    p = "job.ini"
    assert peel(["-m", "processes,0,1", p, "-q"]) == [p]
    assert peel([p, "-m", "processes,0,1"]) == [p]
    assert peel(["--movie=dynamics", "-s", p]) == [p]
    assert peel(["-h", p]) == [p]
    assert peel(["--help"]) == []
    assert peel(["-qm", "dynamics", p]) == [p]
    assert peel(["--mov", "dynamics", "--", p]) == [p]


def test_main_absolute_and_relative_chdir(tmp_path, monkeypatch):
    srv = importlib.import_module("eon.server")

    job = tmp_path / "job"
    job.mkdir()
    cfg = job / "config.ini"
    cfg.write_text(_LINEB)
    (job / "seed.con").write_text("x\n")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    got = {}
    monkeypatch.setattr(
        srv,
        "_fallback_single_job",
        lambda c: got.update(cwd=str(Path.cwd()), path=c.config_path),
    )
    monkeypatch.setattr(sys, "argv", ["eon-server", str(cfg.resolve())])
    srv.main()
    assert Path(got["cwd"]) == job.resolve()
    assert Path(got["path"]) == cfg.resolve()

    got.clear()
    monkeypatch.chdir(elsewhere)
    monkeypatch.setattr(sys, "argv", ["eon-server", "../job/config.ini"])
    srv.main()
    assert Path(got["cwd"]) == job.resolve()


def test_stage_resolved_config_over_main_directory_conflict(tmp_path, monkeypatch):
    srv = importlib.import_module("eon.server")
    from eon import communicator

    root = tmp_path / "rootjob"
    root.mkdir()
    (root / "seed.con").write_text("x\n")
    (root / "config.ini").write_bytes(
        b"[Main]\njob = lineb\n[Potential]\npotential = lj\n"
    )
    other = tmp_path / "other"
    other.mkdir()
    resolved = (
        f"[Main]\njob = lineb\n[Potential]\npotential = morse_pt\n"
        f"[Paths]\nmain_directory = {root}\n"
        f"[Lineb]\ninitial_path = seed.con\nenergy = -0.55\n"
        f"opt_tol = 0.01\nperp_tol = 0.01\nbeads = 0\nmolecular = false\n"
    ).encode()
    (other / "config.ini").write_bytes(resolved)
    submitted = {}

    class Fake:
        def submit_jobs(self, data, _inv):
            submitted["raw"] = data[0]["config.ini"].getvalue().encode(
                "utf-8", errors="surrogateescape"
            )

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(communicator, "get_communicator", lambda _c: Fake())
    monkeypatch.setattr(sys, "argv", ["eon-server", str(other / "config.ini")])
    srv.main()
    assert submitted["raw"] == resolved


def test_programmatic_server_and_missing_config(tmp_path, monkeypatch):
    srv = importlib.import_module("eon.server")
    from eon.config import ConfigClass

    job = tmp_path / "job"
    job.mkdir()
    cfg = job / "config.ini"
    cfg.write_text(_LINEB + "[Paths]\nmain_directory = .\n")
    (job / "seed.con").write_text("x\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["eon-server", "/missing.ini"])
    pre = ConfigClass()
    pre.init(str(cfg))
    seen = {}
    monkeypatch.setattr(srv, "_fallback_single_job", lambda c: seen.update(id=id(c)))
    srv.server(pre)
    assert seen["id"] == id(pre)

    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.chdir(empty)
    monkeypatch.setattr(sys, "argv", ["eon-server"])
    with pytest.raises(SystemExit) as e:
        srv.main()
    assert e.value.code == 2


def test_akmc_shared_parser_owns_help(monkeypatch):
    from eon.runner_cli import make_runner_parser, positional_config_args

    argv = ["-h", "-m", "processes,0,1", "-s", "config.ini"]
    assert positional_config_args(argv) == ["config.ini"]
    monkeypatch.setattr(sys, "argv", ["eon-server", *argv])
    with pytest.raises(SystemExit) as e:
        make_runner_parser().parse_args()
    assert e.value.code == 0
