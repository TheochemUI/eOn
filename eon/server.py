#!/usr/bin/env python
"""CPython AKMC / server dispatcher.

Entry points:
  python -m eon.server
  python -m eon
  eon-server   (console script → eon.server:main)
"""

from __future__ import annotations

import shutil
import sys
from io import StringIO
from pathlib import Path
from typing import Callable

from eon.config import ConfigClass
from eon.runner_cli import positional_config_args


def select_job_runner(job: str) -> Callable[[ConfigClass], None] | None:
    """Return the registered server runner for *job*, or None for fallback.

    Job modules are imported lazily so ``import eon.server`` stays light and
    does not require the full AKMC stack until a job is actually selected.
    """
    key = job.strip().lower()
    if key == "akmc":
        from eon import akmc

        return akmc.main
    if key in ("parallel_replica", "unbiased_parallel_replica"):
        from eon import parallelreplica

        return parallelreplica.main
    if key == "basin_hopping":
        from eon import basinhopping

        return basinhopping.main
    if key == "escape_rate":
        from eon import escaperate

        return escaperate.main
    return None


def _cli_config_args(argv: list[str] | None = None) -> list[str]:
    """Positional config paths for ``init_from_cli``; leaves ``sys.argv`` intact."""
    return positional_config_args(sys.argv[1:] if argv is None else argv)


def _warn_pos_con_in_potfiles(config: ConfigClass) -> None:
    fnames = [p.name for p in Path(config.path_pot).glob("*")]
    if "pos.con" in fnames:
        print(
            "WARNING: pos.con found in potfiles path. Are you sure you want this? "
            "It will overwrite the pos.con in the calculation directory when your "
            "jobs are being run."
        )


def _fallback_single_job(config: ConfigClass) -> None:
    """Submit the job directory as one client job via communicator."""
    from eon import communicator

    config.path_scratch = config.path_root
    comm = communicator.get_communicator(config)

    root = Path(config.path_root)
    job: dict = {}
    for path in root.iterdir():
        if not path.is_file():
            continue
        name = path.name
        if len(name.split(".")) > 1:
            f_passed = name.split(".")[0] + "." + name.split(".")[1]
            job[f_passed] = StringIO(path.read_text(encoding="utf-8", errors="surrogateescape"))
    # eonclient always loads config.ini: copy the resolved server config bytes
    # (wins over a conflicting config.ini under main_directory).
    cfg_path = getattr(config, "config_path", None)
    if cfg_path:
        raw = Path(cfg_path).read_bytes()
        job["config.ini"] = StringIO(raw.decode("utf-8", errors="surrogateescape"))
    job["id"] = "output"
    if (root / "output_old").is_dir():
        shutil.rmtree(root / "output_old")
    if (root / "output").is_dir():
        shutil.move(str(root / "output"), str(root / "output_old"))
    comm.submit_jobs([job], {})


def server(config: ConfigClass | None = None) -> None:
    """Initialize config and dispatch to the configured main job.

    *config* defaults to the process-edge module singleton for CLI
    compatibility; callers should prefer constructing ``ConfigClass()`` and
    passing it explicitly.
    """
    if config is None:
        config = ConfigClass()
    config.init()
    _warn_pos_con_in_potfiles(config)

    job = config.main_job.lower()
    runner = select_job_runner(job)
    if runner is not None:
        runner(config)
    else:
        _fallback_single_job(config)


def main() -> None:
    """Console-script entry point for ``eon-server``.

    The exit status is 1 when the run started clients and none of them
    finished its job.
    """
    from eon import communicator

    config = ConfigClass()
    config.init_from_cli(_cli_config_args())
    server(config)
    if communicator.every_job_failed(config):
        sys.exit("eon-server: no client finished its job, see their output in the log")


if __name__ == "__main__":
    main()
