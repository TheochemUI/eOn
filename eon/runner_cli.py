"""Shared optparse flags for eon-server runners.

AKMC defines the superset of runner options. Other runners may use a subset;
``eon.server`` peels positionals using the same option table so ``-m`` values
and mixed option/path ordering match runner ``parse_args``.
"""

from __future__ import annotations

import optparse

# (short, long, kwargs) — single table for parsers and argv peeling.
_RUNNER_OPTION_SPECS: tuple[tuple[str, str, dict], ...] = (
    ("-C", "--continuous", {
        "action": "store_true", "dest": "continuous", "default": False,
        "help": "don't quit",
    }),
    ("-R", "--reset", {
        "action": "store_true", "dest": "reset", "default": False,
        "help": "reset the aKMC simulation, discarding all data",
    }),
    ("-f", "--force", {
        "action": "store_true", "dest": "force", "default": False,
        "help": "force a reset, no questions asked",
    }),
    ("-r", "--restart", {
        "action": "store_true", "dest": "restart", "default": False,
        "help": "restart the aKMC simulations from a clean dynamics.txt file",
    }),
    ("-s", "--status", {
        "action": "store_true", "dest": "print_status", "default": False,
        "help": "print the status of the simulation and currently running jobs",
    }),
    ("-q", "--quiet", {
        "action": "store_true", "dest": "quiet", "default": False,
        "help": "only write to the log file",
    }),
    ("-m", "--movie", {
        "action": "store", "dest": "movie_type", "default": "",
        "help": (
            "Specify the type of movie to make [dynamics, states, fastestpath, "
            "fastestfullpath, graph, processes]. Process movies are specified "
            "like so: --movie processes,statenumber,processlimit. Where "
            "processes is the string processes, statenumber is the number of "
            "the state that you want to view, and process limit is the maximum "
            "number of processes you would like in the movie. The returned "
            "processes are reverse sorted by rate such that the fastest "
            "processes is the first in the movie."
        ),
    }),
    ("-M", "--separate-movie-files", {
        "action": "store_true", "dest": "separate_movie_files", "default": False,
        "help": (
            "Do not write the movie into a single file but use a separate "
            "POSCAR for every state. These are created in the \"movies\" "
            "directory. Only useful in conjunction with --movie."
        ),
    }),
    ("-n", "--no-submit", {
        "action": "store_true", "dest": "no_submit", "default": False,
        "help": "don't submit searches; only register finished results",
    }),
)

def make_runner_parser(
    usage: str = "usage: %prog [options] config.ini",
    **kwargs,
) -> optparse.OptionParser:
    """OptionParser with the shared runner flag set (AKMC superset)."""
    parser = optparse.OptionParser(usage=usage, **kwargs)
    for short, long, kw in _RUNNER_OPTION_SPECS:
        parser.add_option(short, long, **kw)
    return parser


def positional_config_args(argv: list[str]) -> list[str]:
    """Identify the config before dispatch; the selected runner handles help."""
    parser = make_runner_parser(add_help_option=False)
    parser.add_option("-h", "--help", action="store_true")
    _, paths = parser.parse_args(argv)
    return paths
