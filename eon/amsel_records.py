"""Search records of ``[amsel] displacement = direction_cover``.

Every start amsel hands out, and what the search made of it, is a frame in a
readcon-db corpus in the state directory, ``states/N/searches.db``. The corpus
is the only record of what was searched: the next start is planned from it,
and nothing about the plan is kept anywhere else.

A search is two trajectories. Trajectory ``2 * wuid`` holds one frame, the
structure sent to the client, written when the job is created. Trajectory
``2 * wuid + 1`` holds the structure the search ended on, written when its
result is registered: the saddle, followed by the minimum on its far side
when the search found a connected saddle. A search with the first and without the second
was handed out and has not come back. The fields of a record are the JSON
object under ``eon_search`` in the metadata line of the frame.

The push of a start is in its record as it was applied: ``mode`` lists the
atoms it moves, each with the three components of the unit vector, and
``magnitude`` its length. The numbers are written so that they read back
bit for bit, and the frame is the displaced structure for a reader; nothing
is recovered by subtracting frames.

A state amsel has no start for has one more trajectory, with a record of kind
``fallback`` that gives the reason. The state info file holds nothing of
this.

The corpus needs the ``readcon_db`` module. Without it there is no place to
keep a record, so ``direction_cover`` is refused when the configuration is
read; it is never run without records.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

_KEY = "eon_search"
_NAME = "searches.db"
# Trajectory of the fallback record. Odd, so it is no start, and above any
# work-unit id.
_FALLBACK_TRAJ = (1 << 62) + 1

#: What a search made of its start, in the vocabulary of the direction cover.
CONNECTED = "connected"
RETURNED = "returned"
NON_CONVERGED = "non_converged"
FAILED = "failed"
KINDS = (CONNECTED, RETURNED, NON_CONVERGED, FAILED)

# eOn termination reasons of a search whose budget ran out before a saddle.
_BUDGET_TERMINATIONS = frozenset({3, 4, 5, 9, 15})


def corpus_error() -> str | None:
    """Why the record corpus cannot be used, or None when it can."""
    try:
        import readcon_db  # noqa: F401
    except (ImportError, OSError) as exc:
        return str(exc) or type(exc).__name__
    return None


def outcome_kind(termination_reason: int, connected: bool) -> str:
    """Record kind of an eOn result.

    ``connected`` is true when eOn accepted the saddle as a process of the
    state, new or repeated. A search that stopped on an energy, iteration or
    trajectory budget did not converge. Every other ending failed.
    """
    if connected:
        return CONNECTED
    if int(termination_reason) in _BUDGET_TERMINATIONS:
        return NON_CONVERGED
    return FAILED


def _with_record(text: str, record: dict[str, Any]) -> str:
    """The frames of ``text`` with the record on the first of them."""
    import readcon

    frames = list(readcon.read_con_string(text))
    frames[0].set_string_metadata(_KEY, json.dumps(record, sort_keys=True))
    return readcon.write_con_string(frames)


def _record_of(text: str) -> dict[str, Any]:
    """The record in a frame's metadata line. The atoms are not parsed."""
    for line in text.splitlines()[:4]:
        line = line.strip()
        if line.startswith("{"):
            return json.loads(json.loads(line)[_KEY])
    raise ValueError("frame without a search record")


# A corpus directory can be open once in a process, and the explorer that
# reads a state's records is rebuilt on every pass of the server. The open
# corpora are kept here, the most recently used last, and the oldest is let
# go when a run has moved on through more states than this.
_OPEN: dict[str, Any] = {}
_OPEN_LIMIT = 8


def _open(path: Path):
    key = str(path)
    db = _OPEN.pop(key, None)
    if db is None:
        reason = corpus_error()
        if reason is not None:
            raise RuntimeError(
                "[amsel] displacement = direction_cover keeps its search "
                f"records in a readcon-db corpus, and readcon_db does not load: {reason}"
            )
        from readcon_db import ConCorpus

        path.mkdir(parents=True, exist_ok=True)
        while len(_OPEN) >= _OPEN_LIMIT:
            del _OPEN[next(iter(_OPEN))]
        db = ConCorpus(key)
    _OPEN[key] = db
    return db


class SearchRecords:
    """The searches of one state, in work-unit order."""

    def __init__(self, state: Any):
        self.state = state
        self.path = Path(state.path).resolve() / _NAME

    def _corpus(self):
        return _open(self.path)

    def _keys(self) -> set[int]:
        if not self.path.is_dir():
            return set()
        return {int(traj) for traj, frame in self._corpus().select() if int(frame) == 0}

    def handed_out(self) -> int:
        """Number of starts handed out, returned or not."""
        return sum(1 for traj in self._keys() if traj % 2 == 0)

    def fallback(self) -> str | None:
        """Why amsel has no start for the state, or None when it has."""
        if _FALLBACK_TRAJ not in self._keys():
            return None
        return str(_record_of(self._corpus().get_frame_text(_FALLBACK_TRAJ, 0))["reason"])

    def set_fallback(self, reason: str, state_text: str) -> None:
        """Record once that the state takes no start from amsel, and why."""
        if _FALLBACK_TRAJ in self._keys():
            return
        record = {"state": int(self.state.number), "kind": "fallback", "reason": str(reason)}
        self._corpus().append_trajectory_str(
            _FALLBACK_TRAJ, _with_record(state_text, record), source="fallback"
        )

    def pending_start(self, wuid: int) -> dict[str, Any] | None:
        """The start on record for ``wuid`` when no result is, else None."""
        keys = self._keys()
        if 2 * int(wuid) not in keys or 2 * int(wuid) + 1 in keys:
            return None
        return _record_of(self.start_text(wuid))

    def hand_out(self, wuid: int, start_text: str, **fields: Any) -> None:
        """Record the start sent to the client for work unit ``wuid``."""
        record = {"state": int(self.state.number), "wuid": int(wuid), **fields}
        self._corpus().append_trajectory_str(
            2 * int(wuid), _with_record(start_text, record), source=f"start {wuid}"
        )

    def register(self, wuid: int, kind: str, end_text: str, **fields: Any) -> bool:
        """Record what the search of ``wuid`` ended on.

        False when ``wuid`` has no start here: a search of another state, or
        one that was not started by amsel.
        """
        if kind not in KINDS:
            raise ValueError(f"unknown search record kind {kind!r}")
        keys = self._keys()
        if 2 * int(wuid) not in keys or 2 * int(wuid) + 1 in keys:
            return False
        record = {"state": int(self.state.number), "wuid": int(wuid), "kind": kind, **fields}
        self._corpus().append_trajectory_str(
            2 * int(wuid) + 1, _with_record(end_text, record), source=f"end {wuid}"
        )
        return True

    def start_text(self, wuid: int) -> str:
        """The structure that was sent to the client for ``wuid``."""
        return self._corpus().get_frame_text(2 * int(wuid), 0)

    def end_texts(self, wuid: int, count: int) -> list[str]:
        """The first ``count`` frames the search of ``wuid`` ended on."""
        db = self._corpus()
        return [db.get_frame_text(2 * int(wuid) + 1, i) for i in range(count)]

    def records(self) -> list[dict[str, Any]]:
        """One row per start in work-unit order: ``start`` and ``end`` or None."""
        keys = self._keys()
        db = self._corpus() if keys else None
        rows = []
        for traj in sorted(k for k in keys if k % 2 == 0 and k < _FALLBACK_TRAJ):
            end = None
            if traj + 1 in keys:
                end = _record_of(db.get_frame_text(traj + 1, 0))
            rows.append(
                {
                    "wuid": traj // 2,
                    "start": _record_of(db.get_frame_text(traj, 0)),
                    "end": end,
                }
            )
        return rows
