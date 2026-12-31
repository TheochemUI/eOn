"""Keep a process usable after it forks with an OpenBLAS pool running.

OpenBLAS registers a pthread_atfork prepare handler that shuts the pool down
and can leave server_lock held. The next factorization in the parent then
waits inside blas_thread_init, or the fork itself stalls.
sh launches eonclient with os.fork, and subprocess takes the same path when
it cannot vfork, so both hit it.

Park every loaded OpenBLAS, including the copy bundled with NumPy, before
the fork starts. A libc atfork hook registered after those libraries load
parks them again ahead of OpenBLAS's own prepare handler and restores the
previous counts in the parent. The child keeps one thread until it execs.

The OpenBLAS bundled with NumPy can stall the next factorization when more
than five threads are brought back after a fork, so that copy is restored
to at most five.
"""

from __future__ import annotations

import ctypes
import os
import subprocess
import sys

_installed = False
_libraries = {}
_saved = {}
_keep = []
_generation = 0
_armed_count = -1
_parked = False
_real_fork = None
_real_execute_child = None

# Bundled NumPy OpenBLAS 0.3.34 stalls after fork when six or more threads
# are restored.
_BUNDLED_RESTORE_LIMIT = 5

_SYMBOLS = (
    ("openblas_get_num_threads", "openblas_set_num_threads"),
    ("openblas_get_num_threads64_", "openblas_set_num_threads64_"),
    ("scipy_openblas_get_num_threads64_", "scipy_openblas_set_num_threads64_"),
    ("scipy_openblas_get_num_threads_", "scipy_openblas_set_num_threads_"),
)


def _library_names():
    if sys.platform == "win32":
        return ("libopenblas.dll", "openblas.dll")
    if sys.platform == "darwin":
        return ("libopenblas.dylib", "libopenblas.0.dylib")
    return ("libopenblas.so.0", "libopenblas.so")


def openblas_library():
    """The OpenBLAS shared library this process can call, or None."""
    for name in _library_names():
        try:
            return ctypes.CDLL(name)
        except OSError:
            continue
    return None


def _thread_calls(lib):
    for get_name, set_name in _SYMBOLS:
        get_threads = getattr(lib, get_name, None)
        set_threads = getattr(lib, set_name, None)
        if get_threads is None or set_threads is None:
            continue
        get_threads.restype = ctypes.c_int
        set_threads.argtypes = [ctypes.c_int]
        set_threads.restype = None
        return get_threads, set_threads
    return None


def _bundled(path):
    base = os.path.basename(path).lower()
    return "scipy_openblas" in base or ".libs" in path


def _mapped_openblas():
    """Paths of OpenBLAS libraries already mapped into this process."""
    paths = []
    try:
        with open("/proc/self/maps", encoding="utf-8", errors="replace") as maps:
            lines = maps.read().splitlines()
    except OSError:
        return paths
    for line in lines:
        parts = line.split()
        if len(parts) < 6:
            continue
        path = parts[-1]
        if "openblas" in os.path.basename(path).lower() and path not in paths:
            paths.append(path)
    return paths


def _refresh() -> None:
    """Remember every OpenBLAS this process has loaded."""
    names = _mapped_openblas()
    if not names and not _libraries:
        lib = openblas_library()
        if lib is not None:
            names = _mapped_openblas() or [lib._name]
    for path in names:
        if path in _libraries:
            continue
        try:
            loaded = ctypes.CDLL(path)
        except OSError:
            continue
        calls = _thread_calls(loaded)
        if calls is None:
            continue
        _libraries[path] = (loaded, calls)


def _park() -> None:
    global _parked
    _refresh()
    for key, (_lib, (get_threads, set_threads)) in _libraries.items():
        count = int(get_threads())
        if count != 1:
            _saved[key] = count
            set_threads(1)
    _parked = True


def _restore_parent() -> None:
    global _parked
    if not _parked:
        return
    _parked = False
    for key, (_lib, (_get_threads, set_threads)) in _libraries.items():
        count = _saved.pop(key, 1)
        if _bundled(key) and count > _BUNDLED_RESTORE_LIMIT:
            count = _BUNDLED_RESTORE_LIMIT
        if count != 1:
            set_threads(count)


def _child() -> None:
    global _parked
    for _key, (_lib, (_get_threads, set_threads)) in _libraries.items():
        set_threads(1)
    _saved.clear()
    _parked = False


def _arm() -> None:
    global _armed_count, _generation
    if _armed_count == len(_libraries):
        return
    generation = _generation + 1

    def before_hook():
        if generation == _generation:
            _park()

    def parent_hook():
        if generation == _generation:
            _restore_parent()

    def child_hook():
        if generation == _generation:
            _child()

    try:
        libc = ctypes.CDLL(
            "libc.so.6" if sys.platform.startswith("linux") else None,
            use_errno=True,
        )
    except OSError:
        return
    handler = ctypes.CFUNCTYPE(None)
    before = handler(before_hook)
    parent = handler(parent_hook)
    child = handler(child_hook)
    register = getattr(libc, "__register_atfork", None)
    if register is not None:
        register.argtypes = [handler, handler, handler, ctypes.c_void_p]
        register.restype = ctypes.c_int
        rc = register(before, parent, child, None)
    else:
        register = getattr(libc, "pthread_atfork", None)
        if register is None:
            return
        register.argtypes = [handler, handler, handler]
        register.restype = ctypes.c_int
        rc = register(before, parent, child)
    if rc != 0:
        return
    _keep.append((before, parent, child))
    _generation = generation
    _armed_count = len(_libraries)


def _prepare() -> None:
    _refresh()
    _arm()
    _park()


def _fork():
    _prepare()
    try:
        pid = _real_fork()
    except BaseException:
        _restore_parent()
        raise
    if pid == 0:
        _child()
    else:
        _restore_parent()
    return pid


def _execute_child(self, *args, **kwargs):
    _prepare()
    try:
        return _real_execute_child(self, *args, **kwargs)
    finally:
        _restore_parent()


def install() -> None:
    """Park OpenBLAS around fork once. A missing OpenBLAS is a no-op."""
    global _installed, _real_fork, _real_execute_child
    if _installed or not hasattr(os, "fork"):
        _installed = True
        return
    _refresh()
    _arm()
    _real_fork = os.fork
    os.fork = _fork
    execute = getattr(subprocess.Popen, "_execute_child", None)
    if execute is not None:
        _real_execute_child = execute
        subprocess.Popen._execute_child = _execute_child
    _installed = True
