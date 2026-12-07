"""The ``--max-memory`` limit of a command, a limit on its whole process.

DuckDB keeps to the memory it is given, while Arrow, pandas and the converters allocate
beside it. Under a limit, a command gives DuckDB the share that its own allocations leave,
and on Linux a thread reads the most memory the process has held (its resident high-water
mark) every :data:`_POLL_SECONDS` and stops the command once that passes the limit (see
MemoryLimit.applied); a command that passed it between the last poll and its end fails too. A check of
what the command needs can run first without being stopped (see MemoryLimit.deferred).
"""

from __future__ import annotations

import contextlib
import ctypes
import mmap
import re
import signal
import sys
import threading
import time
from collections.abc import Callable, Iterator

import duckdb

from qpx.core.threads import command_cpus

# Seconds between two reads of the process's high-water mark.
_POLL_SECONDS = 0.05

# Seconds between two stops of a command that stays above its limit, as when an except clause took the first.
_STOP_AGAIN_SECONDS = 1.0

# DuckDB memory per thread under a limit, and the fewest threads. With 512MB, the batches of
# PXD002952 ran out of memory on 24 threads and converted on 4; one thread took 57 s against
# 41 s on two, for no lower peak.
_DUCKDB_BYTES_PER_THREAD = 128 << 20
_MIN_DUCKDB_THREADS = 2

# The least memory a command gives DuckDB under a limit.
DUCKDB_FLOOR = _MIN_DUCKDB_THREADS * _DUCKDB_BYTES_PER_THREAD

# The part of a limit the estimates of a command's peak leave aside: a DIA-NN command
# converting the same report peaked up to 7% apart between two runs (PXD002952: 1.75 and
# 1.87 GB), and other inputs may differ more from those measured.
_RESERVE_FRACTION = 0.05

_WATCHED = sys.platform == "linux"

# glibc's mallopt parameters: the most malloc arenas, and how many arenas glibc makes before it
# sets that most from the CPUs, after which it ignores another.
_M_ARENA_MAX = -8
_M_ARENA_TEST = -7

# A limit that holds this many times a command's estimated peak leaves each of its threads a
# malloc arena of its own (see MemoryLimit.require). Without the two arenas, PDC000615 peaked
# at 1.04 times a limit that held 1.5 times its estimate, 0.97 times one of 2 and 0.73 and 0.77 of 3;
# eight other inputs at most 0.95, 0.84 and 0.64 times. Under a tighter limit the thread
# that watches it already has an arena of its own, which the later threads share with the two:
# none of 20 inputs passed the limit it needs, and MaxQuant PXD014145 peaked about 2% of it
# higher than with the two arenas set at the start.
_ARENA_ROOM = 3

# The limit of the running command (see MemoryLimit.applied), innermost last.
_active: list[MemoryLimit] = []


def resident_bytes() -> int:
    """The memory this process holds in RAM, on Linux."""
    with open("/proc/self/statm", "rb") as statm:
        return int(statm.read().split()[1]) * mmap.PAGESIZE


def peak_bytes() -> int:
    """The most memory this process has held in RAM since :func:`_reset_peak`, on Linux."""
    with open("/proc/self/status", "rb") as status:
        return int(re.search(rb"VmHWM:\s+(\d+)", status.read()).group(1)) * 1024


def _reset_peak() -> None:
    """Start this process's high-water mark again from the memory it holds now, on Linux."""
    with open("/proc/self/clear_refs", "w", encoding="ascii") as refs:
        refs.write("5")


def hold_less_freed_memory() -> None:
    """Have the threads that allocate from now on share two glibc malloc arenas, on Linux, at some speed.

    Each thread that allocates while others do gets an arena of its own, up to eight per CPU,
    and what they free stays with the process: more than 1 GiB after a DIA-NN conversion of
    48 runs, on top of which the MuData view was built. Two arenas keep about half of it, for
    up to 20% more time. A thread keeps the arena it has, and threads that allocate later share it
    too when glibc has made more than two by then; once glibc has made more than eight arenas
    with no most set, it ignores one set later, unless :func:`defer_arena_limit` came first.
    """
    if sys.platform == "linux":
        ctypes.CDLL(None).mallopt(_M_ARENA_MAX, 2)


def defer_arena_limit() -> None:
    """Let glibc make an arena per thread, on Linux, until :func:`hold_less_freed_memory` sets their most."""
    if sys.platform == "linux":
        ctypes.CDLL(None).mallopt(_M_ARENA_TEST, 2**31 - 1)


def megabytes(size: int, step: int = 1) -> str:
    """*size* bytes as a --max-memory value, in megabytes rounded up to a multiple of *step*."""
    return f"{-(-size // (step * 1_000_000)) * step}MB"


def active_limit() -> MemoryLimit | None:
    """The limit of the running command, if it has one."""
    return _active[-1] if _active else None


class MemoryLimitExceeded(Exception):
    """A command needs more memory than its --max-memory limit."""


class _PassedLimit(BaseException):
    """Raised in the main thread once the process holds more than its limit.

    A BaseException, so that no ``except Exception`` keeps the command running.
    """


class MemoryLimit:  # pylint: disable=too-many-instance-attributes
    """A limit of *limit* bytes, ``--max-memory`` *text*, on the memory of the whole process.

    *mudata* says whether the command builds the MuData view, which an estimate of its peak
    includes; *cpus*, the CPUs the command may use (its ``--max-cpus``, by default all), caps
    DuckDB's threads. The memory the process holds when the limit is made is
    its *baseline*: on Linux, the imported modules of a command line.
    """

    def __init__(self, limit: int, text: str, mudata: bool = False, cpus: int | None = None):
        self.limit = limit
        self.text = text
        self.mudata = mudata
        self.cpus = cpus or command_cpus()
        self.baseline = resident_bytes() if _WATCHED else 0
        self.peak = self.baseline
        self._armed = False
        # While a block of the limit is watched: the event that ends the polls, their thread
        # and the SIGUSR1 handler the limit's replaced.
        self._watching: tuple[threading.Event, threading.Thread, object] | None = None
        if self.baseline >= limit:
            raise MemoryLimitExceeded(
                f"--max-memory {text} is below the {megabytes(self.baseline)} the process holds before the command starts"
            )

    @property
    def _passed(self) -> bool:
        return self.peak > self.limit

    def available(self) -> int:
        """The bytes of the limit beside the baseline."""
        return self.limit - self.baseline

    def duckdb_threads(self, share: int) -> int:
        """DuckDB's threads with *share* bytes: one per :data:`_DUCKDB_BYTES_PER_THREAD` of it, at least two, and at most :attr:`cpus`.

        A step that gives DuckDB a share of its own gets threads for it, not those of the command's first share.
        """
        return min(self.cpus, max(_MIN_DUCKDB_THREADS, share // _DUCKDB_BYTES_PER_THREAD))

    def held(self) -> int:
        """The bytes beside the baseline that an estimate of the command's peak may reach: the limit less its reserve."""
        return int(self.limit * (1 - _RESERVE_FRACTION)) - self.baseline

    def room(self) -> int:
        """The bytes the process may take beside those it holds now before it passes :meth:`held`; off Linux, :meth:`held`."""
        if not _WATCHED:
            return self.held()
        return self.held() + self.baseline - resident_bytes()

    def require(self, size: int, without: int | None = None) -> None:
        """Raise MemoryLimitExceeded, with the limit the input needs, when *size*, an estimate of the command's peak beside the baseline, passes :meth:`held`.

        *without* is the estimate with ``--no-mudata``, whose limit the error gives too when it is lower.
        Under a limit that holds less than :data:`_ARENA_ROOM` times *size*, the threads that
        allocate from then on share the malloc arenas glibc has made by then, at least two (see
        :func:`hold_less_freed_memory`).
        """
        if size * _ARENA_ROOM > self.held():
            hold_less_freed_memory()
        if size <= self.held():
            return
        figure = self._needs(size)
        if without is not None and self._needs(without) != figure:
            figure += f", or {self._needs(without)} with --no-mudata"
        raise MemoryLimitExceeded(f"--max-memory {self.text} is too low: this input needs about {figure}")

    def share(self, peak: Callable[[int], int], held: int | None = None) -> int:
        """The most memory for DuckDB, at least :data:`DUCKDB_FLOOR`, with which *peak* of it stays within *held* (by default :meth:`held`).

        *peak* is an estimate of the command's peak beside the baseline.
        """
        held = self.held() if held is None else held
        low, high = DUCKDB_FLOOR, held
        while low < high:
            middle = (low + high + 1) // 2
            low, high = (middle, high) if peak(middle) <= held else (low, middle - 1)
        return low

    def applied(self) -> MemoryLimit:
        """This limit, which holds the command inside a ``with`` block of it to the limit.

        On Linux, a command run from the main thread is stopped once the process passes the
        limit: within a poll while it runs Python code, waits or queries DuckDB, and when a
        running Arrow computation returns. The block raises :class:`MemoryLimitExceeded` when
        the process passed the limit, however it ended, or when DuckDB ran out of its share of it.
        """
        return self

    def __enter__(self) -> MemoryLimit:
        if _WATCHED and threading.current_thread() is threading.main_thread():
            _reset_peak()
            done = threading.Event()
            previous = signal.signal(signal.SIGUSR1, self._stop)
            watcher = threading.Thread(
                target=self._watch, args=(done, threading.get_ident()), name="qpx-memory-limit", daemon=True
            )
            self._watching = (done, watcher, previous)
            self._armed = True
            watcher.start()
        # Active once set up: a limit whose setup failed (an unwritable clear_refs) is not left behind.
        _active.append(self)
        return self

    def __exit__(self, _kind, error, _traceback) -> None:
        # A stop that comes from here on is left to this end of the block (see _stop).
        self._armed = False
        _active.pop()
        if self._watching is not None:
            done, watcher, previous = self._watching
            self._watching = None
            done.set()
            watcher.join()
            signal.signal(signal.SIGUSR1, previous)
            self._read_peak()
        if isinstance(error, MemoryLimitExceeded):
            return
        if self._passed:
            raise self._exceeded() from error
        if isinstance(error, duckdb.OutOfMemoryException):
            raise MemoryLimitExceeded(
                f"DuckDB ran out of its share of --max-memory {self.text}: this input needs more than {megabytes(self.limit)}"
            ) from error

    @contextlib.contextmanager
    def deferred(self) -> Iterator[None]:
        """Stop the command for passing the limit only once the block ends, and not while an error it raised unwinds.

        For a check of what the command needs, which raises MemoryLimitExceeded with the limit
        it needs: its own memory, below the command's, may pass a limit too low for it.
        """
        armed, self._armed = self._armed, False
        # Left unarmed when the block raises, so that a stop resent while the command cleans up
        # does not replace its error, such as the limit the command needs.
        yield
        self._armed = armed
        if armed and self._passed:
            raise _PassedLimit

    def _stop(self, _signum, frame) -> None:
        # Not again while the first stop unwinds: that would end the waits for threads still
        # running on the way out, such as a pool's on leaving its block.
        if self._armed and not isinstance(sys.exc_info()[1], _PassedLimit) and not _ending(frame):
            raise _PassedLimit

    def _read_peak(self) -> None:
        self.peak = max(self.peak, peak_bytes())

    def _watch(self, done: threading.Event, main: int) -> None:
        stopped = -_STOP_AGAIN_SECONDS
        while not done.wait(_POLL_SECONDS):
            self._read_peak()
            if self._passed and time.monotonic() - stopped >= _STOP_AGAIN_SECONDS:
                stopped = time.monotonic()
                # A signal sent to the main thread, unlike _thread.interrupt_main, also ends a
                # wait there, as for a thread it joins.
                signal.pthread_kill(main, signal.SIGUSR1)

    def _needs(self, size: int) -> str:
        # The limit whose part beside the reserve holds *size*, with 10MB more, up to the
        # 10MB above: the baseline differs by about 1MB between runs.
        return megabytes(int((self.baseline + size) / (1 - _RESERVE_FRACTION)) + 10_000_000, step=10)

    def _exceeded(self) -> MemoryLimitExceeded:
        return MemoryLimitExceeded(
            f"--max-memory {self.text} is too low: the process held {megabytes(self.peak)}, and this input needs more than the limit"
        )


def _ending(frame) -> bool:
    """Whether *frame* is, or was called from, the end of a limit's block, which a stop would keep from its end."""
    while frame is not None:
        if frame.f_code is MemoryLimit.__exit__.__code__:
            return True
        frame = frame.f_back
    return False
