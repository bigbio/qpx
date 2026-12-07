"""The --max-memory limit on the whole process (qpx.core.memory)."""

import signal
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import duckdb
import pytest

from qpx.core import memory
from qpx.core.memory import MemoryLimit, MemoryLimitExceeded, megabytes


@pytest.fixture
def resident(monkeypatch):
    """The memory the process holds ("bytes") and has held ("peak") as the limit reads them, set by the test."""
    state = {"bytes": 100, "peak": 100}
    monkeypatch.setattr(memory, "resident_bytes", lambda: state["bytes"])
    monkeypatch.setattr(memory, "peak_bytes", lambda: state["peak"])
    monkeypatch.setattr(memory, "_reset_peak", lambda: state.update(peak=state["bytes"]))
    monkeypatch.setattr(memory, "_WATCHED", True)
    return state


def _wait_to_be_stopped():
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        time.sleep(0.01)


def test_megabytes_round_up_to_a_limit_that_holds():
    assert [megabytes(size) for size in (1, 10**6, 10**6 + 1)] == ["1MB", "1MB", "2MB"]
    assert [megabytes(size, step=10) for size in (10**7, 10**7 + 1)] == ["10MB", "20MB"]


def test_a_limit_whose_setup_fails_is_not_left_active(resident, monkeypatch):
    """Where clear_refs cannot be written, entering the limit fails and leaves no active limit behind."""

    def unwritable():
        raise PermissionError("/proc/self/clear_refs")

    monkeypatch.setattr(memory, "_reset_peak", unwritable)
    with pytest.raises(PermissionError), MemoryLimit(10**9, "1GB"):
        pass
    assert memory.active_limit() is None


def test_a_limit_below_what_the_process_holds_raises(resident):
    with pytest.raises(MemoryLimitExceeded, match="below the 1MB the process holds"):
        MemoryLimit(50, "50B")


def test_duckdb_threads_follow_the_share_within_max_cpus(resident):
    per_thread = memory._DUCKDB_BYTES_PER_THREAD
    limit = MemoryLimit(10**9, "1GB", cpus=24)
    assert limit.duckdb_threads(per_thread) == 2
    assert limit.duckdb_threads(5 * per_thread) == 5
    assert MemoryLimit(10**9, "1GB", cpus=3).duckdb_threads(5 * per_thread) == 3
    assert MemoryLimit(10**9, "1GB", cpus=1).duckdb_threads(per_thread) == 1


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_command_past_the_limit_is_stopped(resident):
    """Within a poll of the process passing the limit, the command stops, and an except clause does not keep it running."""
    limit = MemoryLimit(10**6, "1MB")
    started = time.monotonic()
    with pytest.raises(
        MemoryLimitExceeded, match="--max-memory 1MB is too low: the process held 3MB, and this input needs more than the limit"
    ):
        with limit.applied():
            resident["peak"] = 3 * 10**6
            try:
                _wait_to_be_stopped()
            except Exception:
                pass
            _wait_to_be_stopped()
    assert time.monotonic() - started < 3
    assert memory.active_limit() is None


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_command_waiting_on_a_thread_is_stopped_while_it_waits(resident):
    """A command joining a thread that passes the limit stops before the thread ends."""
    limit = MemoryLimit(10**6, "1MB")

    def work():
        resident["peak"] = 3 * 10**6
        time.sleep(5)

    started = time.monotonic()
    with pytest.raises(MemoryLimitExceeded, match="held 3MB"):
        with limit.applied():
            worker = threading.Thread(target=work, daemon=True)
            worker.start()
            worker.join()
    assert time.monotonic() - started < 3


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_stopped_command_waits_for_its_pool_to_finish(resident, monkeypatch):
    """Once stopped, the command is not stopped again while the pool it leaves waits for its threads."""
    monkeypatch.setattr(memory, "_STOP_AGAIN_SECONDS", 0.05)
    limit = MemoryLimit(10**6, "1MB")
    finished = []

    def work():
        resident["peak"] = 3 * 10**6
        time.sleep(0.5)
        finished.append(True)

    with pytest.raises(MemoryLimitExceeded, match="held 3MB"):
        with limit.applied(), ThreadPoolExecutor(max_workers=1) as pool:
            pool.submit(work).result()
    assert finished


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_command_within_the_limit_runs_and_the_handler_is_restored(resident):
    previous = signal.getsignal(signal.SIGUSR1)
    limit = MemoryLimit(10**6, "1MB")
    with limit.applied() as applied:
        assert memory.active_limit() is applied is limit
        time.sleep(0.2)
    assert signal.getsignal(signal.SIGUSR1) is previous
    assert limit.peak == 100


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_command_that_passed_the_limit_since_the_last_poll_fails(resident, monkeypatch):
    """The process's high-water mark is read once more when the command ends, so a peak no poll saw still fails it."""
    monkeypatch.setattr(memory, "_POLL_SECONDS", 60)
    resident["peak"] = 5 * 10**6
    limit = MemoryLimit(10**6, "1MB")
    with pytest.raises(MemoryLimitExceeded, match="--max-memory 1MB is too low: the process held 2MB"):
        with limit.applied():
            resident["peak"] = 2 * 10**6


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_deferred_check_says_what_the_command_needs(resident):
    """A check deferred past the limit raises its own MemoryLimitExceeded; one that does not raise is stopped when it ends."""
    limit = MemoryLimit(10**6, "1MB")
    with pytest.raises(MemoryLimitExceeded, match="^needs 5MB$"):
        with limit.applied():
            with limit.deferred():
                resident["peak"] = 3 * 10**6
                _wait_to_be_stopped()
                raise MemoryLimitExceeded("needs 5MB")
    resident["peak"] = resident["bytes"]
    with pytest.raises(MemoryLimitExceeded, match="held 3MB"):
        with limit.applied():
            with limit.deferred():
                resident["peak"] = 3 * 10**6
                time.sleep(0.2)
            _wait_to_be_stopped()


@pytest.mark.skipif(sys.platform != "linux", reason="the limit is watched on Linux")
def test_a_deferred_check_that_raises_keeps_its_error_while_the_command_unwinds(resident):
    """A check past the limit that says what the command needs is not stopped over while the command cleans up."""
    limit = MemoryLimit(10**6, "1MB")
    with pytest.raises(MemoryLimitExceeded, match="^needs 5MB$"):
        with limit.applied():
            try:
                with limit.deferred():
                    resident["peak"] = 3 * 10**6
                    time.sleep(0.2)
                    raise MemoryLimitExceeded("needs 5MB")
            finally:
                time.sleep(1.5)


def test_an_estimate_past_the_limit_says_what_it_needs_and_duckdb_gets_what_it_leaves(resident):
    limit = MemoryLimit(2 * 10**9, "2GB")
    held = limit.held()
    assert limit.share(lambda share: share + 10**9) == held - 10**9
    assert limit.share(lambda share: share + 10**9, held=held - 10**8) == held - 11 * 10**8
    assert limit.share(lambda share: share + 2 * held) == memory.DUCKDB_FLOOR
    limit.require(held)
    with pytest.raises(
        MemoryLimitExceeded, match="^--max-memory 2GB is too low: this input needs about 2120MB, or 1070MB with --no-mudata$"
    ):
        limit.require(2 * 10**9, without=10**9)
    with pytest.raises(MemoryLimitExceeded, match="needs about 2120MB$"):
        limit.require(2 * 10**9, without=2 * 10**9)


def test_duckdb_running_out_of_its_share_reads_as_the_limit(resident):
    limit = MemoryLimit(10**9, "1GB")
    with pytest.raises(
        MemoryLimitExceeded, match="DuckDB ran out of its share of --max-memory 1GB: this input needs more than 1000MB"
    ):
        with limit.applied():
            raise duckdb.OutOfMemoryException("out of memory")
