"""DuckDB resource options shared by the CLI commands."""

from __future__ import annotations

import ctypes
import functools
import logging
import sys
from pathlib import Path

import click

from qpx.core.engine import SPILL_FOLDER, duckdb_defaults, memory_limit_bytes
from qpx.core.memory import MemoryLimit, MemoryLimitExceeded, megabytes
from qpx.core.threads import command_cpus

logger = logging.getLogger(__name__)

_temp_dir_option = click.option(
    "--temp-dir",
    type=click.Path(file_okay=False, path_type=Path),
    help="Directory for DuckDB spill files (default: .tmp in the output folder, or in the working directory without one)",
)


# glibc's mallopt parameter for the most malloc arenas.
_M_ARENA_MAX = -8


def _hold_less_freed_memory(max_memory: str | None) -> None:
    """Under *max_memory*, return more of the memory a command frees, at some speed.

    On Linux each thread that allocates while others do gets a glibc malloc arena of
    its own, up to eight per CPU, and what they free stays with the process: more
    than 1 GiB after a DIA-NN conversion of 48 runs, on top of which the MuData view
    was built. Two arenas keep about half of it, for about 10% more time.
    """
    if max_memory is not None and sys.platform == "linux":
        ctypes.CDLL(None).mallopt(_M_ARENA_MAX, 2)


def _spill_directory(temp_dir: Path | None, output_folder: Path | None) -> Path | None:
    if temp_dir is None and output_folder is not None:
        return Path(output_folder) / SPILL_FOLDER
    return temp_dir


def _run(func, args: tuple, kwargs: dict, max_memory: str | None, max_cpus: int | None, temp_dir: Path | None, passed: bool):
    """Run *func* with its DuckDB resources, under --max-memory held to that limit (see MemoryLimit).

    Under a limit, DuckDB gets half of what the process does not hold at the start, and a
    thread per 128 MiB of it, at most --max-cpus; a command that takes *passed* resources
    gets those as its max_memory and max_cpus.
    """
    _hold_less_freed_memory(max_memory)
    spill = _spill_directory(temp_dir, kwargs.get("output_folder"))
    if max_memory is None:
        with duckdb_defaults(threads=max_cpus, temp_directory=spill):
            return func(*args, **kwargs)
    try:
        limit = MemoryLimit(memory_limit_bytes(max_memory), max_memory, mudata=bool(kwargs.get("mudata")))
        share = limit.available() // 2
        threads = limit.duckdb_threads(share, max_cpus or command_cpus())
        logger.info(
            "--max-memory %s: the process held %s at the start; DuckDB gets %s on %d threads",
            max_memory,
            megabytes(limit.baseline),
            megabytes(share),
            threads,
        )
        if passed:
            kwargs = {**kwargs, "max_memory": f"{share}B", "max_cpus": threads}
        with duckdb_defaults(memory_limit=f"{share}B", threads=threads, temp_directory=spill), limit.applied():
            return func(*args, **kwargs)
    except MemoryLimitExceeded as error:
        raise click.ClickException(str(error)) from error


def convert_resource_options(func):
    """Add --temp-dir to a convert command; it and --max-memory/--max-cpus apply to every DuckDB connection the command opens."""

    @_temp_dir_option
    @functools.wraps(func)
    def command(*args, temp_dir: Path | None, **kwargs):
        return _run(func, args, kwargs, kwargs.get("max_memory"), kwargs.get("max_cpus"), temp_dir, passed=True)

    return command


def duckdb_resource_options(func):
    """Add --max-memory, --max-cpus and --temp-dir, applied to every DuckDB connection the command opens."""

    @click.option(
        "--max-memory",
        help="Memory limit of the whole command (e.g. '16GB'), stopped above it on Linux; DuckDB gets a share (default: 80% of RAM for DuckDB)",
    )
    @click.option("--max-cpus", type=int, help="Maximum number of threads (default: one per available CPU)")
    @_temp_dir_option
    @functools.wraps(func)
    def command(*args, max_memory: str | None, max_cpus: int | None, temp_dir: Path | None, **kwargs):
        return _run(func, args, kwargs, max_memory, max_cpus, temp_dir, passed=False)

    return command
