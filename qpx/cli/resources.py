"""DuckDB resource options shared by the CLI commands."""

from __future__ import annotations

import functools
import importlib
import logging
from pathlib import Path

import click

from qpx.core.engine import SPILL_FOLDER, duckdb_defaults, memory_limit_bytes
from qpx.core.memory import MemoryLimit, MemoryLimitExceeded, defer_arena_limit, hold_less_freed_memory, megabytes
from qpx.core.threads import command_cpus

logger = logging.getLogger(__name__)

_temp_dir_option = click.option(
    "--temp-dir",
    type=click.Path(file_okay=False, path_type=Path),
    help="Directory for DuckDB spill files (default: .tmp in the output folder, or in the working directory without one)",
)


def _spill_directory(temp_dir: Path | None, output_folder: Path | None) -> Path | None:
    if temp_dir is None and output_folder is not None:
        return Path(output_folder) / SPILL_FOLDER
    return temp_dir


def _run(
    func,
    args: tuple,
    kwargs: dict,
    max_memory: str | None,
    max_cpus: int | None,
    temp_dir: Path | None,
    passed: bool,
    estimates: bool,
):
    """Run *func* with its DuckDB resources, under --max-memory held to that limit (see MemoryLimit).

    Under a limit, DuckDB gets half of what the process does not hold at the start, and a
    thread per 128 MiB of it, at most --max-cpus; a command that takes *passed* resources
    gets those as its max_memory and max_cpus. The threads of a command that *estimates* its
    peak share two malloc arenas only when the limit is tight for it (see MemoryLimit.require),
    those of another always (see hold_less_freed_memory).
    """
    spill = _spill_directory(temp_dir, kwargs.get("output_folder"))
    if max_memory is None:
        with duckdb_defaults(threads=max_cpus, temp_directory=spill):
            return func(*args, **kwargs)
    if estimates:
        defer_arena_limit()
    else:
        hold_less_freed_memory()
    # The estimates of a command's peak beside the baseline were measured with pandas, which
    # the converters use, imported before it.
    importlib.import_module("pandas")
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


def convert_resource_options(func=None, *, estimates: bool = True):
    """Add --temp-dir to a convert command; it and --max-memory/--max-cpus apply to every DuckDB connection the command opens.

    *estimates* says whether the command checks its estimated peak against --max-memory
    (MemoryLimit.require) before its threads allocate.
    """
    if func is None:
        return functools.partial(convert_resource_options, estimates=estimates)

    @_temp_dir_option
    @functools.wraps(func)
    def command(*args, temp_dir: Path | None, **kwargs):
        return _run(
            func, args, kwargs, kwargs.get("max_memory"), kwargs.get("max_cpus"), temp_dir, passed=True, estimates=estimates
        )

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
        return _run(func, args, kwargs, max_memory, max_cpus, temp_dir, passed=False, estimates=False)

    return command
