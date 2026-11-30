"""DuckDB resource options shared by the CLI commands."""

from __future__ import annotations

import ctypes
import functools
import sys
from pathlib import Path

import click

from qpx.core.engine import SPILL_FOLDER, duckdb_defaults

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


def convert_resource_options(func):
    """Add --temp-dir to a convert command; it and --max-memory/--max-cpus apply to every DuckDB connection the command opens."""

    @_temp_dir_option
    @functools.wraps(func)
    def command(*args, temp_dir: Path | None, **kwargs):
        _hold_less_freed_memory(kwargs.get("max_memory"))
        with duckdb_defaults(
            memory_limit=kwargs.get("max_memory"),
            threads=kwargs.get("max_cpus"),
            temp_directory=_spill_directory(temp_dir, kwargs.get("output_folder")),
        ):
            return func(*args, **kwargs)

    return command


def duckdb_resource_options(func):
    """Add --max-memory, --max-cpus and --temp-dir, applied to every DuckDB connection the command opens."""

    @click.option("--max-memory", help="DuckDB memory limit (e.g. '16GB'; default: 80% of RAM)")
    @click.option("--max-cpus", type=int, help="Maximum number of threads (default: one per available CPU)")
    @_temp_dir_option
    @functools.wraps(func)
    def command(*args, max_memory: str | None, max_cpus: int | None, temp_dir: Path | None, **kwargs):
        _hold_less_freed_memory(max_memory)
        with duckdb_defaults(
            memory_limit=max_memory,
            threads=max_cpus,
            temp_directory=_spill_directory(temp_dir, kwargs.get("output_folder")),
        ):
            return func(*args, **kwargs)

    return command
