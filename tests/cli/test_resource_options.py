"""DuckDB resource options of the CLI commands."""

import sys
from types import SimpleNamespace

import click
import pytest
from click.testing import CliRunner

from qpx.cli.main import qpx_main
from qpx.cli.resources import convert_resource_options
from qpx.core.engine import create_connection
from qpx.core.memory import active_limit

_SETTINGS = "SELECT current_setting('threads') AS threads, current_setting('temp_directory') AS temp"


@click.command()
@click.option("--output-folder", type=click.Path(file_okay=False))
@click.option("--max-cpus", type=int)
@convert_resource_options
def _probe(**_options):
    """Print the settings of a connection opened inside the command."""
    con = create_connection()
    click.echo(con.execute(_SETTINGS).fetchall()[0])
    con.close()


def _memory_probe(estimates: bool, need: int | None):
    """A command that runs nothing inside the resource block but the check of *need* bytes, if any."""

    @click.command()
    @click.option("--max-memory")
    @convert_resource_options(estimates=estimates)
    def probe(**_options):
        if need is not None:
            active_limit().require(need)

    return probe


@pytest.mark.skipif(sys.platform != "linux", reason="glibc malloc arenas")
@pytest.mark.parametrize(
    "args, estimates, need, options",
    [
        ([], False, None, []),
        (["--max-memory", "64GB"], False, None, [(-8, 2)]),
        (["--max-memory", "64GB"], True, 1 << 30, [(-7, 2**31 - 1)]),
        (["--max-memory", "64GB"], True, 40 << 30, [(-7, 2**31 - 1), (-8, 2)]),
    ],
)
def test_a_memory_limit_keeps_malloc_to_two_arenas_when_tight(tmp_path, monkeypatch, args, estimates, need, options):
    """Under --max-memory a command sets glibc's M_ARENA_MAX to two, from the start or, when it estimates its peak, once the limit is tight for it."""
    from qpx.core import memory

    calls = []
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(memory.ctypes, "CDLL", lambda _name: SimpleNamespace(mallopt=lambda *option: calls.append(option)))
    result = CliRunner().invoke(_memory_probe(estimates, need), args)
    assert result.exit_code == 0, result.output
    assert calls == options


def test_a_step_takes_threads_for_its_own_share(tmp_path, monkeypatch):
    """Under --max-memory, a converter's DuckDB share gets a thread per 128 MiB of it up to --max-cpus, not up to the threads of the command's first share."""
    from qpx.converters.mzidentml import converter
    from qpx.core.memory import resident_bytes

    resources = []
    monkeypatch.setattr(converter, "decompressed_sizes", lambda *_args: (0, 0))
    monkeypatch.setattr(converter, "set_command_resources", lambda memory, threads: resources.append((int(memory[:-1]), threads)))

    @click.command()
    @click.option("--max-memory")
    @click.option("--max-cpus", type=int)
    @convert_resource_options
    def probe(**_options):
        converter._fit_to_limit(tmp_path / "x.mzid", None, False)

    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(probe, ["--max-memory", f"{resident_bytes() + (2 << 30)}B", "--max-cpus", "24"])
    assert result.exit_code == 0, result.output
    [(share, threads)] = resources
    assert threads == min(24, share // (128 << 20))


@pytest.mark.parametrize(
    "command",
    [
        ["convert", "cdap"],
        ["convert", "diann"],
        ["convert", "fragpipe"],
        ["convert", "maxquant"],
        ["convert", "mzidentml"],
        ["convert", "openms-consensus"],
        ["convert", "quantms-msstats"],
        ["convert", "spectronaut"],
        ["pdc2qpx"],
        ["validate"],
        ["query", "sql"],
        ["transform", "gene-map"],
        ["transform", "protein-properties"],
    ],
)
def test_commands_offer_a_temp_dir(command):
    """Every command that runs DuckDB over large views can move its spill files."""
    result = CliRunner().invoke(qpx_main, [*command, "--help"])
    assert result.exit_code == 0, result.output
    assert "--temp-dir" in result.output


@pytest.mark.parametrize(
    "args, option",
    [
        (["--max-memory", "-1GB"], "--max-memory"),
        (["--max-memory", "not-a-limit"], "--max-memory"),
        (["--max-cpus", "0"], "--max-cpus"),
        (["--max-cpus", "0", "--max-memory", "1GB"], "--max-cpus"),
        (["--max-cpus", "-1"], "--max-cpus"),
    ],
)
def test_resource_options_reject_a_limit_that_is_none(tmp_path, monkeypatch, args, option):
    """A negative memory limit, which DuckDB reads as none, an unreadable one and fewer than one thread are usage errors."""

    @click.command()
    @click.option("--max-memory")
    @click.option("--max-cpus", type=int)
    @convert_resource_options
    def probe(**_options):
        click.echo("ran")

    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(probe, args)
    assert result.exit_code == 2, result.output
    assert option in result.output and "ran" not in result.output


def test_convert_spills_into_the_output_folder(tmp_path):
    """A convert command's connections spill under its output folder and use --max-cpus, unless --temp-dir is given."""
    output = tmp_path / "out"
    result = CliRunner().invoke(_probe, ["--output-folder", str(output), "--max-cpus", "1"])
    assert result.output.strip() == str((1, str(output / ".tmp")))
    elsewhere = tmp_path / "spill"
    result = CliRunner().invoke(_probe, ["--output-folder", str(output), "--temp-dir", str(elsewhere)])
    assert str(elsewhere) in result.output


def test_query_sql_applies_the_resource_options(dataset_dir, tmp_path):
    """--max-cpus and --temp-dir reach the dataset's connection."""
    spill = tmp_path / "spill"
    result = CliRunner().invoke(
        qpx_main,
        [
            "query",
            "sql",
            "--dataset",
            str(dataset_dir),
            "--sql",
            _SETTINGS,
            "--max-cpus",
            "1",
            "--temp-dir",
            str(spill),
        ],
    )
    assert result.exit_code == 0, result.output
    assert f"1,{spill}" in result.output
