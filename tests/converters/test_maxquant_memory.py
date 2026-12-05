"""MaxQuant conversion under the process memory limit."""

import logging
import re
from pathlib import Path

import pytest
from click.testing import CliRunner

from qpx.cli.convert import convert

_EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "maxquant" / "maxquant_simple"


def _convert(out: Path, *options: str):
    return CliRunner().invoke(
        convert,
        [
            "maxquant",
            "--msms-file",
            str(_EXAMPLE / "msms.txt"),
            "--evidence-file",
            str(_EXAMPLE / "evidence.txt"),
            "--sdrf-file",
            str(_EXAMPLE / "sdrf.tsv"),
            "--output-folder",
            str(out),
            *options,
        ],
    )


@pytest.mark.usefixtures("process_memory")
def test_maxquant_convert_under_a_limit_too_low_says_what_it_needs(tmp_path):
    """Reject an insufficient limit before writing the SDRF or identification views."""
    out = tmp_path / "out"
    result = _convert(out, "--max-memory", "300MB")

    assert result.exit_code == 1, result.output
    assert re.search(r"--max-memory 300MB is too low: this input needs about \d+MB$", result.output.strip())
    assert not list(out.iterdir())


@pytest.mark.usefixtures("process_memory")
@pytest.mark.parametrize(
    ("options", "order"),
    [
        (("--max-memory", "600MB"), "one after the other"),
        (("--max-memory", "16GB", "--max-cpus", "4"), "one after the other"),
        (("--max-memory", "16GB"), "together"),
    ],
)
def test_maxquant_tables_convert_together_under_a_generous_limit(tmp_path, caplog, options, order):
    """Under a limit with room for a DuckDB connection per table, the tables convert together, as without one, unless --max-cpus caps the threads."""
    caplog.set_level(logging.INFO, logger="qpx.cli.convert.maxquant")
    result = _convert(tmp_path / "out", *options)

    assert result.exit_code == 0, result.output
    assert f"for each MaxQuant table, converted {order}" in caplog.text
