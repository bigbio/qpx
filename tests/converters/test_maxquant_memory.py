"""MaxQuant conversion under the process memory limit."""

import re
from pathlib import Path

import pytest
from click.testing import CliRunner

from qpx.cli.convert import convert

_EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "maxquant" / "maxquant_simple"


@pytest.mark.usefixtures("process_memory")
def test_maxquant_convert_under_a_limit_too_low_says_what_it_needs(tmp_path):
    """Reject an insufficient limit before writing the SDRF or identification views."""
    out = tmp_path / "out"
    result = CliRunner().invoke(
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
            "--max-memory",
            "300MB",
        ],
    )

    assert result.exit_code == 1, result.output
    assert re.search(r"--max-memory 300MB is too low: this input needs about \d+MB$", result.output.strip())
    assert not list(out.iterdir())
