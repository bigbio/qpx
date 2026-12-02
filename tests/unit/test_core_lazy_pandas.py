"""pandas is imported when a command first uses it, not with the command line."""

import subprocess
import sys

import pandas

from qpx.core.lazy_pandas import pd


def test_command_line_and_converters_import_without_pandas():
    """The command line and these converters import without pandas, which their first use of it imports.

    Emptying the caches as the command line exits does not import it either.
    """
    modules = [
        "qpx.cli.main",
        "qpx.converters.maxquant.converter",
        "qpx.converters.diann.converter",
        "qpx.converters.cdap.converter",
    ]
    code = (
        "import importlib, sys\n"
        + "".join(f"importlib.import_module({m!r})\n" for m in modules)
        + "importlib.import_module('qpx.cli.main')._empty_caches()\n"
        + "print('pandas' in sys.modules)"
    )
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert result.stdout.strip() == "False"


def test_lazy_pandas_reads_attributes_of_pandas():
    assert pd.DataFrame is pandas.DataFrame
    assert pd.isna(None)
