"""
QPX CLI entry point — Click group that registers all subcommand groups.

Usage:
    qpxc convert diann --report-path ...
    qpxc transform gene-map --parquet-path ... --fasta ...
    qpxc query sql --dataset ... --sql "SELECT ..."
    qpxc info --dataset ...
"""

import gc
import logging
import sys

import click

from qpx._version import __version__
from qpx.cli.convert import convert
from qpx.cli.info import info
from qpx.cli.migrate import migrate_cmd
from qpx.cli.ontology import ontology
from qpx.cli.pdc2qpx import pdc2qpx_cmd
from qpx.cli.query import query_cmd
from qpx.cli.transform import transform
from qpx.cli.validate import validate_cmd

CONTEXT_SETTINGS = dict(help_option_names=["-h", "--help"])


@click.version_option(version=__version__, package_name="qpx", message="%(package)s %(version)s")
@click.group(context_settings=CONTEXT_SETTINGS)
def qpx_main():
    """qpxc -- quantitative proteomics data format tools.

    Convert, transform, query, and inspect QPX datasets from the command line.
    """
    logging.basicConfig(
        level=logging.INFO,
        datefmt="%H:%M:%S",
        format="[%(asctime)s] %(levelname).1s | %(name)s | %(message)s",
    )


# Register subcommand groups
qpx_main.add_command(convert)
qpx_main.add_command(transform)
qpx_main.add_command(query_cmd, name="query")
qpx_main.add_command(info)
qpx_main.add_command(validate_cmd, name="validate")
qpx_main.add_command(ontology)
qpx_main.add_command(pdc2qpx_cmd, name="pdc2qpx")
qpx_main.add_command(migrate_cmd, name="migrate")


def main():
    """Entry point for the ``qpxc`` console script."""
    # A conversion keeps many objects for its whole run: a full collection, which scans them all, runs a tenth as often.
    young, middle, _ = gc.get_threshold()
    gc.set_threshold(young, middle, 100)
    try:
        qpx_main()
    finally:
        _empty_caches()


def _empty_caches() -> None:
    """Empty the functools caches of the qpx modules and their classes before the interpreter exits.

    The interpreter runs full collections as it exits, each scanning every object still alive, among them the
    entries a conversion leaves in these caches, up to 131,072 peptidoforms in some. Emptied first, the entries
    are freed before those scans.
    """
    for name, module in list(sys.modules.items()):
        if name.startswith("qpx.") and module is not None:
            for value in list(vars(module).values()):
                if isinstance(value, type) and value.__module__ == name:
                    # A cached static or class method keeps its cache in its class.
                    for member in list(vars(value).values()):
                        _empty_cache(member.__func__ if isinstance(member, (staticmethod, classmethod)) else member)
                else:
                    _empty_cache(value)


def _empty_cache(value) -> None:
    """Empty *value* if it is a functools cache."""
    # Looked up on the type, as a module's __getattr__ (lazy_pandas' pd) would import on a miss.
    if hasattr(type(value), "cache_clear") and hasattr(type(value), "cache_info"):
        value.cache_clear()


if __name__ == "__main__":
    main()
