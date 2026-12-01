"""pandas, imported when a command first reads one of its attributes.

Importing pandas takes about 0.1 s before a command can start. A converter that first uses it
on a thread of its own, as ``convert maxquant`` does for the SDRF views, imports it there,
beside the work of the main thread. Modules use it as they would pandas:
``from qpx.core.lazy_pandas import pd``.
"""

from __future__ import annotations

import importlib
import types
from typing import TYPE_CHECKING


def _import_pandas(attr: str):
    """Attribute *attr* of pandas, which this first imports into :data:`pd`.

    :data:`pd` keeps the attributes pandas had then: one set on pandas later, as by a mock, is not seen.
    """
    module = importlib.import_module("pandas")
    # Later reads find the attributes of pandas in pd, without a call of this function.
    vars(pd).update(vars(module))
    return getattr(module, attr)


if TYPE_CHECKING:
    import pandas as pd
else:
    pd = types.ModuleType("pandas")
    # Called for an attribute pd does not have, as for any module (PEP 562).
    pd.__getattr__ = _import_pandas
