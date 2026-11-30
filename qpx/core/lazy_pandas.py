"""pandas, imported when a command first reads one of its attributes.

Importing pandas takes about 0.1 s before a command can start. A converter that first uses it
on a thread of its own, as ``convert maxquant`` does for the SDRF views, imports it there,
beside the work of the main thread. Modules use it as they would pandas:
``from qpx.core.lazy_pandas import pd``.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING


class _LazyModule:
    """Module *name*, imported on the first read of one of its attributes.

    It keeps the attributes the module had then: one set on the module later, as by a mock, is not seen.
    """

    def __init__(self, name: str):
        self.__dict__["_name"] = name

    def __getattr__(self, attr: str):
        module = importlib.import_module(self.__dict__["_name"])
        # Later reads find the module's attributes here, without a call of this method.
        self.__dict__.update(vars(module))
        return getattr(module, attr)


if TYPE_CHECKING:
    import pandas as pd
else:
    pd = _LazyModule("pandas")
