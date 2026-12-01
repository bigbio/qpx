"""The CPUs a command may use, and work spread over them on threads."""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor


def command_cpus() -> int:
    """The CPUs the command may use: its ``--max-cpus``, else those this process may run on."""
    from qpx.core.engine import _command_resources

    cpus = _command_resources.get("threads")
    if cpus is None:
        cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    return max(1, int(cpus))


def map_on_threads(function, items: list) -> list:
    """``list(map(function, items))``, the calls made on the command's CPUs, for work that releases the GIL."""
    if len(items) < 2:
        return list(map(function, items))
    with ThreadPoolExecutor(max_workers=min(len(items), command_cpus()), thread_name_prefix="qpx-worker") as pool:
        return list(pool.map(function, items))
