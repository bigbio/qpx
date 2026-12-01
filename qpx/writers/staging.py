"""The Parquet file a writer stages beside its destination and writes on a thread of its own."""

from __future__ import annotations

import logging
import os
import uuid
from concurrent.futures import Future, ThreadPoolExecutor
from pathlib import Path
from typing import Callable

import pyarrow as pa

from qpx.writers.encoding import parquet_write_options
from qpx.writers.parallel_parquet import ParallelParquetWriter, parquet_writer

logger = logging.getLogger(__name__)


class StagedParquet:
    """A Parquet file written to a sibling of *path* and moved onto *path* only after a clean close.

    Opening the destination directly meant a converter that failed mid-run replaced an
    existing valid file with a truncated one and there was no way back (bigbio/qpx#288).
    A sibling keeps the rename on the same filesystem, so os.replace is atomic.

    Row groups are encoded on one thread of their own while the caller builds the next
    table; at most one write is in flight, and its error surfaces at the next write or at close.
    """

    def __init__(self, path: Path, compression: str):
        self.path = path
        # A per-instance nonce, not just the pid: two writers in the SAME process
        # targeting one destination would otherwise share a staging file and
        # corrupt each other.
        self.staging = path.with_name(f".{path.name}.{os.getpid()}.{uuid.uuid4().hex[:8]}.tmp")
        self.compression = compression
        self.writer: ParallelParquetWriter | None = None
        # Set when a write raises. __exit__ sees the exception and discards, but a
        # converter that catches its own write error and then calls close()
        # normally would otherwise promote the partial file — publishing exactly
        # the truncated output the staging was added to prevent (bigbio/qpx#288).
        self.failed = False
        self._thread: ThreadPoolExecutor | None = None
        self._in_flight: Future | None = None

    @property
    def validation_path(self) -> Path:
        """Where the bytes currently live: the staging file until it is promoted."""
        return self.staging if self.staging.exists() else self.path

    def open(self, schema: pa.Schema, sample: pa.Table) -> None:
        """Open the staging file with, per leaf, the encoding smallest on *sample*, the first rows.

        Encoding-only and lossless: the schema and values are untouched, so
        readers read the output unchanged.
        """
        self.staging.parent.mkdir(parents=True, exist_ok=True)
        options = parquet_write_options(schema, self.compression, sample=sample)
        self.writer = parquet_writer(str(self.staging), schema, **options)

    def submit(self, write: Callable[..., None], *args) -> None:
        """Run *write* on the write thread, once the write before it is done."""
        self.wait()
        if self._thread is None:
            self._thread = ThreadPoolExecutor(max_workers=1, thread_name_prefix="qpx-writer")
        self._in_flight = self._thread.submit(write, *args)

    def wait(self) -> None:
        """Block until the write in flight is done, raising its error."""
        if self._in_flight is not None:
            self._in_flight.result()
            self._in_flight = None

    def settle(self) -> None:
        """Let the write in flight end before the file is discarded; its error is the one already being handled."""
        in_flight, self._in_flight = self._in_flight, None
        if in_flight is not None:
            in_flight.exception()

    def promote(self) -> None:
        """Atomically move the staged file onto the destination."""
        if not self.staging.exists():
            return
        os.replace(self.staging, self.path)

    def discard(self) -> None:
        """Close the staged file unfinished and remove it, leaving any existing destination intact."""
        writer, self.writer = self.writer, None
        if writer is not None:
            writer.abort()
        try:
            self.staging.unlink(missing_ok=True)
        except OSError as exc:  # pragma: no cover - best effort cleanup
            logger.warning("Could not remove staging file %s: %s", self.staging, exc)

    def shutdown(self) -> None:
        """Stop the write thread, once its write is done."""
        if self._thread is not None:
            self._thread.shutdown()
            self._thread = None
