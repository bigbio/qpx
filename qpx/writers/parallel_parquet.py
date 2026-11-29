"""Parquet files whose row groups are encoded on several threads, byte for byte as one pyarrow writer writes them.

Parquet encodes each column chunk of a row group from that group's rows alone, so a
row group written into memory by a writer with the same schema and options holds the
bytes one writer gives it in the file. :class:`ParallelParquetWriter` encodes the
groups so, on threads of their own, and appends them in order. It then moves the
offsets in their footer entries and offset indexes to where the groups land, and
writes the page indexes and the footer after them in the order one writer writes them.
A column chunk is likewise encoded from its own column alone, so a row group too
large to encode on one thread while the others idle is encoded a column at a time.
"""

from __future__ import annotations

from collections import deque
from concurrent.futures import Future, ThreadPoolExecutor

import pyarrow as pa
import pyarrow.parquet as pq

_MAGIC = b"PAR1"
# pyarrow latches a larger row group size to this many rows (pyarrow/_parquet.pyx).
_MAX_ROW_GROUP_ROWS = 64 * 1024 * 1024
# Row groups encoded at once by one writer.
_MAX_THREADS = 8
# Row groups of at least this many bytes are encoded a column at a time when they are too few to keep the threads busy.
_COLUMN_SPLIT_BYTES = 1024 * 1024

# Thrift compact protocol types.
_TRUE, _FALSE, _BYTE, _I16, _I32, _I64, _DOUBLE, _BINARY, _LIST, _SET, _MAP, _STRUCT = range(1, 13)

# Field ids of parquet.thrift used here.
_FILE_NUM_ROWS, _FILE_ROW_GROUPS = 3, 4
_GROUP_COLUMNS, _GROUP_TOTAL_BYTE_SIZE, _GROUP_NUM_ROWS, _GROUP_FILE_OFFSET = 1, 2, 3, 5
_GROUP_TOTAL_COMPRESSED_SIZE, _GROUP_ORDINAL = 6, 7
_CHUNK_FILE_OFFSET, _CHUNK_META_DATA = 2, 3
_CHUNK_OFFSET_INDEX, _CHUNK_OFFSET_INDEX_LENGTH, _CHUNK_COLUMN_INDEX, _CHUNK_COLUMN_INDEX_LENGTH = 4, 5, 6, 7
_META_PAGE_OFFSETS = (9, 10, 11)  # data, index and dictionary page offsets
_META_BLOOM_FILTER_OFFSET = 14
_OFFSET_INDEX_PAGES, _PAGE_OFFSET = 1, 1


class _Reader:
    """Decode Thrift compact values, a struct into the list of its ``[field id, type, value]``, keeping what re-encodes them exactly."""

    __slots__ = ("_data", "_pos")

    def __init__(self, data):
        self._data = data
        self._pos = 0

    def value(self, kind: int):
        """The next value, of Thrift compact type *kind*."""
        read = self._READ.get(kind)
        if read is None:
            raise ValueError(f"Thrift compact type {kind} is unknown")
        return read(self)

    def struct(self) -> list[list]:
        """The next struct, as the list of its fields' ``[field id, type, value]``."""
        fields = []
        last = 0
        while True:
            header = self._byte()
            if not header:
                return fields
            kind, delta = header & 0x0F, header >> 4
            last = last + delta if delta else self._zigzag()
            # A boolean field holds its value in its type.
            fields.append([last, kind, kind == _TRUE if kind in (_TRUE, _FALSE) else self.value(kind)])

    def _byte(self) -> int:
        value = self._data[self._pos]
        self._pos += 1
        return value

    def _varint(self) -> int:
        shift = result = 0
        while True:
            byte = self._byte()
            result |= (byte & 0x7F) << shift
            if byte < 0x80:
                return result
            shift += 7

    def _zigzag(self) -> int:
        value = self._varint()
        return (value >> 1) ^ -(value & 1)

    def _bytes(self, size: int) -> bytes:
        value = bytes(self._data[self._pos : self._pos + size])
        self._pos += size
        return value

    def _double(self) -> bytes:
        return self._bytes(8)

    def _binary(self) -> bytes:
        return self._bytes(self._varint())

    def _list(self) -> tuple[int, list]:
        header = self._byte()
        size, element = header >> 4, header & 0x0F
        if size == 15:
            size = self._varint()
        return element, [self.value(element) for _ in range(size)]

    def _map(self) -> tuple[int, int, list]:
        size = self._varint()
        if not size:
            return 0, 0, []
        types = self._byte()
        key, value = types >> 4, types & 0x0F
        return key, value, [(self.value(key), self.value(value)) for _ in range(size)]

    # The reader of each type. A boolean inside a collection is a byte of its own, kept as it is.
    _READ = {
        _TRUE: _byte,
        _FALSE: _byte,
        _BYTE: _byte,
        _I16: _zigzag,
        _I32: _zigzag,
        _I64: _zigzag,
        _DOUBLE: _double,
        _BINARY: _binary,
        _LIST: _list,
        _SET: _list,
        _MAP: _map,
        _STRUCT: struct,
    }


def _varint(out: bytearray, value: int) -> None:
    while value > 0x7F:
        out.append(value & 0x7F | 0x80)
        value >>= 7
    out.append(value)


def _zigzag(out: bytearray, value: int) -> None:
    _varint(out, (value << 1) ^ (value >> 63))


def _write_value(out: bytearray, kind: int, value) -> None:
    if kind in (_TRUE, _FALSE, _BYTE):
        out.append(value)
    elif kind in (_I16, _I32, _I64):
        _zigzag(out, value)
    elif kind == _DOUBLE:
        out += value
    elif kind == _BINARY:
        _varint(out, len(value))
        out += value
    elif kind in (_LIST, _SET):
        element, items = value
        if len(items) < 15:
            out.append(len(items) << 4 | element)
        else:
            out.append(0xF0 | element)
            _varint(out, len(items))
        for item in items:
            _write_value(out, element, item)
    elif kind == _MAP:
        key, item, pairs = value
        _varint(out, len(pairs))
        if pairs:
            out.append(key << 4 | item)
            for first, second in pairs:
                _write_value(out, key, first)
                _write_value(out, item, second)
    else:
        _write_struct(out, value)


def _write_struct(out: bytearray, fields: list[list]) -> None:
    last = 0
    for field_id, kind, value in fields:
        if kind in (_TRUE, _FALSE):
            kind = _TRUE if value else _FALSE
        delta = field_id - last
        if 0 < delta <= 15:
            out.append(delta << 4 | kind)
        else:
            out.append(kind)
            _zigzag(out, field_id)
        if kind not in (_TRUE, _FALSE):
            _write_value(out, kind, value)
        last = field_id
    out.append(0)


def _encoded(fields: list[list]) -> bytes:
    out = bytearray()
    _write_struct(out, fields)
    return bytes(out)


def _field(fields: list[list], field_id: int) -> list | None:
    return next((entry for entry in fields if entry[0] == field_id), None)


def _move(fields: list[list], field_id: int, shift: int) -> None:
    entry = _field(fields, field_id)
    # Zero is no offset: pyarrow writes it for the deprecated ColumnChunk.file_offset.
    if entry is not None and entry[2]:
        entry[2] += shift


def _unsigned(buffer: pa.Buffer) -> memoryview:
    """The bytes of *buffer* as unsigned integers: a pyarrow buffer exports signed ones."""
    return memoryview(buffer).cast("B")


def _footer(data: memoryview) -> tuple[list[list], int]:
    """The decoded footer of the Parquet file in *data*, and where it starts."""
    length = int.from_bytes(data[-8:-4], "little")
    start = len(data) - 8 - length
    return _Reader(data[start:-8]).struct(), start


def parquet_writer(where, schema: pa.Schema, **options) -> pq.ParquetWriter | ParallelParquetWriter:
    """A writer of the file ``pq.ParquetWriter(where, schema, **options)`` writes, its row groups encoded at once.

    Before pyarrow 17 a writer cannot add footer keys, which the footer of
    :class:`ParallelParquetWriter` replays, so it is the pyarrow writer there.
    """
    if not hasattr(pq.ParquetWriter, "add_key_value_metadata"):
        return pq.ParquetWriter(where, schema, **options)
    return ParallelParquetWriter(where, schema, encoding_threads(), **options)


def release_freed_memory() -> None:
    """Return to the OS the memory the calling thread freed, when Arrow allocates with mimalloc.

    mimalloc returns the pages a thread freed only as that thread allocates again, so the
    threads of a pool, idle between tasks or exited, kept them: 300 MB of a large FragPipe
    conversion and 1 GB of a large DIA-NN one. The system allocator's release trims every
    arena, which cost a tenth of the conversion time, so it is left alone.
    """
    pool = pa.default_memory_pool()
    if pool.backend_name == "mimalloc":
        pool.release_unused()


def encoding_threads() -> int:
    """Row groups to encode at once: the CPUs the command may use, at most :data:`_MAX_THREADS`."""
    from qpx.core.threads import command_cpus

    return min(command_cpus(), _MAX_THREADS)


class ParallelParquetWriter:
    """Write the file a ``pq.ParquetWriter(where, schema, **options)`` writes, encoding *threads* row groups at once.

    :meth:`write_table` cuts a table into row groups as the pyarrow writer does,
    so the row groups and their pages are the ones it writes.
    """

    def __init__(self, where, schema: pa.Schema, threads: int, **options):
        self._schema = schema
        self._options = options
        self._threads = threads
        self._pool = ThreadPoolExecutor(max_workers=threads, thread_name_prefix="qpx-encode")
        self._encoding: deque[list[Future]] = deque()
        # Set when a write raised: as a pyarrow writer after a failed write, close() then
        # leaves the file unfinished and raises nothing.
        self._failed = False
        self._file = _AssembledFile(where, schema, options)

    def write_table(self, table: pa.Table, row_group_size: int) -> None:
        """Write *table* in row groups of *row_group_size* rows; a table without rows is one empty row group."""
        size = min(row_group_size, _MAX_ROW_GROUP_ROWS)
        offsets = range(0, table.num_rows, size) if table.num_rows else (0,)
        # A table the schema does not hold stays whole, for the writer of its group to refuse as pyarrow does.
        split = (
            len(offsets) < self._threads
            and table.nbytes >= _COLUMN_SPLIT_BYTES
            and table.schema.equals(self._schema, check_metadata=False)
        )
        for offset in offsets:
            group = table.slice(offset, size)
            if split:
                parts = [
                    self._pool.submit(self._encode, group.select([i]), pa.schema([field])) for i, field in enumerate(self._schema)
                ]
            else:
                parts = [self._pool.submit(self._encode, group, self._schema)]
            self._encoding.append(parts)
        # Encoded groups wait in memory until those before them are written.
        self._append_encoded(self._threads)

    def add_key_value_metadata(self, key_value_metadata: dict) -> None:
        """Add footer keys, as ``pq.ParquetWriter.add_key_value_metadata`` does."""
        self._file.add_key_value_metadata(key_value_metadata)

    def footer_file(self) -> pa.Buffer:
        """The file of no rows with the footer this writer writes, as it stands; no keys can be added after."""
        return self._file.footer_file()

    def replace_footer(self, schema: pa.Schema) -> None:
        """Write the footer a writer of *schema* writes, with its keys, instead of this writer's."""
        self._file.replace_footer(schema)

    def close(self) -> None:
        """Write the row groups still encoding, the page indexes and the footer."""
        try:
            if not self._failed:
                self._append_encoded(0)
                self._file.finish()
        finally:
            for parts in self._encoding:
                for part in parts:
                    part.cancel()
            self._pool.shutdown()
            # The threads have exited: what they freed is returned from this one.
            release_freed_memory()
            self._file.close()

    def _append_encoded(self, encoding: int) -> None:
        """Append the encoded row groups, in order, until *encoding* of them are left."""
        try:
            while len(self._encoding) > encoding:
                self._file.append([part.result() for part in self._encoding.popleft()])
        except BaseException:
            self._failed = True
            raise

    def _encode(self, table: pa.Table, schema: pa.Schema) -> pa.Buffer:
        """The Parquet file of *table*, of the columns of *schema*, as one row group."""
        sink = pa.BufferOutputStream()
        writer = pq.ParquetWriter(sink, schema, **self._options)
        writer.write_table(table, row_group_size=max(1, table.num_rows))
        writer.close()
        encoded = sink.getvalue()
        # The thread may idle until the next row group: what the encoding freed is returned now.
        release_freed_memory()
        return encoded


class _AssembledFile:
    """The file of a :class:`ParallelParquetWriter`, assembled from row groups encoded as files of their own.

    The pages of each group are appended in order and their offsets moved to where they
    land; :meth:`finish` then writes the page indexes and the footer after them, in the
    order one writer writes them. The footer is that of a writer of no rows, which takes
    the footer keys as they are added.
    """

    def __init__(self, where, schema: pa.Schema, options: dict):
        self._options = options
        self._footer_sink = pa.BufferOutputStream()
        self._footer_writer = pq.ParquetWriter(self._footer_sink, schema, **options)
        # Per row group appended: its footer entry and, per column, its column index bytes and offset index bytes.
        self._groups: list[tuple[list[list], list[tuple[bytes | None, bytes | None]]]] = []
        # The stream the pyarrow writer opens for a local path.
        self._file = pa.OSFile(str(where), "wb")
        self._file.write(_MAGIC)

    def add_key_value_metadata(self, key_value_metadata: dict) -> None:
        """Add footer keys."""
        self._footer_writer.add_key_value_metadata(key_value_metadata)

    def footer_file(self) -> pa.Buffer:
        """The file of no rows with the footer, as it stands; no keys can be added after."""
        self._footer_writer.close()
        return self._footer_sink.getvalue()

    def replace_footer(self, schema: pa.Schema) -> None:
        """Make the footer that of a writer of *schema*, with its keys."""
        self._footer_sink = pa.BufferOutputStream()
        self._footer_writer = pq.ParquetWriter(self._footer_sink, schema, **self._options)

    def append(self, parts: list[pa.Buffer]) -> None:
        """Append a row group encoded as files of one row group each, of its columns in order, and keep its footer entry and page indexes."""
        group: list[list] | None = None
        indexes: list[tuple[bytes | None, bytes | None]] = []
        for encoded in parts:
            data = _unsigned(encoded)
            footer, end = _footer(data)
            (part,) = _field(footer, _FILE_ROW_GROUPS)[2][1]
            chunks = _field(part, _GROUP_COLUMNS)[2][1]
            for chunk in chunks:
                if _field(_field(chunk, _CHUNK_META_DATA)[2], _META_BLOOM_FILTER_OFFSET) is not None:
                    raise NotImplementedError("bloom filters are not moved")
                # The page indexes, then the footer, follow the pages.
                for field_id in (_CHUNK_OFFSET_INDEX, _CHUNK_COLUMN_INDEX):
                    entry = _field(chunk, field_id)
                    if entry is not None:
                        end = min(end, entry[2])
            shift = self._file.tell() - len(_MAGIC)
            self._file.write(data[len(_MAGIC) : end])
            for chunk in chunks:
                _move(chunk, _CHUNK_FILE_OFFSET, shift)
                meta = _field(chunk, _CHUNK_META_DATA)[2]
                for field_id in _META_PAGE_OFFSETS:
                    _move(meta, field_id, shift)
                indexes.append((_page_index(data, chunk, _CHUNK_COLUMN_INDEX), _moved_offset_index(data, chunk, shift)))
            _move(part, _GROUP_FILE_OFFSET, shift)
            if group is None:
                group = part
                continue
            # A row group's chunks and sizes are those of its columns, its file offset that of its first column.
            _field(group, _GROUP_COLUMNS)[2][1].extend(chunks)
            for field_id in (_GROUP_TOTAL_BYTE_SIZE, _GROUP_TOTAL_COMPRESSED_SIZE):
                entry = _field(group, field_id)
                if entry is not None:
                    entry[2] += _field(part, field_id)[2]
        ordinal = _field(group, _GROUP_ORDINAL)
        if ordinal is not None:
            ordinal[2] = len(self._groups)
        self._groups.append((group, indexes))

    def finish(self) -> None:
        """Write every column index, then every offset index, then the footer, as one writer orders them."""
        for field_id, position in ((_CHUNK_COLUMN_INDEX, 0), (_CHUNK_OFFSET_INDEX, 1)):
            for group, indexes in self._groups:
                for chunk, index in zip(_field(group, _GROUP_COLUMNS)[2][1], indexes):
                    if index[position] is not None:
                        _field(chunk, field_id)[2] = self._file.tell()
                        _field(chunk, field_id + 1)[2] = len(index[position])
                        self._file.write(index[position])
        footer, _ = _footer(_unsigned(self.footer_file()))
        groups = [group for group, _ in self._groups]
        _field(footer, _FILE_NUM_ROWS)[2] = sum(_field(group, _GROUP_NUM_ROWS)[2] for group in groups)
        _field(footer, _FILE_ROW_GROUPS)[2] = (_STRUCT, groups)
        encoded = _encoded(footer)
        self._file.write(encoded)
        self._file.write(len(encoded).to_bytes(4, "little"))
        self._file.write(_MAGIC)

    def close(self) -> None:
        """Close the file, finished or not."""
        if self._footer_writer.is_open:
            self._footer_writer.close()
        self._file.close()


def _page_index(data: memoryview, chunk: list[list], field_id: int) -> bytes | None:
    """The bytes of the page index at *field_id* of *chunk*, None without one."""
    offset = _field(chunk, field_id)
    if offset is None:
        return None
    return bytes(data[offset[2] : offset[2] + _field(chunk, field_id + 1)[2]])


def _moved_offset_index(data: memoryview, chunk: list[list], shift: int) -> bytes | None:
    """The offset index of *chunk* with its page offsets moved by *shift*, None without one."""
    index = _page_index(data, chunk, _CHUNK_OFFSET_INDEX)
    if index is None:
        return None
    decoded = _Reader(index).struct()
    for page in _field(decoded, _OFFSET_INDEX_PAGES)[2][1]:
        _move(page, _PAGE_OFFSET, shift)
    return _encoded(decoded)
