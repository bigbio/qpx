"""Opaque identity hashing for QPX view primary keys.

The ``feature``, ``psm`` and ``pg`` views each carry a single mandatory
identity column (``feature_id`` / ``psm_id`` / ``pg_id``) that is the primary
key of the view. When no producer ID is supplied, the *writer* derives an
**opaque** signed 64-bit integer deterministically from a footer-declared
composite of existing columns (the view's ``identity_composite``). It is not
meant to be parsed or reversed — it is only an identity/equality token.

Because the id is a fixed-width hash of the composite, distinct composites can
in principle collide onto the same id. That is not silently tolerated: the id
is the primary key, and the primary-key **uniqueness** validation
(``duplicate_pk``) catches any collision, so a real clash surfaces as a
validation issue rather than a silent data loss.
"""

from __future__ import annotations

import hashlib
import json
import math
from json.encoder import encode_basestring_ascii

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

# Stamped in the footer of every file with derived ids. It moves when the bytes or
# the hash below change; a change of composite shows in ``identity_composite``.
IDENTITY_HASH_VERSION = "1"
# Composite list fields whose element order is not meaningful: grouped_runs is a
# set of raw files, and pg_accessions is a set of group members (the anchor/leader
# is carried separately). Hashing them as sets keeps the id stable across producers
# that emit the same membership in a different order.
SET_VALUED_FIELDS = ("grouped_runs", "pg_accessions")

# One encoder for every row: json.dumps with these options builds a new encoder per
# call. JSON encodes a tuple exactly like a list, so values need no conversion.
_CANONICAL_JSON = json.JSONEncoder(separators=(",", ":"), sort_keys=True, ensure_ascii=True)


def canonical(values: list, *, unordered_list_indices: tuple[int, ...] = ()) -> bytes:
    """Encode composite *values* into a canonical byte string.

    Uses canonical JSON (fixed separators, sorted keys). JSON quotes and escapes
    strings, so — unlike a plain delimiter join — distinct composites can never
    alias to the same bytes even when list elements or fields contain the
    delimiters themselves (e.g. run names with commas/brackets): ``["a,b", "c"]``
    and ``["a", "b,c"]`` encode differently. ``None`` becomes JSON ``null``.
    List order and duplicate elements are preserved unless its top-level
    position is explicitly listed in *unordered_list_indices*. QPX uses that
    exception for set-valued fields such as ``grouped_runs`` and
    ``pg_accessions``; ordered identifiers such as a multi-component ``scan``
    keep their component order.
    """
    normalized = list(values)
    for index in unordered_list_indices:
        value = normalized[index]
        if isinstance(value, (list, tuple)):
            by_encoding = {_CANONICAL_JSON.encode(item): item for item in value}
            normalized[index] = [by_encoding[key] for key in sorted(by_encoding)]
    return _CANONICAL_JSON.encode(normalized).encode("utf-8")


def derive_id(values: list, *, unordered_list_indices: tuple[int, ...] = ()) -> int:
    """Derive a signed 64-bit opaque identity from composite *values*.

    Uses BLAKE2b truncated to 8 bytes. The identity is opaque; uniqueness is
    guaranteed not by construction but by the primary-key uniqueness validation.
    """
    encoded = canonical(values, unordered_list_indices=unordered_list_indices)
    return int.from_bytes(hashlib.blake2b(encoded, digest_size=8).digest(), "big", signed=True)


def derive_composite_id(row: dict, composite: tuple[str, ...]) -> int:
    """Derive the id of a row from its persisted values of the *composite* fields, in that order."""
    unordered = tuple(index for index, field in enumerate(composite) if field in SET_VALUED_FIELDS)
    return derive_id([row[field] for field in composite], unordered_list_indices=unordered)


# Rows encoded and hashed per pass of derive_composite_ids, bounding the bytes held at once,
# and the Arrow bytes of their composite columns in a pass: the JSON of a row is about as
# long as its values, so wide rows (a grouped_runs of many fractions) take fewer rows a pass
# and its JSON stays within the 2 GiB of a string array.
_ROWS_PER_PASS = 1 << 20
_BYTES_PER_PASS = 256 << 20
# Joins the elements of one list into a lookup key; a list holding it is encoded row by row.
_ELEMENT_SEPARATOR = "\x1f"


def _encoded_once(keys: pa.Array, fragments_of) -> pa.Array:
    """The canonical JSON of each row, encoded once per distinct key; *fragments_of* encodes the dictionary."""
    encoded = pc.dictionary_encode(keys)
    return pc.take(pa.array(fragments_of(encoded.dictionary), pa.string()), encoded.indices)


def _string_fragments(dictionary: pa.Array) -> list[str]:
    """The canonical JSON of each string, as the encoder writes a str with ensure_ascii."""
    return list(map(encode_basestring_ascii, dictionary.to_pylist()))


def _float_json(value: float) -> str:
    """The canonical JSON of a float: its repr when finite, as the encoder writes it, without building an encoder per value."""
    return float.__repr__(value) if math.isfinite(value) else _CANONICAL_JSON.encode(value)


def _float_fragments(values: np.ndarray) -> list[str]:
    """The canonical JSON of each float in *values*."""
    if np.isfinite(values).all():
        return list(map(float.__repr__, values.tolist()))
    return list(map(_float_json, values.tolist()))


def _list_fragments(values: pa.Array, unordered: bool) -> pa.Array | None:
    """The canonical JSON of each list of strings or integers; None when an element is null or holds the separator."""
    items = pc.list_flatten(values)
    if items.null_count:
        return None
    if pa.types.is_integer(items.type):
        parse = int
        items = pc.cast(items, pa.string())
    elif pa.types.is_string(items.type) or pa.types.is_large_string(items.type):
        parse = str
        if pc.any(pc.match_substring(items, _ELEMENT_SEPARATOR)).as_py():
            return None
    else:
        return None
    lengths = pc.list_value_length(values)
    offsets = np.zeros(len(values) + 1, dtype=np.int64)
    np.cumsum(pc.fill_null(lengths, 0).to_numpy(), out=offsets[1:])
    if parse is int and not unordered:
        # The JSON of an ordered list of integers is their decimal digits, comma separated, in brackets.
        joined = pc.binary_join(pa.LargeListArray.from_arrays(pa.array(offsets), items), ",")
        return pc.if_else(pc.equal(lengths, 0), "[]", pc.binary_join_element_wise("[", joined, "]", ""))
    keys = pc.binary_join(pa.LargeListArray.from_arrays(pa.array(offsets), items), _ELEMENT_SEPARATOR)
    unordered_indices = (0,) if unordered else ()

    def lists(dictionary: pa.Array) -> list:
        # An empty key also stands for an empty list, replaced below; a list of integers is never empty-keyed.
        return [
            [parse(item) for item in key.split(_ELEMENT_SEPARATOR)] if key or parse is str else []
            for key in dictionary.to_pylist()
        ]

    encoded = pc.dictionary_encode(keys)
    fragments = pa.array(
        [canonical([value], unordered_list_indices=unordered_indices)[1:-1].decode() for value in lists(encoded.dictionary)],
        pa.string(),
    )
    return pc.if_else(pc.equal(lengths, 0), "[]", pc.take(fragments, encoded.indices))


def _fragments(values: pa.Array, unordered: bool) -> pa.Array | None:
    """The canonical JSON of each value, null where it is null; None for a type only the row-wise encoder takes."""
    dtype = values.type
    if pa.types.is_string(dtype) or pa.types.is_large_string(dtype):
        return _encoded_once(values, _string_fragments)
    if pa.types.is_boolean(dtype):
        return pc.if_else(values, "true", "false")
    if pa.types.is_integer(dtype):
        return pc.cast(values, pa.string())
    if pa.types.is_float32(dtype) or pa.types.is_float64(dtype):
        # Keyed by the bits, so that -0.0 and 0.0 keep their own encoding.
        bits, floats = (pa.int32(), np.float32) if pa.types.is_float32(dtype) else (pa.int64(), np.float64)
        return _encoded_once(values.view(bits), lambda dictionary: _float_fragments(dictionary.to_numpy().view(floats)))
    if pa.types.is_list(dtype) or pa.types.is_large_list(dtype):
        return _list_fragments(values, unordered)
    return None


def _hashes(rows: pa.Array) -> np.ndarray:
    """The signed 64-bit BLAKE2b id of each row's canonical bytes, as derive_id computes it."""
    offsets = np.frombuffer(rows.buffers()[1], dtype=np.int32, count=len(rows) + 1, offset=rows.offset * 4).tolist()
    data = rows.buffers()[2].to_pybytes()
    blake2b = hashlib.blake2b
    digests = b"".join([blake2b(data[start:end], digest_size=8).digest() for start, end in zip(offsets, offsets[1:])])
    return np.frombuffer(digests, dtype=">i8").astype(np.int64)


def derive_composite_ids(columns: dict, composite: tuple[str, ...], num_rows: int) -> np.ndarray | None:
    """derive_composite_id of every row, from *columns*, the persisted composite fields (None for an absent field).

    Each column is encoded with the same JSON encoder, once per distinct value, and
    the rows are hashed as derive_id hashes them. None when a field holds a type
    or a value (a null list element, a separator in a list element) that only the
    row-wise derive_composite_id encodes.
    """
    ids = []
    size = sum(column.nbytes for column in columns.values() if column is not None)
    rows_per_pass = max(1, min(_ROWS_PER_PASS, _BYTES_PER_PASS * num_rows // max(size, 1)))
    for start in range(0, num_rows, rows_per_pass):
        length = min(rows_per_pass, num_rows - start)
        fragments = []
        for field in composite:
            column = columns[field]
            if column is None:
                fragments.append(pa.scalar("null"))
                continue
            part = column.slice(start, length)
            part = _fragments(part.combine_chunks() if isinstance(part, pa.ChunkedArray) else part, field in SET_VALUED_FIELDS)
            if part is None:
                return None
            fragments.append(pc.fill_null(part, "null"))
        rows = pc.binary_join_element_wise("[", pc.binary_join_element_wise(*fragments, ","), "]", "")
        if isinstance(rows, pa.Scalar):
            rows = pa.array([rows.as_py()] * length, pa.string())
        ids.append(_hashes(rows))
    return np.concatenate(ids) if ids else np.zeros(0, dtype=np.int64)
