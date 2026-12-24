"""Pack logical name-value lists into the writer's fixed Parquet structs, and turn those of a file back into lists."""

import json

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.core.engine import scratch_connection
from qpx.core.struct_lists import STRUCT_LISTS_FOOTER_KEY, file_layouts, restore_table

_ENTRY_FIELDS = {
    "additional_scores": ("score_name", "score_value", pa.float64()),
    "cv_params": ("cv_name", "cv_value", pa.string()),
}


def struct_schema(schema: pa.Schema, layouts: dict[str, list[dict]]) -> pa.Schema:
    """Declare the nonempty fixed layouts and give their fields the fixed value types."""
    physical = {column: layout for column, layout in layouts.items() if layout}
    if not physical:
        return schema
    fields = [
        field.with_type(pa.struct([pa.field(entry["name"], _ENTRY_FIELDS[field.name][2]) for entry in physical[field.name]]))
        if field.name in physical
        else field
        for field in schema
    ]
    metadata = {**schema.metadata, STRUCT_LISTS_FOOTER_KEY: json.dumps(physical, separators=(",", ":")).encode()}
    return pa.schema(fields, metadata=metadata)


def _pack_column(column: pa.ListArray, layout: list[dict], field: pa.Field, source: str) -> pa.Array:
    """Scatter each named entry's value to its parent row in the corresponding struct field."""
    name_field, value_field, _ = _ENTRY_FIELDS[field.name]
    entries = column.flatten()
    names = entries.field(name_field)
    layout_names = pa.array([entry["name"] for entry in layout], type=pa.string())
    codes = pc.call_function("index_in", [names], options=pc.SetLookupOptions(layout_names))
    if codes.null_count:
        unknown = names.filter(codes.is_null())[0].as_py()
        raise ValueError(f"{source} {field.name}: name {unknown!r} is outside the fixed layout")
    values = entries.field(value_field)
    if values.null_count:
        # A null field means no entry, so a listed name must carry a value.
        raise ValueError(f"{source} {field.name}: name {names.filter(values.is_null())[0].as_py()!r} has a null value")
    if not layout:
        return column
    if field.name == "additional_scores":
        directions = pc.take(pa.array([entry["higher_better"] for entry in layout]), codes)
        disagree = pc.fill_null(pc.call_function("not_equal", [entries.field("higher_better"), directions]), True)
        if disagree.true_count:
            name = names.filter(disagree)[0].as_py()
            raise ValueError(f"{source} {field.name}: name {name!r} has another higher_better than the fixed layout")

    # Use the visible list lengths: flatten skips children hidden by a null list.
    lengths = pc.fill_null(pc.call_function("list_value_length", [column]), 0).to_numpy()
    parents = np.repeat(np.arange(len(column)), lengths)
    codes = codes.to_numpy()
    # Row r of field c takes entry indices[c, r]; -1 where the row has no such entry.
    indices = np.full((field.type.num_fields, len(column)), -1, dtype=np.int32 if len(codes) < 2**31 else np.int64)
    indices[codes, parents] = np.arange(len(codes))
    if np.count_nonzero(indices >= 0) != len(codes):
        for code, child in enumerate(field.type):
            if (np.diff(parents[codes == code]) == 0).any():
                raise ValueError(f"{source} {field.name}: duplicate name {child.name!r} in one row")
    children = [pc.take(values, pa.array(row, mask=row < 0)) for row in indices]
    return pa.StructArray.from_arrays(children, fields=list(field.type), mask=column.is_null())


def pack_struct_lists(table: pa.Table, schema: pa.Schema, layouts: dict[str, list[dict]], source: str) -> pa.Table:
    """Apply the selected layouts while keeping every other column as supplied.

    A column already in its fixed struct is kept too, in one chunk as packing
    gives it: chunk boundaries move the Parquet page and dictionary breaks.
    """
    for column, layout in layouts.items():
        index = table.schema.get_field_index(column)
        field = schema.field(column)
        values = table.column(index).combine_chunks()
        if not layout or values.type != field.type:
            values = _pack_column(values, layout, field, source)
        table = table.set_column(index, field, values)
    return table


def unpack_struct_lists(table: pa.Table, schema: pa.Schema) -> pa.Table:
    """*table* with the structs that its footer metadata declares, as pq.read_table() returns them, as the lists of *schema*."""
    layouts = file_layouts(table.schema.metadata)
    if not layouts:
        return table
    metadata = {key: value for key, value in table.schema.metadata.items() if key != STRUCT_LISTS_FOOTER_KEY}
    held = {field.name: layouts[field.name] for field in table.schema if field.name in layouts and pa.types.is_struct(field.type)}
    with scratch_connection() as con:
        table = restore_table(con, table, held)
    for name in held:
        field = schema.field(name)
        table = table.set_column(table.schema.get_field_index(name), field, table.column(name).cast(field.type))
    return table.replace_schema_metadata(metadata)
