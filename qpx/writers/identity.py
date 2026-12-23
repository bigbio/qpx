"""The id a writer derives for each row from its identity composite, or keeps from the producer."""

from __future__ import annotations

from typing import Sequence

import pyarrow as pa

from qpx.core.data.identity import IDENTITY_HASH_VERSION, derive_composite_id, derive_composite_ids
from qpx.writers.derived import arrow_owned
from qpx.writers.struct_lists import unpack_struct_lists


def _with_id(table: pa.Table, id_field: str, ids: pa.Array | pa.ChunkedArray) -> pa.Table:
    """*table* with *ids* as its required *id_field* column, in place of the one it has or first."""
    id_arrow_field = pa.field(id_field, pa.int64(), nullable=False)
    if id_field in table.schema.names:
        return table.set_column(table.schema.get_field_index(id_field), id_arrow_field, ids)
    return table.add_column(0, id_arrow_field, ids)


class IdentityMixin:
    """The derived identity of a writer's rows: the id field, its composite, and how each row's id is filled."""

    def _validate_identity_composite(self) -> None:
        """Reject composite fields absent from the effective writer schema."""
        effective_composite = self._identity_composite
        if effective_composite:
            identity_schema = (
                self._schema_class.get_extended_arrow_schema(self._columns.extensions)
                if self._columns.extensions
                else self._schema_class.get_arrow_schema()
            )
            available_fields = set(identity_schema.names)
            unknown_fields = [field for field in effective_composite if field not in available_fields]
            if unknown_fields:
                raise ValueError(
                    f"identity_composite contains fields outside the {self._schema_class.view_name} schema: {unknown_fields}"
                )

    @property
    def _identity_composite(self) -> tuple[str, ...] | None:
        """The effective identity_composite the id is derived from.

        A converter-supplied override (producer-specific composite) wins over the
        schema class attribute; ``None`` for views without any derived identity.
        """
        if self._identity.composite_override is not None:
            return self._identity.composite_override
        return getattr(self._schema_class, "identity_composite", None)

    @property
    def _id_field(self) -> str | None:
        """The single-column identity primary key (the id field), else None."""
        if not self._identity_composite:
            return None
        pk = self._schema_class.primary_key
        return pk[0] if len(pk) == 1 else None

    def _relaxed_id_schema(self) -> pa.Schema:
        """``arrow_schema`` with the derived-id field made nullable, so a batch or
        table can be materialized before :meth:`_fill_identity_table` fills the id
        (casting a null id to the required non-nullable field would otherwise fail).
        """
        id_field = self._id_field
        if id_field is None:
            return self.arrow_schema
        return pa.schema([f.with_nullable(True) if f.name == id_field else f for f in self.arrow_schema])

    def _check_required_non_null(self, obj) -> None:
        """Raise if any non-nullable schema column has nulls (Table or RecordBatch)."""
        for i, field in enumerate(self.arrow_schema):
            if not field.nullable and obj.column(i).null_count > 0:
                raise ValueError(
                    f"Column '{field.name}' has {obj.column(i).null_count} null(s) but is marked as required in the schema"
                )

    def _persisted_identity_values(self, table: pa.Table, fields: Sequence[str]) -> dict[str, list]:
        """Return columns used for row identity cast to their persisted schema types."""
        names = set(table.schema.names)
        schema = self.arrow_schema
        values: dict[str, list] = {}
        for field_name in fields:
            if field_name not in names:
                values[field_name] = [None] * table.num_rows
                continue
            column = table.column(field_name)
            field_type = schema.field(field_name).type
            if column.type != field_type:
                try:
                    column = column.cast(field_type)
                except (pa.ArrowInvalid, pa.ArrowTypeError, pa.ArrowNotImplementedError):
                    # Schema validation below reports incompatible source types.
                    pass
            values[field_name] = column.to_pylist()
        return values

    def _identity_values(
        self,
        existing: list,
        composite_values: dict[str, list],
        composite: Sequence[str],
        cv_lists: list | None,
        id_field: str,
    ) -> list[int]:
        """Preserve or derive row IDs, recording overridden producer IDs."""
        ids: list[int] = []
        for index, provided in enumerate(existing):
            if provided is not None and not self._should_override_provided_id(index, composite_values):
                self._identity.sources.add("provided")
                ids.append(provided)
                continue
            self._identity.sources.add("derived")
            if provided is not None:
                if cv_lists is not None:
                    params = list(cv_lists[index] or [])
                    provided_param = {"cv_name": f"provided_{id_field}", "cv_value": str(provided)}
                    if provided_param not in params:
                        params.append(provided_param)
                    cv_lists[index] = params
            ids.append(derive_composite_id({field: composite_values[field][index] for field in composite}, composite))
        return ids

    def _derived_ids(self, table: pa.Table, composite: Sequence[str]) -> pa.Array | None:
        """The id of every row derived column-wise, as _identity_values derives it; None when it must go row by row."""
        schema = self.arrow_schema
        columns: dict[str, pa.ChunkedArray | None] = {}
        for field_name in composite:
            if field_name not in table.schema.names:
                columns[field_name] = None
                continue
            column = table.column(field_name)
            field_type = schema.field(field_name).type
            if column.type != field_type:
                try:
                    column = column.cast(field_type)
                except (pa.ArrowInvalid, pa.ArrowTypeError, pa.ArrowNotImplementedError):
                    return None
            columns[field_name] = column
        ids = derive_composite_ids(columns, tuple(composite), table.num_rows)
        if ids is None:
            return None
        if table.num_rows:
            self._note_derived_rows(table)
        return arrow_owned(ids)

    def _note_derived_rows(self, _table: pa.Table) -> None:
        """Record that ids were derived for a table without provided ids."""
        self._identity.sources.add("derived")

    def _should_override_provided_id(self, _index: int, _composite_values: dict[str, list]) -> bool:
        """Return whether a producer id should be replaced for one row."""
        return self._identity.override_provided_ids

    def _keeps_every_id(self, table: pa.Table, id_field: str) -> bool:
        """Whether every row keeps its provided id, so the composite need not be read."""
        return (
            not self._identity.override_provided_ids and id_field in table.column_names and table.column(id_field).null_count == 0
        )

    def _derive_columns(self, table: pa.Table) -> pa.Table:
        """Fill the columns this view derives from the others; none by default."""
        return table

    def identified_table(self, table: pa.Table) -> pa.Table:
        """*table* with its id column filled as this writer would write it.

        Structs that the footer metadata of *table* declares are read back as lists. A table that lacks nullable
        columns of the schema besides the id, such as one read from a file of an earlier specification, is aligned
        to the schema first, so the columns derived from the others are filled. It keeps the footer metadata of
        that file. A table without a required column is left for validation to reject.
        """
        table = unpack_struct_lists(table, self.arrow_schema)
        names = set(table.schema.names) | {self._id_field}
        missing = [field for field in self._relaxed_id_schema() if field.name not in names]
        if missing and all(field.nullable for field in missing):
            table = self.align_table_to_schema(table).replace_schema_metadata(table.schema.metadata)
        return self._fill_identity_table(table)

    def _fill_identity_table(self, table: pa.Table) -> pa.Table:
        """Return *table* with its derived-id column present and non-null.

        The table is assumed to already match ``arrow_schema`` in every other
        column (callers build via ``arrow_schema`` or align first). Rows with a
        non-null id keep it; the rest are derived from the composite columns.
        In ``override_provided_ids`` mode the id is re-derived even when present,
        stashing the original as a ``provided_<id>`` cv_param. This is the single
        derivation point for every write path (record, table, DataFrame).
        """
        table = self._derive_columns(table)
        composite = self._identity_composite
        id_field = self._id_field
        if not composite or id_field is None:
            return table
        if self._keeps_every_id(table, id_field):
            self._identity.sources.add("provided")
            return _with_id(table, id_field, table.column(id_field).cast(pa.int64()))
        if id_field not in table.schema.names or table.column(id_field).null_count == table.num_rows:
            # No provided id: every id is derived, column by column when the types allow it.
            id_array = self._derived_ids(table, composite)
            if id_array is not None:
                return _with_id(table, id_field, id_array)
        return self._row_wise_identity(table, composite, id_field)

    def _row_wise_identity(self, table: pa.Table, composite: Sequence[str], id_field: str) -> pa.Table:
        """*table* with the id of each row kept or derived row by row, as :meth:`_fill_identity_table` fills it."""
        names = set(table.schema.names)
        # Hash the PERSISTED (schema-cast) value of each composite field so the id
        # is identical regardless of which write path built the table — e.g. a
        # float32 ``rt`` hashes to the same value whether it arrived as a raw
        # Python float (record path) or an already-cast float32 column (table path).
        composite_values = self._persisted_identity_values(table, composite)
        existing = table.column(id_field).to_pylist() if id_field in names else [None] * table.num_rows
        override = self._identity.override_provided_ids
        any_provided = any(provided is not None for provided in existing)
        if override and "cv_params" not in names and any_provided:
            raise ValueError(f"override_provided_ids requires a 'cv_params' column to preserve provided {id_field} values")
        # Only round-trip cv_params when there is a provided id to stash.
        cv_lists = table.column("cv_params").to_pylist() if (override and any_provided and "cv_params" in names) else None
        ids = self._identity_values(existing, composite_values, composite, cv_lists, id_field)
        if cv_lists is not None:
            cv_type = table.schema.field("cv_params").type
            table = table.set_column(
                table.schema.get_field_index("cv_params"),
                table.schema.field("cv_params"),
                pa.array(cv_lists, type=cv_type),
            )
        return _with_id(table, id_field, pa.array(ids, type=pa.int64()))

    def _identity_footer(self) -> dict[bytes, bytes]:
        """The footer entries of the effective composite; a single-column id field is also the primary key."""
        composite = self._identity_composite
        if not composite:
            return {}
        entries = {}
        id_field = self._id_field
        if id_field is not None:
            entries[b"primary_key"] = id_field.encode()
        entries[b"identity_composite"] = ",".join(composite).encode()
        entries[b"identity_hash_version"] = IDENTITY_HASH_VERSION.encode()
        return entries

    def identity_source_metadata(self) -> dict[bytes, bytes]:
        """The ``identity_source`` footer key for the ids written so far; empty before any."""
        sources = self._identity.sources
        if not sources:
            return {}
        source = next(iter(sources)) if len(sources) == 1 else "mixed"
        return {b"identity_source": source.encode()}
