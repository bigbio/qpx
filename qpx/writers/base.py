"""BaseWriter — batched Parquet writer with schema validation."""

from __future__ import annotations

import base64
import datetime
import logging
import uuid
from dataclasses import dataclass
from dataclasses import field as dataclass_field
from pathlib import Path
from typing import TYPE_CHECKING, Container, Optional, Sequence

import pyarrow as pa
import pyarrow.parquet as pq

from qpx._version import __version__
from qpx.core.data.schema import (
    _SCAN_FORMAT_VIEWS,
    _scan_format_issues,
    _scan_format_violations,
    pg_referential_issues_from_parquet,
)
from qpx.core.engine import scratch_connection
from qpx.core.sql import literal_path, sql_build, validate_identifier
from qpx.core.struct_tables import FIXED_STRUCT_TABLES
from qpx.version import QPX_SPEC_VERSION, UNIQUE_DEFINITION_FOOTER_KEY
from qpx.writers.encoding import ROW_GROUP_BYTES, ROW_GROUP_ROWS, RowGroupQueue, row_group_rows
from qpx.writers.identity import IdentityMixin
from qpx.writers.parallel_parquet import ParallelParquetWriter
from qpx.writers.staging import StagedParquet
from qpx.writers.struct_lists import pack_struct_lists, struct_schema, unpack_struct_lists

if TYPE_CHECKING:
    import pandas as pd

logger = logging.getLogger(__name__)

MANTISSA_BITS_FOOTER_KEY = b"qpx.mantissa_bits"


def _cast_column(column: pa.ChunkedArray, target: pa.DataType) -> pa.ChunkedArray | pa.Array:
    """Cast *column*; a null struct read back from DuckDB has null children, which a required child field refuses."""
    try:
        return column.cast(target)
    except pa.ArrowInvalid:
        return pa.array(column.to_pylist(), type=target)


def records_table(records: list[dict], schema: pa.Schema) -> pa.Table:
    """``pa.Table.from_pylist(records, schema=schema)``, reading each record once: from_pylist gathers every column in Python first."""
    return pa.Table.from_struct_array(pa.array(records, type=pa.struct(list(schema)))).replace_schema_metadata(schema.metadata)


@dataclass
class _IdentityState:
    """A writer's identity composite override, whether it re-derives provided ids, and where the ids written so far came from."""

    composite_override: tuple[str, ...] | None
    # Override mode (e.g. consensusXML): re-derive the id even when the
    # producer supplied one, stashing the original as a cv_param so it is
    # preserved/traceable.
    override_provided_ids: bool = False
    sources: set[str] = dataclass_field(default_factory=set)


@dataclass(frozen=True)
class _WriterColumns:
    """Extra logical fields and the selected physical layouts."""

    extensions: list[str]
    struct_layouts: dict[str, list[dict]]


@dataclass
class _BufferedRows:
    """Rows written but not yet handed to the file: records and table rows short of a batch, and batches short of a row group."""

    batch_size: int
    # Tables and flushed batches that do not fill a row group yet: the next one
    # or close() completes the group, so consecutive writes share row groups.
    pending: RowGroupQueue
    # Records short of a batch; PgWriter keeps its exploded tables here.
    records: list = dataclass_field(default_factory=list)
    # Rows of record tables not yet written: write_record_table writes whole batch_size slices.
    table: Optional[pa.Table] = None

    def clear(self) -> None:
        """Drop the buffered rows without writing them."""
        self.records = []
        self.table = None
        self.pending.clear()


class _BareAccessions:
    """Whether a file stores bare accessions (accession_normalizer.written_bare), and how many it changed.

    ``stored`` is None until the first row groups show whether the file has an accession to
    change, as the normalization post-pass sees it.
    """

    def __init__(self, path: Path):
        from qpx.transforms.accession_normalizer import writes_bare

        self.stored: bool | None = None if writes_bare(path) else False
        self.changed = 0

    def rewrite(self, table: pa.Table) -> pa.Table:
        """*table* as the normalization post-pass rewrites it, once the first row groups have an accession to change.

        The post-pass reads each row group back as one batch, fills the null pg_names of
        every batch and writes each group as one chunk, encoded as its first group measures
        smallest. A file whose first groups have nothing to change, or whose rows are so large
        that the post-pass might cut its groups otherwise, is left to the post-pass.
        """
        from qpx.transforms.accession_normalizer import _normalize_table, table_changes
        from qpx.transforms.protein_properties import _REWRITE_PROBE_ROWS

        changes, changed = table_changes(table)
        if self.stored is None:
            row_bytes = ROW_GROUP_BYTES // ROW_GROUP_ROWS // 2
            probe = table.slice(0, _REWRITE_PROBE_ROWS)
            self.stored = (
                bool(changes) and table.nbytes <= row_bytes * table.num_rows and probe.nbytes <= row_bytes * probe.num_rows
            )
            if not self.stored:
                return table
        self.changed += changed
        return _normalize_table(table.combine_chunks(), changes)

    def stamp(self, writer: ParallelParquetWriter, path: Path) -> None:
        """Give the file *writer* wrote to *path* with bare accessions the footer the normalization post-pass gives its rewrite."""
        from qpx.transforms.accession_normalizer import _normalization_footer, wrote_bare
        from qpx.transforms.protein_properties import rewritten_schema

        written = pq.ParquetFile(pa.BufferReader(writer.footer_file()))
        writer.replace_footer(rewritten_schema(written, _normalization_footer(written))[0])
        wrote_bare(path)
        logger.info("Stored bare accessions in %s as written (%d accession changes)", path.name, self.changed)


class BaseWriter(IdentityMixin):
    """
    Batched Parquet writer with schema validation.

    Usage:
        writer = FeatureWriter("output.feature.parquet", creator="quantms")
        writer.write_batch(records)   # list[dict] or pd.DataFrame
        writer.write_table(table)     # pa.Table
        writer.close()
    """

    _schema_class = None  # Override in subclasses
    # Keys a record may carry that the writer turns into schema columns.
    _record_only_keys: tuple[str, ...] = ()
    # What a footer says of the rows, which holds for them in another file too, such as the software that wrote
    # their fields: migrate knows andes' own rows by it. The writer states the other keys itself.
    _row_footer_keys: tuple[bytes, ...] = (
        b"creator",
        b"software_provider",
        b"scan_format",
        b"spectrum_content",
        MANTISSA_BITS_FOOTER_KEY,
        UNIQUE_DEFINITION_FOOTER_KEY,
    )

    def __init__(
        self,
        path: str | Path,
        creator: str = "qpx",
        software_provider: str = "qpx",
        compression: str = "zstd",
        batch_size: int = 100_000,
        scan_format: str | None = None,
        extra_columns: list[str] | None = None,
        override_provided_ids: bool = False,
        identity_composite: Optional[Sequence[str]] = None,
        *,
        struct_tables: str | None = None,
        struct_layouts: dict[str, list[dict]] | None = None,
    ):
        path = Path(path)
        self._staged = StagedParquet(path, compression)
        self._buffered = _BufferedRows(batch_size, RowGroupQueue(self._write_groups))
        self._warned_checks: set[str] = set()
        if struct_layouts is None:
            struct_layouts = FIXED_STRUCT_TABLES[struct_tables][self._schema_class.view_name] if struct_tables else {}
        self._columns = _WriterColumns(extra_columns or [], struct_layouts)
        self._bare = _BareAccessions(path)
        # Producer-specific identity composite override. When set, the writer
        # hashes THIS composite into the derived id (feature_id / psm_id / pg_id)
        # instead of the schema default, letting each converter declare the
        # measured keys its producer emits (bigbio/qpx#229). Stored as a tuple so
        # the footer stamps the effective composite via the ``_identity_composite``
        # property below.
        self._identity = _IdentityState(tuple(identity_composite) if identity_composite else None, override_provided_ids)
        self._validate_identity_composite()

        # Build Parquet footer metadata. Two distinct versions are stamped:
        #   qpx_version    — the on-disk *specification* version (QPX_SPEC_VERSION),
        #                    what readers check for format compatibility.
        #   writer_version — the *package* build (__version__, hatch-vcs), for
        #                    provenance/debugging only.
        self._file_metadata = {
            b"qpx_version": QPX_SPEC_VERSION.encode(),
            b"writer_version": __version__.encode(),
            b"creator": creator.encode(),
            b"file_type": self._schema_class._file_type.encode(),
            b"creation_date": datetime.datetime.now().isoformat().encode(),
            b"uuid": str(uuid.uuid4()).encode(),
            b"software_provider": software_provider.encode(),
            b"compression_format": compression.encode(),
        }
        if scan_format:
            self._file_metadata[b"scan_format"] = scan_format.encode()

        # Stamp the effective composite in the footer.
        self._file_metadata.update(self._identity_footer())

    def _warn_about_dropped_columns(self, names) -> None:
        """A column projected away is data lost, so say which; ``_`` marks a converter's transient hint."""
        dropped = sorted(name for name in names if name not in self.arrow_schema.names and not name.startswith("_"))
        if dropped:
            logger.warning(
                "%s writer drops columns outside the schema: %s. Declare extra_columns=['x_<namespace>_<name>'] to keep one.",
                self._schema_class.view_name,
                dropped,
            )

    def align_table_to_schema(self, table: pa.Table) -> pa.Table:
        """Project *table* onto the schema: keep matching columns, fill absent ones
        (e.g. the derived id or the optional cross-ref columns) with nulls, then
        cast. Structs that its footer metadata declares become lists again. The id is
        left nullable here so a not-yet-derived (null) id is valid; :meth:`write_table`
        is the single place that derives it, so the id is never derived twice (which in
        override mode would double-stash the provided id).
        """
        relaxed = self._relaxed_id_schema()
        table = unpack_struct_lists(table, relaxed)
        present = set(table.schema.names)
        self._warn_about_dropped_columns(present)
        n = table.num_rows
        columns = [_cast_column(table.column(f.name), f.type) if f.name in present else pa.nulls(n, type=f.type) for f in relaxed]
        return pa.Table.from_arrays(columns, schema=relaxed)

    @property
    def arrow_schema(self) -> pa.Schema:
        if self._columns.extensions:
            base = self._schema_class.get_extended_arrow_schema(self._columns.extensions)
        else:
            base = self._schema_class.get_arrow_schema()
        return base.with_metadata(self._file_metadata)

    @property
    def _parquet_schema(self) -> pa.Schema:
        return struct_schema(self.arrow_schema, self._columns.struct_layouts)

    def _guard(self, fn, *args, **kwargs):
        """Run a write, latching failure so close() can never promote the result."""
        try:
            return fn(*args, **kwargs)
        except BaseException:
            self._staged.failed = True
            raise

    def write_batch(self, records: list[dict]):
        """Accumulate records and flush when batch_size is reached."""
        self._guard(self._check_record_keys, records)
        return self._guard(self._write_batch, records)

    def flush(self) -> None:
        """Hand every row written so far to the write thread, which encodes them while the caller goes on.

        For a caller with other work before :meth:`close`, which waits for them. Rows
        written after a flush start a new row group.
        """
        self._guard(self._flush)

    def _flush(self) -> None:
        if self._buffered.records:
            self._write_arrow_batch(self._buffered.records)
            self._buffered.records = []
        if self._buffered.table is not None:
            self._write_filled_table(self._buffered.table.combine_chunks())
            self._buffered.table = None
        self._buffered.pending.flush()

    def set_scan_format(self, scan_format: str) -> None:
        """Declare a confirmed format before close, including after streamed batches."""
        self._guard(self._set_scan_format, scan_format)

    def keep_footer(self, footer: dict[bytes, bytes], without: Container[bytes] = ()) -> None:
        """State again what the *footer* of a file says of its rows, before they are written here, except the keys *without*."""
        kept = {key: footer[key] for key in self._row_footer_keys if key in footer and key not in without}
        self.add_footer_metadata(kept)

    def add_footer_metadata(self, entries: dict[bytes, bytes]) -> None:
        """Add footer keys before close, including after streamed batches."""
        self._guard(self._add_footer_metadata, entries)

    def _add_footer_metadata(self, entries: dict[bytes, bytes]) -> None:
        self._staged.wait()
        writer = self._staged.writer
        self._file_metadata.update(entries)
        if writer is not None:
            writer.add_key_value_metadata(entries)

    def _set_scan_format(self, scan_format: str) -> None:
        """Keep footer keys and the serialized Arrow schema in sync atomically."""
        self._staged.wait()
        writer = self._staged.writer
        self._file_metadata[b"scan_format"] = scan_format.encode()
        if writer is not None:
            writer.add_key_value_metadata(
                {
                    b"scan_format": self._file_metadata[b"scan_format"],
                    b"ARROW:schema": base64.b64encode(self._parquet_schema.serialize().to_pybytes()),
                }
            )

    def _check_record_keys(self, records: list[dict]) -> None:
        """Refuse a mistyped key, which would otherwise be an all-null column.

        Keys starting with an underscore are a converter's transient hints.
        """
        allowed = {*self.arrow_schema.names, *self._record_only_keys}
        unknown = {key for key in set().union(*records) if not key.startswith("_")} - allowed
        if unknown:
            raise ValueError(
                f"{self._schema_class.view_name} records have keys outside the schema: {sorted(unknown)}. "
                "Declare extra_columns=['x_<namespace>_<name>'] to keep a tool's own column."
            )

    def _write_batch(self, records: list[dict]):
        buffered = self._buffered
        buffered.records.extend(records)
        while len(buffered.records) >= buffered.batch_size:
            batch = buffered.records[: buffered.batch_size]
            buffered.records = buffered.records[buffered.batch_size :]
            self._write_arrow_batch(batch)

    @property
    def record_schema(self) -> pa.Schema:
        """The schema :meth:`write_batch` builds each batch of records on: ``arrow_schema`` with a nullable derived id."""
        return self._relaxed_id_schema()

    def write_record_table(self, table: pa.Table) -> pa.ChunkedArray:
        """Write *table*, built on :attr:`record_schema`, as :meth:`write_batch` writes its records; return its ids, if any.

        A converter that builds its batches
        column by column writes them through this: the rows go out in the same
        ``batch_size`` slices, so the file is the one its records would give.
        """
        return self._guard(self._write_record_table, table)

    def _write_record_table(self, table: pa.Table) -> pa.ChunkedArray:
        table = self._fill_identity_table(table)
        buffered = self._buffered
        rows = table if buffered.table is None else pa.concat_tables([buffered.table, table])
        while rows.num_rows >= buffered.batch_size:
            self._write_filled_table(rows.slice(0, buffered.batch_size).combine_chunks())
            rows = rows.slice(buffered.batch_size)
        buffered.table = rows if rows.num_rows else None
        return table.column(self._id_field) if self._id_field else None

    def write_table(self, table: pa.Table):
        """Write a complete Arrow table. Validates schema.

        For views with a derived identity, the id column is stamped
        (derived from the identity_composite) before validation, so callers may
        pass tables whose id column is absent or null. A table that lacks other
        columns of the schema, such as one read from a file of an earlier
        specification, is aligned to the schema first.
        """
        return self._guard(self._write_table, table)

    def _write_table(self, table: pa.Table):
        packed = self._prepacked(table)
        for name in packed:
            # Written as given: derivation and validation see a null list, so it feeds no typed column.
            field = self.arrow_schema.field(name)
            table = table.set_column(table.schema.get_field_index(name), field, pa.nulls(table.num_rows, field.type))
        table = self.identified_table(table)
        result = self._schema_class.validate_full(table, strict=False)
        if result.errors:
            raise ValueError("Schema validation failed:\n" + "\n".join(issue.message for issue in result.errors))
        self._log_validation_warnings(result.warnings)
        for name, column in packed.items():
            table = table.set_column(table.schema.get_field_index(name), self._parquet_schema.field(name), column)
        self._write_parquet(table)

    def _prepacked(self, table: pa.Table) -> dict[str, pa.ChunkedArray]:
        """The struct-list columns *table* already holds in their fixed structs, which are written as given."""
        schema = self._parquet_schema
        return {
            name: table.column(name)
            for name, layout in self._columns.struct_layouts.items()
            if layout and name in table.schema.names and table.schema.field(name).type == schema.field(name).type
        }

    def write_dataframe(self, df: "pd.DataFrame"):
        """Write a pandas DataFrame. Converts to Arrow and validates.

        Built against a schema whose derived-id field is **nullable**, so a frame
        without a precomputed id is accepted; :meth:`write_table` then derives the
        id before validating against the strict schema. Only columns the schema
        declares as nullable — plus the derived id — are backfilled when the frame
        omits them; a genuinely missing *required* column is left absent so
        ``from_pandas`` surfaces it as a clear error.
        """
        return self._guard(self._write_dataframe, df)

    def _write_dataframe(self, df: "pd.DataFrame"):
        id_field = self._id_field
        relaxed = self._relaxed_id_schema()
        self._warn_about_dropped_columns(df.columns)
        missing = [f.name for f in relaxed if f.name not in df.columns and (f.nullable or f.name == id_field)]
        if missing:
            df = df.copy()
            for name in missing:
                df[name] = None
        # Columns outside the schema are strings, whatever the frame holds.
        df = df.astype({name: "string" for name in self._columns.extensions if name in df.columns})
        table = pa.Table.from_pandas(df, schema=relaxed, preserve_index=False)
        self.write_table(table)

    def close(self):
        """Flush buffered rows, close the file, and validate its schema primary key.

        A write that already failed is never promoted, however close() is reached.
        """
        self._close(validate=not self._staged.failed)

    def _close(self, *, validate: bool) -> None:
        """Close the writer, discarding buffered rows after a body error."""
        staged = self._staged
        completed = False
        try:
            if validate:
                self._flush()
                staged.wait()
            else:
                staged.settle()
            self._buffered.clear()
            if validate and self._identity.sources:
                self._add_footer_metadata(self.identity_source_metadata())
            writer, staged.writer = staged.writer, None
            if writer is not None:
                if validate and self._bare.stored:
                    self._bare.stamp(writer, staged.path)
                writer.close()
            if writer is None or not validate:
                # The body raised: leave the destination untouched and discard
                # any partial staging file.
                staged.discard()
            else:
                # Validate before the atomic publish so invalid output never
                # reaches the destination.
                self._validate_identity_uniqueness()
                self._validate_referential()
                self._validate_scan_format()
                staged.promote()
            completed = True
        finally:
            if not completed:
                staged.settle()
                self._buffered.clear()
                staged.discard()
            staged.shutdown()

    def _validate_referential(self) -> None:
        """Warn on pg referential / run-disjointness problems over the full file.

        The streaming ``write_batch`` path validates each batch's schema but
        cannot see cross-row invariants (run-disjointness and duplicate
        ``grouped_runs`` span the whole table), so ``write_table``'s referential
        checks were effectively off for every streamed pg converter
        (bigbio/qpx#242). They are re-run here at ``close()`` over the complete
        written file, so the record/batch and table paths converge. Per the
        maintainer policy (1.1.2) these are **warnings** on the write/convert
        path, never a raise; ``qpxc validate`` (always strict) stays the strict gate.
        """
        if getattr(self._schema_class, "view_name", None) != "pg":
            return
        issues = pg_referential_issues_from_parquet(str(self._staged.validation_path), self._schema_class.view_name, "warning")
        for issue in issues:
            logger.warning("pg referential check '%s': %s", issue.check, issue.message)

    def _validate_scan_format(self) -> None:
        """Warn about scans the declared format does not allow; a streamed file declares it only at the end."""
        declared = self._file_metadata.get(b"scan_format")
        view = self._schema_class.view_name
        if view not in _SCAN_FORMAT_VIEWS or not declared:
            return
        declared = declared.decode()
        with pq.ParquetFile(self._staged.validation_path) as file:
            count = sum(_scan_format_violations(batch.column(0), declared) for batch in file.iter_batches(columns=["scan"]))
        self._log_validation_warnings(_scan_format_issues(declared, count, view, "warning"))

    def _validate_identity_uniqueness(self) -> None:
        """Warn on duplicate primary keys and reject nulls in their required columns across the complete output file.

        A key column the schema leaves nullable, such as the fragment ``ion_type``, is part of the key when null.
        """
        primary_key = self._schema_class.primary_key
        quoted_keys = [validate_identifier(field) for field in primary_key]
        required_keys = [quoted for field, quoted in zip(primary_key, quoted_keys) if not self.arrow_schema.field(field).nullable]
        id_field = ", ".join(primary_key)
        query = sql_build(
            """
            SELECT
                COUNT(*) AS total_count,
                COUNT(DISTINCT ($primary_key)) AS unique_count,
                COUNT(*) FILTER (WHERE $null_key) AS null_count
            FROM read_parquet(?)
            """,
            primary_key=", ".join(quoted_keys),
            null_key=" OR ".join(f"{field} IS NULL" for field in required_keys),
        )
        connection = scratch_connection()
        try:
            total_count, unique_count, null_count = connection.execute(
                query, [literal_path(self._staged.validation_path)]
            ).fetchall()[0]
        finally:
            connection.close()

        if null_count:
            raise ValueError(f"Primary key ({id_field}) contains {null_count} null row(s) out of {total_count}")
        if unique_count != total_count:
            duplicate_count = total_count - unique_count
            logger.warning(
                "Primary key (%s) has %d duplicate row(s) (%d unique out of %d). "
                "Duplicate ids are tolerated as a warning while the qpx format stabilises "
                "and usually indicate a converter identity bug.",
                id_field,
                duplicate_count,
                unique_count,
                total_count,
            )

    def _log_validation_warnings(self, issues) -> None:
        """Log each distinct non-fatal finding once per file, or a violation would be published unnoticed."""
        for issue in issues:
            if issue.check not in self._warned_checks:
                self._warned_checks.add(issue.check)
                logger.warning(
                    "%s: %s check '%s': %s", self._staged.path.name, self._schema_class.view_name, issue.check, issue.message
                )

    def _records_problem(self, records: list[dict], schema: pa.Schema) -> str | None:
        """Name the first column and row of *records* that the schema cannot hold."""
        for field in schema:
            try:
                pa.array([record.get(field.name) for record in records], type=field.type)
            except (pa.ArrowInvalid, pa.ArrowTypeError, pa.ArrowNotImplementedError):
                for row, record in enumerate(records):
                    try:
                        pa.array([record.get(field.name)], type=field.type)
                    except (pa.ArrowInvalid, pa.ArrowTypeError, pa.ArrowNotImplementedError) as exc:
                        return f"column '{field.name}', row {row} of the batch, value {record.get(field.name)!r}: {exc}"
        return None

    def _build_table(self, records: list[dict], schema: pa.Schema) -> pa.Table:
        """Arrow table of *records*, naming the column and row of a value the schema cannot hold."""
        try:
            return records_table(records, schema)
        except (pa.ArrowInvalid, pa.ArrowTypeError, pa.ArrowNotImplementedError) as exc:
            problem = self._records_problem(records, schema)
            raise ValueError(f"Cannot write {self._schema_class.view_name} records: {problem or exc}") from exc

    def _write_arrow_batch(self, records: list[dict]):
        if self._identity_composite and self._id_field is not None:
            # Build with a nullable id, then derive from the persisted (cast)
            # values via _fill_identity_table — the same path table/DataFrame
            # writes use, so a row's id is identical no matter how it was written.
            self._write_identity_table(self._build_table(records, self._relaxed_id_schema()))
            return
        table = self._build_table(records, self.arrow_schema).combine_chunks()
        self._check_required_non_null(table)
        self._write_parquet(table)

    def _write_identity_table(self, table: pa.Table) -> None:
        """Derive the ids of a table built on the nullable-id schema, check it and write it."""
        self._write_filled_table(self._fill_identity_table(table))

    def _write_filled_table(self, table: pa.Table) -> None:
        """Check a table whose ids are filled and write it."""
        self._check_required_non_null(table)
        self._write_parquet(table)

    def _write_parquet(self, table: pa.Table) -> None:
        """Queue *table* behind the earlier tables and batches; full row groups reach the file."""
        self._buffered.pending.add(self._packed(table))

    def _packed(self, table: pa.Table) -> pa.Table:
        if self._columns.struct_layouts:
            source = f"{self._file_metadata[b'creator'].decode()} {self._schema_class.view_name}"
            table = pack_struct_lists(table, self._parquet_schema, self._columns.struct_layouts, source)
        return table

    def _write_groups(self, table: pa.Table, group: int | None = None) -> None:
        """Write *table* as row groups on the write thread, once the write before it is done.

        The first write also opens the file there, as measuring its encodings takes a while.
        """
        self._staged.wait()
        if self._bare.stored is not False:
            table = self._bare.rewrite(table)
        self._staged.submit(self._write_rows, table, group or row_group_rows(table))

    def _write_rows(self, table: pa.Table, row_group_size: int) -> None:
        """Write *table* in groups of *row_group_size* rows, opening the file encoded as it measures smallest."""
        if self._staged.writer is None:
            self._staged.open(self._parquet_schema, table)
        self._staged.writer.write_table(table, row_group_size=row_group_size)

    @property
    def footer_metadata(self) -> dict[bytes, bytes]:
        """The footer this writer stamps on its files."""
        return self._parquet_schema.metadata

    @classmethod
    def view_schema(cls):
        """The schema of the view this writer writes."""
        return cls._schema_class

    @classmethod
    def derive_ids(cls, table: pa.Table, identity_composite: Optional[Sequence[str]] = None) -> pa.Table:
        """Return *table* with its id column derived from the identity composite for the rows that have none.

        Lets a producer know a row's id before writing, for instance to fill
        ``psm.feature_id``. Pass the composite the file will declare.
        """
        return cls("unused", identity_composite=identity_composite, override_provided_ids=False)._fill_identity_table(table)

    @classmethod
    def write_partitioned(
        cls,
        table: pa.Table,
        output_dir: str | Path,
        partition_cols: list[str] | None = None,
        compression: str = "zstd",
        file_metadata: dict | None = None,
        mode: str = "error",
        identity_composite: Optional[Sequence[str]] = None,
    ) -> Path:
        """Write Arrow table as Hive-partitioned Parquet.

        Called on a concrete writer subclass (e.g. ``FeatureWriter``) the table
        is routed through the **same schema validation** as the single-file
        writers before it is written, so a partitioned dump no longer bypasses
        those checks (bigbio/qpx#252): the derived id is stamped for rows without
        one, provided ids are kept, structural validation errors are rejected,
        and non-strict findings such as duplicate identities are logged as
        warnings. The footer declares the writer's identity. Called on the
        un-bound ``BaseWriter`` (no schema is known) it stays a raw partitioned
        dump, unchanged.

        Repeated calls with ``mode="append"`` stream a large table into one
        directory, as every call adds files with unique names.

        Encoding parity with the single-file writers: the same
        :func:`parquet_write_options` path is used, so partitioned output gets
        the tuned ZSTD level, per-column encodings measured on the table's first
        rows, Parquet v2.6, plus a sane row-group size (so compression is
        not defeated by ~80-row groups). The qpx footer KV metadata is stamped
        onto every file so partitioned datasets keep ``qpx_version`` /
        ``file_type`` / ``uuid`` like single files do. A feature table read from
        a file of an older specification, with its footer metadata, also keeps the
        definition of ``unique`` that the file states.

        Parameters
        ----------
        table : pa.Table
            Data to write. A column that shares its memory with numpy or pandas can
            hang a process that ends right after the call, as an Arrow thread may
            free it last, for which it needs the GIL (apache/arrow#50482).
        output_dir : str | Path
            Root directory for partitioned output.
        partition_cols : list[str] | None
            Columns to partition by. Defaults to ["run_file_name"].
        compression : str
            Compression algorithm. Defaults to "zstd".
        file_metadata : dict | None
            Extra footer KV metadata (bytes->bytes) to stamp, e.g. a writer's
            ``_file_metadata`` carrying ``file_type`` / ``uuid``. Merged on top
            of any metadata already on the table schema and a minimal qpx footer.
        mode : str
            With data already in *output_dir*: ``"error"`` (default) raises,
            ``"append"`` adds to it, ``"replace_partitions"`` replaces the
            partitions this table writes and keeps the others.
        identity_composite : Sequence[str] | None
            The composite that ids are derived from and the footer declares;
            defaults to the one in the table's footer metadata, as a table read
            from a QPX file carries, else to the schema's.

        Returns
        -------
        Path
            The output directory.
        """
        from qpx.writers.partitioned import write_partitioned_table

        return write_partitioned_table(
            cls, table, output_dir, partition_cols, compression, file_metadata, mode, identity_composite
        )

    def __enter__(self):
        return self

    def __exit__(self, exc_type, _exc_value, _traceback):
        # Preserve an exception raised inside the context instead of masking it
        # with validation of a partial output file.
        self._close(validate=exc_type is None and not self._staged.failed)
