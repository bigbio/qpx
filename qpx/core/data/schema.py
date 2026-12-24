"""Schema base classes for QPX data structures.

ViewSchema instances are loaded from YAML specs at import time.
FieldDef is a simple container for a resolved Arrow field.
"""

from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.compute as pc

from qpx.core.data.validation import (
    _SEQUENCE_EDIT_COLUMNS,
    _SINGLE_ROW_VIEWS,
    _VOCABULARIES,
    ValidationIssue,
    ValidationResult,
    _anchor_membership_issues,
    _anchor_outside_membership,
    _anchor_without_membership,
    _bad_score_names,
    _chromatogram_length_issues,
    _evidence_fraction_counts,
    _evidence_fraction_issues,
    _issue,
    _modification_candidate_counts,
    _modification_candidate_issues,
    _nested_null_count,
    _nonnullable_paths,
    _out_of_range_count,
    _range_issues,
    _range_values,
    _rt_monotonic_issues,
    _score_name_issues,
    _sequence_edit_counts,
    _sequence_edit_issues,
    _vocabulary_count,
    _vocabulary_issues,
    _xic_counts,
)
from qpx.core.sql import escape_path, literal_path, sql_build

# ---------------------------------------------------------------------------
# Field and schema definitions
# ---------------------------------------------------------------------------


class FieldDef:
    """A resolved schema field definition."""

    __slots__ = ("name", "arrow_type", "nullable", "optional", "doc", "value_ranges")

    def __init__(
        self,
        name: str,
        arrow_type: pa.DataType,
        *,
        nullable: bool = True,
        optional: bool = False,
        doc: str = "",
        value_ranges: dict | None = None,
    ):
        self.name = name
        self.arrow_type = arrow_type
        self.nullable = nullable
        self.optional = optional
        self.doc = doc
        # Declared (minimum, maximum) by path below the field: () for the field
        # itself, (name,) for a field of its struct or list-of-struct type.
        self.value_ranges = value_ranges or {}

    def to_arrow_field(self) -> pa.Field:
        metadata = {"doc": self.doc} if self.doc else None
        return pa.field(self.name, self.arrow_type, nullable=self.nullable, metadata=metadata)


def _struct_types_compatible(expected: pa.StructType, actual: pa.StructType) -> bool:
    """Compare field names and types in order; only nullable members at the end may be absent."""
    if actual.num_fields > expected.num_fields:
        return False
    absent = (expected.field(i) for i in range(actual.num_fields, expected.num_fields))
    if not all(field.nullable for field in absent):
        return False
    pairs = ((expected.field(i), actual.field(i)) for i in range(actual.num_fields))
    return all(ef.name == af.name and _types_compatible(ef.type, af.type) for ef, af in pairs)


def _types_compatible(expected: pa.DataType, actual: pa.DataType) -> bool:
    """Check type compatibility, tolerating nullability differences in nested structs.

    Parquet does not preserve inner-struct field nullability, so we compare
    types structurally while ignoring the ``nullable`` flag on struct children.
    A struct written before the specification added nullable members at its end
    (``run.samples[].channel_role``) stays valid: those members read as null.
    """
    if expected == actual:
        return True

    # list<X> — compare value types recursively
    if isinstance(expected, pa.ListType) and isinstance(actual, pa.ListType):
        return _types_compatible(expected.value_type, actual.value_type)

    # map<K, V>
    if isinstance(expected, pa.MapType) and isinstance(actual, pa.MapType):
        return _types_compatible(expected.key_type, actual.key_type) and _types_compatible(expected.item_type, actual.item_type)

    if isinstance(expected, pa.StructType) and isinstance(actual, pa.StructType):
        return _struct_types_compatible(expected, actual)

    return False


def _canonicalize_primary_key_column(column: pa.ChunkedArray) -> pa.Array | pa.ChunkedArray:
    """Normalize list-valued keys to sorted JSON for stable, collision-safe comparison."""
    if not pa.types.is_list(column.type):
        return column

    values = [
        json.dumps(sorted(value, key=lambda item: (item is None, str(item)))) if value is not None else None
        for value in column.to_pylist()
    ]
    return pa.array(values, type=pa.string())


_SCAN_FORMATS = ("scan", "index", "nativeId")
# The views whose footer may declare the scan_format of their scan column.
_SCAN_FORMAT_VIEWS = ("psm", "prsm")
# The column a physical merge adds, naming the dataset a row came from.
SOURCE_DATASET_COLUMN = "source_dataset"
# The columns any view may carry beyond its schema: x_<namespace>_<name>.
EXTENSION_COLUMN_PREFIX = "x_"


def _declared_scan_format(schema: pa.Schema, structure: str) -> str | None:
    """The scan_format a PSM or PrSM view declares in its footer; None when there is nothing to check."""
    if structure not in _SCAN_FORMAT_VIEWS or "scan" not in schema.names:
        return None
    declared = (schema.metadata or {}).get(b"scan_format")
    return declared.decode(errors="replace") if declared else None


def _scan_format_bounds(scan_format: str) -> tuple[int, int]:
    return (2, 4) if scan_format == "nativeId" else (1, 1)


def _scan_format_violations(scans: pa.Array | pa.ChunkedArray, scan_format: str) -> int:
    """Non-empty scan arrays whose component count the declared format does not allow."""
    if scan_format not in _SCAN_FORMATS or not (pa.types.is_list(scans.type) or pa.types.is_large_list(scans.type)):
        return 0  # A non-list scan is reported by the type check.
    lengths = pc.call_function("list_value_length", [scans])
    minimum, maximum = _scan_format_bounds(scan_format)
    outside = pc.call_function(
        "or",
        [pc.call_function("less", [lengths, pa.scalar(minimum)]), pc.call_function("greater", [lengths, pa.scalar(maximum)])],
    )
    invalid = pc.call_function("and", [pc.call_function("greater", [lengths, pa.scalar(0)]), outside])
    return pc.call_function("sum", [invalid]).as_py() or 0


def _scan_format_issues(scan_format: str | None, count: int, structure: str, severity: str) -> list[ValidationIssue]:
    """Check a declared PSM format without guessing legacy or Feature encodings."""
    if scan_format is None:
        return []
    if scan_format not in _SCAN_FORMATS:
        return [
            _issue(structure, "scan_format", "warning", "scan", f"Unknown scan_format {scan_format!r}; cardinality not checked")
        ]
    if not count:
        return []
    minimum, maximum = _scan_format_bounds(scan_format)
    message = f"{count} non-empty PSM scan array(s) violate scan_format={scan_format!r}: expected {minimum}–{maximum} components"
    return [_issue(structure, "scan_format", severity, "scan", message)]


_PG_RUN_DOUBLE_COUNT_SQL = """
        WITH keyed AS (
            -- Key on the canonical (order-independent) group MEMBERSHIP, so
            -- distinct groups sharing a leader are not conflated.
            SELECT list_sort(list_distinct(pg_accessions)) AS members, label, grouped_runs
            FROM pg_validate
        ),
        -- Only a key on several rows can repeat a run, so only those rows are exploded.
        shared AS (SELECT members, label FROM keyed GROUP BY ALL HAVING COUNT(*) > 1),
        exploded AS (
            -- Deduplicate each row's own grouped_runs first (a within-row
            -- duplicate is already reported by duplicate_grouped_run); this
            -- way run_double_count measures only cross-row disjointness.
            SELECT members, label, UNNEST(list_distinct(grouped_runs)) AS run
            FROM keyed SEMI JOIN shared
            ON keyed.members IS NOT DISTINCT FROM shared.members AND keyed.label IS NOT DISTINCT FROM shared.label
        ),
        repeated AS (
            SELECT COUNT(*) AS c
            FROM exploded
            GROUP BY members, label, run
            HAVING COUNT(*) > 1
        )
        SELECT COALESCE(SUM(c - 1), 0) FROM repeated
        """


def _query_pg_referential_issues(
    con,
    structure: str,
    severity: str,
) -> list[ValidationIssue]:
    """Query protein-group referential invariants from ``pg_validate``.

    Both are intrinsic to the pg table — no run→sample resolution:

    * **duplicate_grouped_run** — ``grouped_runs`` is a set of distinct raw files;
      it must contain no duplicate element.
    * **run_double_count** (run-disjointness) — within one
      ``(pg_accessions, label)`` — the protein-group *membership* that keys the
      pg_id, not merely the leader — the ``grouped_runs`` sets across rows must be
      disjoint, so every raw file contributes to at most one row and no
      measurement is counted twice. Keying on the full membership (canonicalized
      order-independently) matches the pg_id identity, so two genuinely distinct
      groups that share a leading protein are not conflated into a false
      double-count. This is the join-free form of the double-count check.
    """
    issues: list[ValidationIssue] = []
    dup_lists = con.execute(
        "SELECT COUNT(*) FROM pg_validate WHERE grouped_runs IS NOT NULL "
        "AND length(grouped_runs) <> length(list_distinct(grouped_runs))"
    ).fetchall()[0][0]
    if dup_lists:
        issues.append(
            ValidationIssue(
                structure=structure,
                check="duplicate_grouped_run",
                severity=severity,
                column="grouped_runs",
                message=f"{dup_lists} pg row(s) have duplicate raw files within grouped_runs (must be a set of distinct files)",
            )
        )
    double = con.execute(_PG_RUN_DOUBLE_COUNT_SQL).fetchall()[0][0]
    if double:
        issues.append(
            ValidationIssue(
                structure=structure,
                check="run_double_count",
                severity=severity,
                column=None,
                message=(
                    f"{double} run occurrence(s) repeat across pg rows sharing the same "
                    "(pg_accessions, label): grouped_runs sets must be disjoint or protein "
                    "intensity is double-counted"
                ),
            )
        )
    return issues


def _pg_referential_issues(
    table: pa.Table,
    structure: str,
    severity: str,
) -> list[ValidationIssue]:
    """Validate PG referential invariants for an in-memory Arrow table."""
    names = set(table.schema.names)
    if not {"pg_accessions", "grouped_runs", "label"} <= names or len(table) == 0:
        return []

    from qpx.core.engine import scratch_connection

    con = scratch_connection()
    try:
        con.register("pg_validate", table)
        return _query_pg_referential_issues(con, structure, severity)
    finally:
        con.close()


def pg_referential_issues_from_parquet(
    path: str,
    structure: str,
    severity: str,
) -> list[ValidationIssue]:
    """Validate PG referential invariants against a file-backed Parquet relation."""
    from qpx.core.engine import scratch_connection

    con = scratch_connection()
    try:
        if not {"pg_accessions", "grouped_runs", "label"} <= set(con.read_parquet(literal_path(path)).columns):
            return []
        # A temporary view, as other checks may share the database.
        query = sql_build("SELECT * FROM read_parquet('$path')", path=escape_path(path))
        return pg_referential_issues_from_query(con, query, structure, severity)
    finally:
        con.close()


def pg_referential_issues_from_query(con, query: str, structure: str, severity: str) -> list[ValidationIssue]:
    """Validate PG referential invariants over the rows of *query* on *con*."""
    con.execute(sql_build("CREATE OR REPLACE TEMP VIEW pg_validate AS $query", query=query))
    try:
        return _query_pg_referential_issues(con, structure, severity)
    finally:
        con.execute("DROP VIEW pg_validate")


def pg_quantity_issues(con, query: str, structure: str) -> list[ValidationIssue]:
    """Warn when the labelled (quantification) rows of a pg view carry no positive intensity.

    A converter that finds no protein quantity in its source writes every
    intensity null; some converters before qpx 1.4.0 wrote 0 instead. The view
    is valid but holds no abundance. Identification-only rows have no label
    and are not counted.
    """
    labelled, quantified = con.execute(
        sql_build(
            "SELECT count(label), count(*) FILTER (WHERE isfinite(intensity) AND intensity > 0) FROM ($query)",
            query=query,
        )
    ).fetchall()[0]
    if not labelled or quantified:
        return []
    message = f"none of the {labelled} labelled pg row(s) has a positive intensity; the source carried no protein quantity"
    return [_issue(structure, "no_pg_quantity", "warning", "intensity", message)]


def _primary_key_issues(
    keys: pa.Table | None,
    primary_key: tuple[str, ...],
    structure: str,
    severity: str,
) -> list[ValidationIssue]:
    """Return a duplicate-key issue for the primary-key columns of a whole view.

    *keys* holds the key columns the view has (see ViewSchema.key_columns), or is None when it lacks a required one.
    """
    if keys is None or keys.num_rows == 0:
        return []

    key_table = pa.table({column: _canonicalize_primary_key_column(keys.column(column)) for column in keys.column_names})
    total_count = len(key_table)
    unique_count = key_table.group_by(keys.column_names).aggregate([]).num_rows
    if unique_count == total_count:
        return []

    duplicate_count = total_count - unique_count
    return [
        ValidationIssue(
            structure=structure,
            check="duplicate_pk",
            severity=severity,
            column=None,
            message=(
                f"Primary key ({', '.join(primary_key)}) has "
                f"{duplicate_count} duplicate row(s) "
                f"({unique_count} unique out of {total_count})"
            ),
        )
    ]


# Columns _RowCounts.add reads besides the required, unit-interval and vocabulary
# ones. Validation streams no other column, so a check that reads a new column
# must list it here.
_ROW_CHECK_COLUMNS = (
    "additional_scores",
    "anchor_protein",
    "pg_accessions",
    "modification_candidates",
    "evidence_fraction",
    "alternatives",
    "scan",
    "mz",
    *(column for column, _ in _SEQUENCE_EDIT_COLUMNS.values()),
)


class _RowCounts:
    """Counts of the checks that read one row at a time, summed over a view's batches."""

    def __init__(self, structure: str, schema: pa.Schema, required: list[str], ranges: dict):
        names = schema.names
        self.structure = structure
        # Top-level columns by name; struct fields below them by path.
        self.nulls = dict.fromkeys(required, 0)
        self.ranges = ranges
        self.out_of_range = dict.fromkeys((path for path in ranges if path[0] in names), 0)
        self.vocabulary = dict.fromkeys((name for name in _VOCABULARIES.get(structure, {}) if name in names), 0)
        # Counts of the checks that are not kept per column.
        self.totals = {
            "anchor": 0,
            "anchor_outside": 0,
            "fractions": (0, 0, 0),
            "candidates": (0, 0),
            "edits": (0, 0),
            "scan": 0,
            "scores": (0, None),
            "chromatogram": 0,
            "rt_monotonic": 0,
        }

    def add(self, batch: pa.Table | pa.RecordBatch, scan_format: str | None) -> None:
        """Add one batch's counts."""
        totals = self.totals
        for key in self.nulls:
            if isinstance(key, str):
                self.nulls[key] += batch.column(key).null_count
            else:
                self.nulls[key] += _nested_null_count(batch.column(key[0]), key[1:])
        totals["anchor"] += _anchor_without_membership(batch)
        totals["anchor_outside"] += _anchor_outside_membership(batch)
        for path in self.out_of_range:
            values = _range_values(batch.column(path[0]), path)
            if values is not None:
                self.out_of_range[path] += _out_of_range_count(values, *self.ranges[path])
        if self.structure == "site":
            totals["fractions"] = tuple(a + b for a, b in zip(totals["fractions"], _evidence_fraction_counts(batch)))
        totals["candidates"] = tuple(a + b for a, b in zip(totals["candidates"], _modification_candidate_counts(batch)))
        totals["edits"] = tuple(a + b for a, b in zip(totals["edits"], _sequence_edit_counts(batch, self.structure)))
        chromatogram, rt_monotonic = _xic_counts(batch, self.structure)
        totals["chromatogram"] += chromatogram
        totals["rt_monotonic"] += rt_monotonic
        for name in self.vocabulary:
            self.vocabulary[name] += _vocabulary_count(batch.column(name), _VOCABULARIES[self.structure][name])
        if scan_format is not None:
            totals["scan"] += _scan_format_violations(batch.column("scan"), scan_format)
        if "additional_scores" in batch.schema.names:
            bad = _bad_score_names(batch.column("additional_scores"))
            count, example = totals["scores"]
            totals["scores"] = (count + len(bad), example or (bad[0].as_py() if len(bad) else None))

    def null_issues(self, rows: int, severity: str) -> list[ValidationIssue]:
        """Issues for the non-nullable columns that hold nulls."""
        issues = []
        for key, count in self.nulls.items():
            if not count:
                continue
            if isinstance(key, str):
                message = f"Column '{key}' is non-nullable but contains {count} null value(s) out of {rows} rows"
            else:
                message = f"Field '{'.'.join(key)}' is non-nullable but contains {count} null value(s)"
            issues.append(_issue(self.structure, "null_values", severity, key if isinstance(key, str) else key[0], message))
        return issues

    def value_issues(self, severity: str) -> list[ValidationIssue]:
        """Issues from the value checks counted over the batches."""
        return [
            *_anchor_membership_issues(self.totals["anchor"], self.totals["anchor_outside"], self.structure, severity),
            *_range_issues(self.out_of_range, self.ranges, self.structure, severity),
            *_evidence_fraction_issues(self.totals["fractions"], self.structure, severity),
            *_vocabulary_issues(self.vocabulary, self.structure, severity),
            *_modification_candidate_issues(self.totals["candidates"], self.structure, severity),
            *_sequence_edit_issues(self.totals["edits"], self.structure, severity),
            *_score_name_issues(*self.totals["scores"], self.structure),
            *_chromatogram_length_issues(self.totals["chromatogram"], self.structure, severity),
            *_rt_monotonic_issues(self.totals["rt_monotonic"], self.structure, severity),
        ]


class ViewSchema:
    """Schema for a QPX view, loaded from YAML."""

    def __init__(
        self,
        view_name: str,
        file_type: str,
        primary_key: list[str],
        fields: dict[str, FieldDef],
        extra_columns: bool = False,
        identity_composite: list[str] | None = None,
    ):
        self._view_name = view_name
        self._file_type = file_type
        self._primary_key = tuple(primary_key)
        self._fields = fields
        self._extra_columns = extra_columns
        self._identity_composite = tuple(identity_composite) if identity_composite else None
        self._arrow_schema_cache: pa.Schema | None = None

    @property
    def primary_key(self) -> tuple[str, ...]:
        """The view's primary-key column(s)."""
        return self._primary_key

    def key_columns(self, names) -> list[str] | None:
        """The primary-key columns of a file with columns *names*; None when it lacks a required one.

        An optional key column left out of a file is null in every row, so the key columns
        the file has tell its rows apart as the whole key does.
        """
        if any(not self._fields[name].optional for name in self._primary_key if name not in names):
            return None
        return [name for name in self._primary_key if name in names]

    @property
    def view_name(self) -> str:
        """The schema view name."""
        return self._view_name

    @property
    def file_type(self) -> str:
        """The file_type a file of this view declares in its footer."""
        return self._file_type

    @property
    def identity_composite(self) -> tuple[str, ...] | None:
        """Composite of existing fields the single-column identity id is derived
        from, as declared by the schema's ``identity_composite`` key. ``None``
        for views without a derived identity (mz, run, sample, ...)."""
        return self._identity_composite

    @property
    def value_ranges(self) -> dict[tuple[str, ...], tuple]:
        """Declared (minimum, maximum) by column path: a field, or a field of its struct or list-of-struct type."""
        return {(name, *sub): bounds for name, fdef in self._fields.items() for sub, bounds in fdef.value_ranges.items()}

    @property
    def __name__(self) -> str:
        """For compatibility with parametrized tests and repr."""
        parts = self._view_name.split("_")
        return "".join(p.capitalize() for p in parts) + "Schema"

    def __repr__(self) -> str:
        return f"ViewSchema({self._view_name!r}, fields={len(self._fields)})"

    def get_arrow_schema(self) -> pa.Schema:
        """Generate PyArrow schema from field definitions."""
        if self._arrow_schema_cache is None:
            arrow_fields = [fdef.to_arrow_field() for fdef in self._fields.values()]
            self._arrow_schema_cache = pa.schema(arrow_fields)
        return self._arrow_schema_cache

    def undeclared_columns(self, names) -> set[str]:
        """Those of *names* that are neither in the schema nor a sanctioned extra column."""
        if self._extra_columns:
            return set()
        known = {*self.get_arrow_schema().names, SOURCE_DATASET_COLUMN}
        return {name for name in names if name not in known and not name.startswith(EXTENSION_COLUMN_PREFIX)}

    def extension_columns(self, names) -> list[str]:
        """Those of *names* outside the schema that a file of the view may have, each once, in their order."""
        names = dict.fromkeys(names)
        left_out = {*self.get_arrow_schema().names, *self.undeclared_columns(names)}
        return [name for name in names if name not in left_out]

    def get_extended_arrow_schema(self, extra_column_names: list[str]) -> pa.Schema:
        """Return the base schema extended with additional string columns.

        Only allowed when ``extra_columns=True`` in the YAML spec, except for
        ``source_dataset``, which a merge adds to every view, and ``x_<namespace>_<name>``
        extension columns. Extra columns are appended as nullable ``pa.string()`` fields.
        """
        refused = sorted(self.undeclared_columns(extra_column_names))
        if refused:
            raise ValueError(
                f"Schema '{self._view_name}' does not allow the extra columns {refused}: name them x_<namespace>_<name>"
            )
        base = self.get_arrow_schema()
        known = set(base.names)
        extra_fields = [pa.field(name, pa.string(), nullable=True) for name in extra_column_names if name not in known]
        if not extra_fields:
            return base
        return pa.schema(list(base) + extra_fields)

    # --- Validation --------------------------------------------------------

    def validation_columns(self, schema: pa.Schema) -> list[str]:
        """The columns of *schema* that the row-level checks of validate_batches() read."""
        needed = {name for name, fdef in self._fields.items() if not fdef.nullable or _nonnullable_paths(fdef.arrow_type)}
        needed.update(_ROW_CHECK_COLUMNS, (path[0] for path in self.value_ranges), _VOCABULARIES.get(self._view_name, {}))
        return [name for name in schema.names if name in needed]

    def validate(self, table: pa.Table, *, strict: bool = False) -> list[str]:
        """Validate an Arrow table against this schema. Returns list of error strings.

        For structured results, use validate_full() instead.
        """
        result = self.validate_full(table, strict=strict)
        return [issue.message for issue in result.errors]

    def validate_full(self, table: pa.Table, *, strict: bool = False) -> ValidationResult:
        """Full schema validation returning structured results.

        Checks:
            1. Required columns are present
            2. Column types match the schema
            3. Non-nullable columns contain no null values
            4. Primary key is unique
            5. Non-empty PSM scans match a declared scan_format

        Args:
            table: The Arrow table to validate.
            strict: When True (used by ``qpxc validate`` and CI), nulls in
                non-nullable columns and duplicate primary keys are reported as
                ``error`` (so ``is_valid`` is False and the CLI exits non-zero).
                Defaults to False so that *writers* and *converters*, which
                persist source data as-produced, are not blocked by legitimate
                duplicate keys (e.g. a DIA-NN feature whose stripped-sequence PK
                repeats across modiforms) — strictness is an audit concern, not
                a write-time one. Missing columns and type mismatches are always
                errors regardless of ``strict``.
        """
        severity = "error" if strict else "warning"
        columns = self.key_columns(table.schema.names)
        keys = table.select(columns) if columns else None
        referential = _pg_referential_issues(table, self._view_name, severity) if self._view_name == "pg" else []
        return self.validate_batches(table.schema, [table], keys, referential, strict=strict)

    def validate_batches(
        self,
        schema: pa.Schema,
        batches,
        keys: pa.Table | None,
        referential: list[ValidationIssue],
        *,
        strict: bool = False,
    ) -> ValidationResult:
        """Validate a view read as Arrow batches sharing *schema*, with the checks of validate_full().

        The checks that read one row at a time are summed batch by batch, so the
        whole view is never held at once. Those that span rows or files are passed
        in for the whole view: *keys* holds its primary-key columns (see
        key_columns) and *referential* the issues of its pg references, footers and
        identity composites.
        """
        result = ValidationResult(structure=self._view_name)
        severity = "error" if strict else "warning"
        result.issues.extend(self._column_issues(schema))

        required = [name for name, fdef in self._fields.items() if name in schema.names and not fdef.nullable]
        required += [
            (name, *path)
            for name, fdef in self._fields.items()
            if name in schema.names
            for path in _nonnullable_paths(fdef.arrow_type)
        ]
        counts = _RowCounts(self._view_name, schema, required, self.value_ranges)
        scan_format = _declared_scan_format(schema, self._view_name)
        rows = 0
        for batch in batches:
            rows += batch.num_rows
            counts.add(batch, scan_format)

        if self._view_name in _SINGLE_ROW_VIEWS and rows != 1:
            message = f"The {self._view_name} view has {rows} rows; it must have exactly one"
            result.issues.append(_issue(self._view_name, "row_count", "error", None, message))
        result.issues.extend(counts.null_issues(rows, severity))
        result.issues.extend(_primary_key_issues(keys, self._primary_key, self._view_name, severity))
        result.issues.extend(referential)
        result.issues.extend(counts.value_issues(severity))
        result.issues.extend(_scan_format_issues(scan_format, counts.totals["scan"], self._view_name, severity))
        return result

    def _column_issues(self, schema: pa.Schema) -> list[ValidationIssue]:
        """Required columns that are missing and columns whose type does not match."""
        issues = []
        for expected_field in self.get_arrow_schema():
            name = expected_field.name
            if name not in schema.names:
                if not self._is_optional(name):
                    issues.append(_issue(self._view_name, "missing_column", "error", name, self._missing_message(name)))
                continue
            actual = schema.field(name)
            if not _types_compatible(expected_field.type, actual.type):
                message = f"Column '{name}': expected {expected_field.type}, got {actual.type}"
                issues.append(_issue(self._view_name, "type_mismatch", "error", name, message))
        return issues

    def _missing_message(self, field_name: str) -> str:
        fdef = self._fields.get(field_name)
        if fdef is not None and fdef.nullable:
            return f"Missing column: {field_name} (its values may be null, but the column must be present)"
        return f"Missing required column: {field_name}"

    def _is_optional(self, field_name: str) -> bool:
        fdef = self._fields.get(field_name)
        return fdef is not None and fdef.optional
