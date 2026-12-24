"""Physical merge of QPX datasets: streamed through the QPX writers, one view at a time, with explicit collision rules."""

from __future__ import annotations

import contextlib
import datetime
import hashlib
import json
import logging
import re
import uuid
from collections.abc import Iterable
from pathlib import Path
from typing import TYPE_CHECKING

import pyarrow as pa

from qpx._version import __version__
from qpx.core.data.schema import SOURCE_DATASET_COLUMN
from qpx.core.parquet_io import common_footer, file_footers, footer_kind, partition_glob
from qpx.core.sql import literal_path, sql_build, validate_identifier
from qpx.version import QPX_SPEC_VERSION, unique_definition_footer
from qpx.writers.mz import ACQUISITION_START_FOOTER_KEY

if TYPE_CHECKING:
    from qpx.collection import DatasetCollection

logger = logging.getLogger(__name__)

ON_COLLISION = ("error", "namespace", "dedupe-identical")
SOURCE_COLUMN = SOURCE_DATASET_COLUMN
_BATCH_ROWS = 100_000
_METADATA_VIEWS = ("dataset", "ontology", "provenance", "pepmap", "protein")
# Writers rebuild these columns from grouped_runs and pg_accessions.
_REBUILT_COLUMNS = {"pg": {"anchor_run", "pg_group_id"}, "feature": {"pg_group_id"}}
_RUN_VIEWS = {
    "feature": "run_file_name",
    "psm": "run_file_name",
    "mz": "run_file_name",
    "fragment": "run_file_name",
    "prsm": "run_file_name",
    "run": "run_file_name",
    "xic": "run_file_name",
    "pg": "unnest(grouped_runs)",
    "site": "unnest(grouped_runs)",
    "proteoform": "unnest(grouped_runs)",
    "proteoform_composition": "unnest(grouped_runs)",
}
# Namespacing: every id and every name that links rows of one source to each other.
_NAMESPACED_IDS = (
    "feature_id",
    "psm_id",
    "pg_id",
    "site_id",
    "proteoform_id",
    "proteoform_composition_id",
    "prsm_id",
    "best_psm_id",
)
_NAMESPACED_ID_LISTS = ("psm_ids", "pg_ids", "feature_ids")
_NAMESPACED_NAMES = (
    "run_file_name",
    "id_run_file_name",
    "quantification_unit_id",
    "run_accession",
    "sample_accession",
    "id",
    "xic_id",
)
_ONTOLOGY_FIRST = ("ontology_name", "ontology_accession", "ontology_source", "ontology_version", "description")


def _source_labels(datasets) -> list[str]:
    """One distinct label per dataset: its project accession, else its directory name."""
    labels: list[str] = []
    for index, ds in enumerate(datasets):
        accession = None
        if ds.dataset_meta is not None:
            accession = ds.dataset_meta.to_df()["project_accession"].iloc[0]
        name = str(ds.path).rstrip("/").rsplit("/", 1)[-1]
        candidates = [accession, name, f"{name}#{index}"]
        labels.append(next(c for c in candidates if c and c != "unknown" and c not in labels))
    return labels


def _namespace_constant(label: str) -> int:
    """A signed 64-bit constant per source: XOR keeps ids unique within it and links intact."""
    return int.from_bytes(hashlib.blake2b(label.encode(), digest_size=8).digest(), "big", signed=True)


def _literal(text: str) -> str:
    """A SQL string literal."""
    return "'" + text.replace("'", "''") + "'"


def _starts_footer(starts: dict[str, str]) -> dict[bytes, bytes]:
    return {ACQUISITION_START_FOOTER_KEY: json.dumps(starts, sort_keys=True).encode()}


def _merged_footer(footers: list[dict[bytes, bytes]]) -> dict[bytes, bytes]:
    """The keys that all the source *footers* state with one value, and the acquisition start of the runs of every source.

    A run of several sources takes that of the first, whose rows ``dedupe-identical`` writes.
    """
    starts = {}
    for footer in reversed(footers):
        starts |= json.loads(footer.get(ACQUISITION_START_FOOTER_KEY, b"{}"))
    return common_footer(footers) | (_starts_footer(starts) if starts else {})


def _quoted(name: str) -> str:
    """A quoted SQL identifier."""
    return validate_identifier(name)


class _Merge:
    """One merge of a collection into *output_dir*."""

    def __init__(self, collection: "DatasetCollection", output_dir: Path, prefix: str, on_collision: str):
        self._engine = collection._engine
        self._datasets = collection.datasets
        self._output_dir = output_dir
        self._prefix = prefix
        self._on_collision = on_collision
        self._labels = _source_labels(self._datasets)
        self._types: dict[tuple[str, int], dict[str, str]] = {}

    @property
    def _conn(self):
        return self._engine.connection

    # --- Selection ---

    def _sources(self, name: str) -> list[int]:
        """Indexes of the datasets that have view *name*."""
        return [i for i, ds in enumerate(self._datasets) if name in ds.available_structures]

    def _columns(self, name: str, index: int) -> list[str]:
        """The columns of a source's view."""
        return list(self._column_types(name, index))

    def _column_types(self, name: str, index: int) -> dict[str, str]:
        """The columns and DuckDB types of a source's view, described once: the views do not change in a merge."""
        if (name, index) not in self._types:
            rows = self._conn.execute(sql_build("DESCRIBE $view", view=_quoted(f"{name}_{index}"))).fetchall()
            self._types[name, index] = {row[0]: row[1] for row in rows}
        return self._types[name, index]

    def _writer_class(self, name: str):
        return self._datasets[0].writer_for(name)[0]

    def _suffix(self, name: str) -> str:
        return self._datasets[0].writer_for(name)[1]

    # --- Collisions ---

    def _key_types(self, name: str) -> dict[str, str]:
        """The primary-key columns some source of view *name* has, with their types.

        An optional key column a file leaves out, as a fragment's label, is null in every row of it; one that no
        source has is null everywhere and tells no rows apart, so it is left out.
        """
        present: dict[str, str] = {}
        for index in self._sources(name):
            for column, dtype in self._column_types(name, index).items():
                present.setdefault(column, dtype)
        return {column: present[column] for column in self._writer_class(name).view_schema().primary_key if column in present}

    def _key_values(self, name: str, index: int) -> list[str]:
        """A source's primary-key values as SQL, in one order for every source; a key column it lacks is null."""
        columns = self._column_types(name, index)
        return [
            _quoted(column) if column in columns else f"CAST(NULL AS {dtype})" for column, dtype in self._key_types(name).items()
        ]

    def _key_value(self, name: str, index: int) -> str:
        """A source's primary key as one SQL value: its column, or the columns of a composite key in a row."""
        values = self._key_values(name, index)
        return values[0] if len(values) == 1 else f"row({', '.join(values)})"

    def _key_sql(self, name: str, index: int) -> str:
        """A source's primary-key columns as a SELECT list, every source's under the same names."""
        return ", ".join(
            f"{value} AS {_quoted(column)}" for column, value in zip(self._key_types(name), self._key_values(name, index))
        )

    def _key_match(self, name: str, left: str, right: str, left_index: int | None = None) -> str:
        """The join condition of equal primary keys of *left* and *right*; a null key column, as a fragment ion_type, matches.

        *left_index* names the source whose own rows *left* is, so a key column it lacks is null there.
        """
        columns = self._key_types(name)
        lacking = set() if left_index is None else set(columns) - set(self._columns(name, left_index))
        return " AND ".join(
            f"{right}.{_quoted(column)} IS NULL"
            if column in lacking
            else f"{left}.{_quoted(column)} IS NOT DISTINCT FROM {right}.{_quoted(column)}"
            for column in columns
        )

    def _shared(self, values_sql: dict[int, str]) -> tuple[int, list[str]]:
        """The values seen in more than one source, as (count, examples)."""
        if len(values_sql) < 2:
            return 0, []
        union = " UNION ALL ".join(
            sql_build("SELECT DISTINCT v, ? AS s FROM ($source) t(v)", source=sql) for sql in values_sql.values()
        )
        sql = sql_build("SELECT v FROM ($union) GROUP BY v HAVING COUNT(*) > 1", union=union)
        rows = self._conn.execute(
            sql_build("SELECT COUNT(*), list(CAST(v AS VARCHAR))[1:3] FROM ($query)", query=sql), list(values_sql)
        ).fetchall()[0]
        return rows[0], rows[1] or []

    def _run_values(self, views: list[str], index: int) -> str | None:
        """SQL of the run names a source has in *views*, if any."""
        parts = [
            sql_build("SELECT $expression FROM $view", expression=expression, view=_quoted(f"{name}_{index}"))
            for name, expression in _RUN_VIEWS.items()
            if name in views and index in self._sources(name)
        ]
        return " UNION ".join(parts) or None

    def collisions(self, views: list[str]) -> list[str]:
        """What the sources share: their runs, samples and the primary keys of their data views."""
        found = []
        runs = {i: sql for i in range(len(self._datasets)) if (sql := self._run_values(views, i))}
        count, examples = self._shared(runs)
        if count:
            found.append(f"{count} run(s), e.g. {examples}")
        for name in views:
            if name in _METADATA_VIEWS:
                continue
            primary_key = self._writer_class(name).view_schema().primary_key
            count, examples = self._shared(
                {
                    i: sql_build("SELECT $key FROM $view", key=self._key_value(name, i), view=_quoted(f"{name}_{i}"))
                    for i in self._sources(name)
                }
            )
            if count:
                found.append(f"{count} {', '.join(primary_key)} value(s) in {name}, e.g. {examples}")
        return found

    # --- Row sources ---

    def _namespaced_select(self, columns: list[str], index: int) -> str:
        """SELECT list of a source with its ids and names rewritten into its namespace."""
        label = self._labels[index]
        constant = _namespace_constant(label)
        prefix = _literal(f"{label}:")
        parts = []
        for column in columns:
            quoted = _quoted(column)
            if column in _NAMESPACED_IDS:
                parts.append(f"xor({quoted}, {constant}::BIGINT) AS {quoted}")
            elif column in _NAMESPACED_ID_LISTS:
                parts.append(f"list_transform({quoted}, lambda value: xor(value, {constant}::BIGINT)) AS {quoted}")
            elif column == "feature_scores":
                parts.append(
                    f"list_transform({quoted}, lambda value: struct_update(value, "
                    f"feature_id := xor(value.feature_id, {constant}::BIGINT))) AS {quoted}"
                )
            elif column in _NAMESPACED_NAMES:
                parts.append(f"{prefix} || {quoted} AS {quoted}")
            elif column == "grouped_runs":
                parts.append(f"list_transform({quoted}, lambda value: {prefix} || value) AS {quoted}")
            elif column == "samples":
                parts.append(
                    f"list_transform({quoted}, lambda value: struct_update(value, "
                    f"sample_accession := {prefix} || value.sample_accession)) AS {quoted}"
                )
            else:
                parts.append(quoted)
        return ", ".join(parts)

    def _rows_sql(self, name: str, index: int) -> str:
        """SQL of a source's rows as they are written; a merged source keeps its own source_dataset values."""
        columns = self._columns(name, index)
        select = self._namespaced_select(columns, index) if self._on_collision == "namespace" else "*"
        if SOURCE_COLUMN in columns:
            return sql_build("SELECT $select FROM $view", select=select, view=_quoted(f"{name}_{index}"))
        return sql_build(
            "SELECT $select, $label AS $column FROM $view",
            select=select,
            label=_literal(self._labels[index]),
            column=SOURCE_COLUMN,
            view=_quoted(f"{name}_{index}"),
        )

    def _hashed_rows(self, name: str, index: int) -> str:
        """SQL of the keys of a source's rows, each with the hash of the row's values."""
        return sql_build(
            "SELECT $key, hash($values) AS row_hash FROM $source",
            key=self._key_sql(name, index),
            values=self._comparison_values(name, index),
            source=_quoted(f"{name}_{index}"),
        )

    def _unseen_rows_sql(self, name: str, index: int) -> str:
        """SQL of the rows, as they are written, of a source or a part of one whose key no written source has."""
        return sql_build(
            "SELECT r.* FROM ($source) r ANTI JOIN $seen s ON $match",
            source=self._rows_sql(name, index),
            seen=_quoted(f"merge_seen_{name}"),
            match=self._key_match(name, "r", "s", left_index=index),
        )

    def _check_copies(self, name: str, index: int, written: list[int]) -> None:
        """Raise if a source has a key or a run of the sources *written* with other rows than theirs: then it is not a copy."""
        different = self._conn.execute(
            sql_build(
                "SELECT COUNT(*) FROM ($rows) a JOIN $seen b ON $match WHERE a.row_hash <> b.row_hash",
                rows=self._hashed_rows(name, index),
                seen=_quoted(f"merge_seen_{name}"),
                match=self._key_match(name, "a", "b"),
            )
        ).fetchall()[0][0]
        if different:
            raise ValueError(
                f"{different} {name} row(s) of {self._labels[index]} share a key with an earlier dataset but differ from it; "
                "they are not identical, so on_collision='dedupe-identical' cannot merge them. Use on_collision='namespace'."
            )
        run = _RUN_VIEWS.get(name)
        if run:
            # A run shared without identical rows is two analyses of it: writing both double-counts it.
            shared = self._conn.execute(
                sql_build(
                    "SELECT COUNT(*) FROM (SELECT $run AS v FROM ($rows)) WHERE v IN (SELECT run_name FROM $runs)",
                    run=run,
                    rows=self._unseen_rows_sql(name, index),
                    runs=_quoted(f"merge_runs_{name}"),
                )
            ).fetchall()[0][0]
            if shared:
                raise ValueError(
                    f"{shared} {name} row(s) or run(s) of {self._labels[index]} are in a run an earlier dataset also has, "
                    "and are not identical to its rows. Use on_collision='namespace'."
                )
            self._check_runs_held_whole(name, index, written)

    def _check_runs_held_whole(self, name: str, index: int, written: list[int]) -> None:
        """Raise if an earlier source has rows of a run this one has that this one lacks: then it is not a copy."""
        source = _quoted(f"{name}_{index}")
        for earlier in written:
            missing = self._conn.execute(
                sql_build(
                    "SELECT COUNT(*) FROM (SELECT DISTINCT e.* EXCLUDE (run_value) FROM "
                    "(SELECT $earlier_key, $run AS run_value FROM $earlier) e "
                    "ANTI JOIN (SELECT $key FROM $source) s ON $match "
                    "WHERE e.run_value IN (SELECT $run FROM $source))",
                    earlier_key=self._key_sql(name, earlier),
                    key=self._key_sql(name, index),
                    run=_RUN_VIEWS[name],
                    earlier=_quoted(f"{name}_{earlier}"),
                    source=source,
                    match=self._key_match(name, "e", "s"),
                )
            ).fetchall()[0][0]
            if missing:
                raise ValueError(
                    f"{missing} {name} row(s) of {self._labels[earlier]} are in a run {self._labels[index]} also has, "
                    f"and {self._labels[index]} lacks them: two analyses of the run. Use on_collision='namespace'."
                )

    def _comparison_columns(self, name: str) -> dict[str, str]:
        """The columns of every source of view *name*, with their types, in one order; not those the writers rebuild.

        Nor source_dataset, which only a merged source has: it names where a row came from, not what it is.
        """
        rebuilt = {*_REBUILT_COLUMNS.get(name, ()), SOURCE_COLUMN}
        columns: dict[str, str] = {}
        for index in self._sources(name):
            for column, dtype in self._column_types(name, index).items():
                if column not in rebuilt:
                    columns.setdefault(column, dtype)
        return columns

    def _comparison_values(self, name: str, index: int) -> str:
        """The values of a source's rows that tell whether two rows of a key are identical, as SQL.

        Every source gives the columns of all sources, in one order: a column it lacks is null there, and the columns
        the writers rebuild are left out.
        """
        present = set(self._columns(name, index))
        parts = []
        for column, dtype in self._comparison_columns(name).items():
            value = _quoted(column) if column in present else f"CAST(NULL AS {dtype})"
            parts.append(value)
            # DuckDB hashes a null list like an empty one and a null struct like one of null fields: add the null flag.
            if dtype.endswith("]") or dtype.startswith("STRUCT("):
                parts.append(f"{value} IS NULL")
        return ", ".join(parts)

    def _record_seen(self, name: str, index: int, *, first: bool) -> None:
        """Remember the keys, row hashes and runs of a written source; the *first* one starts the tables of the view."""
        start = "CREATE OR REPLACE TEMP TABLE $table AS $rows"
        self._conn.execute(
            sql_build(
                start if first else "INSERT INTO $table SELECT a.* FROM ($rows) a ANTI JOIN $table s ON $match",
                table=_quoted(f"merge_seen_{name}"),
                rows=self._hashed_rows(name, index),
                match=self._key_match(name, "a", "s"),
            )
        )
        if run := _RUN_VIEWS.get(name):
            runs = sql_build("SELECT DISTINCT $run AS run_name FROM $source", run=run, source=_quoted(f"{name}_{index}"))
            statement = start if first else "INSERT INTO $table $rows"
            self._conn.execute(sql_build(statement, table=_quoted(f"merge_runs_{name}"), rows=runs))

    # --- Data views ---

    def _footers(self, name: str, index: int) -> dict[str, dict[bytes, bytes]]:
        """The footer of each file of a source's view, with the definition of ``unique`` its rows have."""
        paths = getattr(self._datasets[index], name).file_paths
        if not str(paths[0]).startswith("s3://"):  # Those are globs already.
            paths = [partition_glob(path) if Path(path).is_dir() else literal_path(path) for path in paths]
        files = ", ".join(map(_literal, paths))
        columns = self._columns(name, index)
        return {
            file: footer | unique_definition_footer(columns, footer) | self._namespaced_starts(footer, index)
            for file, footer in file_footers(self._conn, f"[{files}]").items()
        }

    def _namespaced_starts(self, footer: dict[bytes, bytes], index: int) -> dict[bytes, bytes]:
        """The acquisition start of each run of a source's mz *footer*, if :meth:`_namespaced_select` renames the runs."""
        if self._on_collision != "namespace" or ACQUISITION_START_FOOTER_KEY not in footer:
            return {}
        starts = json.loads(footer[ACQUISITION_START_FOOTER_KEY])
        return _starts_footer({f"{self._labels[index]}:{run}": start for run, start in starts.items()})

    def _output_kinds(self, name: str) -> dict[tuple, tuple[list[dict], dict[int, int]]]:
        """What each output file takes, by its :func:`footer_kind`: the footers of its files, and each source's view of them.

        That is the source's own view, or a part of it if its files are of several kinds, as those of an earlier merge
        or of a partitioned directory with appended files can be.
        """
        outputs: dict[tuple, tuple[list[dict], dict[int, int]]] = {}
        for index in self._sources(name):
            kinds: dict[tuple, dict[str, dict]] = {}
            for file, footer in self._footers(name, index).items():
                kinds.setdefault(footer_kind(footer), {})[file] = footer
            for kind, files in kinds.items():
                footers, views = outputs.setdefault(kind, ([], {}))
                footers.extend(files.values())
                views[index] = index if len(kinds) == 1 else self._add_part(name, index, list(files))
        return outputs

    def _add_part(self, name: str, index: int, files: list[str]) -> int:
        """Register some *files* of a source's view as a view of their own, whose rows keep the label of the source."""
        self._labels.append(self._labels[index])
        part = len(self._labels) - 1
        folder = Path(getattr(self._datasets[index], name).file_paths[0])
        if folder.is_dir():
            self._engine.register_partitioned_parquet(f"{name}_{part}", folder, files)
        else:
            self._engine.register_parquet_files(f"{name}_{part}", files)
        return part

    def _writer(self, name: str, path: Path, composite: bytes | None, extra: list[str]):
        """The view's writer with the merge's columns and a footer's identity *composite*, keeping every provided id."""
        return self._writer_class(name)(
            path,
            identity_composite=tuple(composite.decode().split(",")) if composite else None,
            override_provided_ids=False,
            extra_columns=extra,
        )

    def _write_batches(self, writer, sql: str) -> bool:
        """Stream the rows of *sql* into *writer*; returns whether there were any."""
        written = False
        for batch in self._conn.sql(sql).to_arrow_reader(_BATCH_ROWS):
            if batch.num_rows:
                writer.write_table(writer.align_table_to_schema(pa.Table.from_batches([batch])))
                written = True
        return written

    def _warn_mixed_quantities(self, sources: list[int]) -> None:
        """Warn when the pg ``intensity`` of the sources comes from different quantification methods."""
        methods = {
            index: {
                row[0]
                for row in self._conn.execute(
                    f"SELECT DISTINCT unnest(list_transform(list_filter(cv_params, lambda c: "
                    f"c.cv_name = 'quantification_method'), lambda c: c.cv_value)) FROM pg_{index}"
                ).fetchall()
            }
            for index in sources
            if "cv_params" in self._columns("pg", index)
        }
        if len({frozenset(found) for found in methods.values()}) > 1:
            named = "; ".join(f"{self._labels[index]}: {sorted(found) or 'unmarked'}" for index, found in methods.items())
            logger.warning("pg intensity comes from different quantification methods (%s), so values are not comparable", named)

    @staticmethod
    def _warn_unmigrated(outputs: dict[str, dict]) -> None:
        """Warn of output files that lose the rules of a migration for one of their producers: they state ``qpx``."""
        views = [
            name
            for name, kinds in outputs.items()
            for footers, _ in kinds.values()
            if len({(footer.get(b"creator"), footer.get(b"software_provider")) for footer in footers}) > 1
            and any(footer.get(b"qpx_version") != QPX_SPEC_VERSION.encode() for footer in footers)
        ]
        if views:
            logger.warning(
                "The merged %s hold rows of several producers, some written for an older specification. qpxc migrate "
                "can no longer correct those for their producer: migrate each dataset first, then merge",
                ", ".join(dict.fromkeys(views)),
            )

    def _write_sources(self, name: str, sources: list[int], writers: dict[Path, tuple]) -> set[Path]:
        """Write the rows of every source to the *writers*, each given with the view it takes of a source; returns the files with rows.

        Copies are found source by source, whichever files its rows come from and go to.
        """
        dedupe = self._on_collision == "dedupe-identical"
        written = set()
        for position, index in enumerate(sources):
            if dedupe and position:
                self._check_copies(name, index, sources[:position])
            rows_sql = self._unseen_rows_sql if dedupe and position else self._rows_sql
            for path, (writer, views) in writers.items():
                if index in views and self._write_batches(writer, rows_sql(name, views[index])):
                    written.add(path)
            if dedupe:
                self._record_seen(name, index, first=not position)
        return written

    def _write_data_view(self, name: str, outputs: dict[tuple, tuple[list[dict], dict[int, int]]]) -> None:
        """Stream a view's rows from every source, one file per identity composite and definition of ``unique``."""
        sources = self._sources(name)
        if name == "pg":
            self._warn_mixed_quantities(sources)
            if len(sources) > 1:
                logger.warning(
                    "pg groups, q-values, coverage and across-run quantities are computed per analysis, so they "
                    "may differ between the merged sources (docs/spec/intensities.md#scope-of-a-value)"
                )
        columns = {column for index in sources for column in self._columns(name, index)} - {SOURCE_COLUMN}
        extra = sorted(self._writer_class(name).view_schema().extension_columns(columns)) + [SOURCE_COLUMN]
        with contextlib.ExitStack() as opened:
            writers = {}
            for path, ((composite, _), (footers, views)) in zip(self._paths(name, len(outputs)), outputs.items()):
                writer = opened.enter_context(self._writer(name, path, composite, extra))
                writer.keep_footer(_merged_footer(footers))
                writers[path] = (writer, views)
            written = self._write_sources(name, sources, writers)
        # Without rows there is no new file, and one that an earlier merge wrote there would stand in for it.
        for path in writers.keys() - written:
            path.unlink(missing_ok=True)

    # --- Metadata views ---

    def _write_records(self, name: str, tables: Iterable[pa.Table]) -> None:
        """Write a metadata view's tables; without any, remove the file of an earlier merge as :meth:`_write_data_view` does."""
        path = self._paths(name, 1)[0]
        written = False
        with self._writer_class(name)(path) as writer:
            for table in tables:
                writer.write_table(writer.align_table_to_schema(table))
                written = True
        if not written:
            path.unlink(missing_ok=True)

    def _write_dataset_view(self) -> None:
        """One row: the view describes the merged dataset, and each source stays in provenance and ``source_dataset``."""
        rows = [self._conn.sql(f'SELECT * FROM "dataset_{i}"').to_arrow_table().to_pylist()[0] for i in self._sources("dataset")]
        accessions = list(dict.fromkeys(row["project_accession"] for row in rows))
        names = list(dict.fromkeys(row.get("software_name") for row in rows if row.get("software_name")))
        record = {
            "project_accession": ";".join(accessions),
            "project_title": rows[0].get("project_title") if len(accessions) == 1 else f"Merge of {', '.join(accessions)}",
            "software_name": ";".join(names) or None,
            "analysis_id": str(uuid.uuid4()),
            "creation_date": datetime.date.today().isoformat(),
        }
        self._write_records("dataset", [pa.Table.from_pylist([record])])

    def _write_ontology_view(self) -> None:
        """One row per field and view; the tools and columns that report it are joined."""
        sources = self._sources("ontology")
        union = " UNION ALL BY NAME ".join(sql_build("SELECT * FROM $view", view=_quoted(f"ontology_{i}")) for i in sources)
        firsts = ", ".join(f"first({column}) AS {column}" for column in _ONTOLOGY_FIRST)
        conflicts = self._conn.execute(
            sql_build(
                # A row without the accession of another counts: its column may hold another quantity.
                'SELECT field_name, "view" FROM ($union) GROUP BY field_name, "view" '
                "HAVING COUNT(DISTINCT coalesce(ontology_accession, '')) > 1",
                union=union,
            )
        ).fetchall()
        if conflicts:
            logger.warning("%d ontology field(s) have different terms across the datasets; keeping the first: %s",
                           len(conflicts), conflicts[:5])  # fmt: skip
        table = self._conn.sql(
            f'SELECT field_name, "view", {firsts}, '
            "string_agg(DISTINCT source_column_name, ';' ORDER BY source_column_name) AS source_column_name, "
            "string_agg(DISTINCT source_tool, ';' ORDER BY source_tool) AS source_tool "
            f'FROM ({union}) GROUP BY field_name, "view" ORDER BY "view", field_name'
        ).to_arrow_table()
        self._write_records("ontology", [table])

    def _write_provenance_view(self, views: list[str]) -> None:
        """Each source's steps in order, numbered through, then the merge itself."""
        rows: list[dict] = []
        for index in self._sources("provenance"):
            steps = self._conn.sql(f'SELECT * FROM "provenance_{index}" ORDER BY step_order').to_arrow_table().to_pylist()
            rows.extend({**step, SOURCE_COLUMN: step.get(SOURCE_COLUMN) or self._labels[index]} for step in steps)
        rows.append(
            {
                "step_category": "format_conversion",
                "step_name": "merge_datasets",
                "tool_name": "qpx",
                "tool_version": __version__,
                "parameters": [{"key": "on_collision", "value": self._on_collision}],
                "output_views": views,
                SOURCE_COLUMN: None,
            }
        )
        for number, row in enumerate(rows, start=1):
            row["step_order"] = number
        with self._writer(
            "provenance", self._output_dir / f"{self._prefix}{self._suffix('provenance')}", None, [SOURCE_COLUMN]
        ) as writer:
            schema = writer.arrow_schema
            writer.write_table(pa.Table.from_pylist([{f: row.get(f) for f in schema.names} for row in rows], schema=schema))

    def _write_pepmap_view(self) -> None:
        """One row per peptidoform, mapping to the proteins of every source."""
        sources = self._sources("pepmap")
        union = " UNION ALL BY NAME ".join(f'SELECT * FROM "pepmap_{i}"' for i in sources)
        # sequence_edits is optional: a view no source has it in is written without it.
        edits = any("sequence_edits" in self._columns("pepmap", i) for i in sources)
        table = self._conn.sql(
            "SELECT first(sequence) AS sequence, peptidoform, list_distinct(flatten(list(pg_accessions))) AS pg_accessions"
            + (", list_distinct(flatten(list(sequence_edits))) AS sequence_edits" if edits else "")
            + f" FROM ({union}) GROUP BY peptidoform ORDER BY peptidoform"
        )
        self._write_records("pepmap", map(self._with_is_unique, table.to_arrow_reader(_BATCH_ROWS)))

    def _write_protein_view(self) -> None:
        """One row per accession; a source's value fills what the others lack."""
        sources = self._sources("protein")
        union = " UNION ALL BY NAME ".join(f'SELECT * FROM "protein_{i}"' for i in sources)
        present = {column for i in sources for column in self._columns("protein", i)}
        # An optional column no source has is left to the writer to fill.
        names = self._writer_class("protein").view_schema().get_arrow_schema().names
        columns = [validate_identifier(name) for name in names if name != "accession" and name in present]
        values = ", ".join(f"any_value({name}) AS {name}" for name in columns)
        reader = self._conn.sql(f"SELECT accession, {values} FROM ({union}) GROUP BY accession ORDER BY accession")
        self._write_records("protein", (pa.Table.from_batches([batch]) for batch in reader.to_arrow_reader(_BATCH_ROWS)))

    @staticmethod
    def _with_is_unique(batch: pa.RecordBatch) -> pa.Table:
        """The pepmap rows of *batch* with ``is_unique``."""
        accessions = batch.column("pg_accessions").to_pylist()
        unique = pa.array([len({p["accession"] for p in row or []}) == 1 for row in accessions], type=pa.bool_())
        return pa.Table.from_batches([batch]).append_column("is_unique", unique)

    # --- Entry point ---

    def _paths(self, name: str, count: int) -> list[Path]:
        """The output files of a view: one, or *count* numbered ones."""
        prefixes = [self._prefix] if count == 1 else [f"{self._prefix}-{number}" for number in range(1, count + 1)]
        return [self._output_dir / f"{prefix}{self._suffix(name)}" for prefix in prefixes]

    def _check_earlier_merge(self, views: list[str], outputs: dict[str, dict]) -> None:
        """Refuse an output directory with a file of an earlier merge that this one of *views*, with the *outputs* of the
        data views, does not replace: it would be read with the new ones."""
        replaced = {path for name in views for path in self._paths(name, len(outputs[name]) if name in outputs else 1)}
        suffixes = "|".join(re.escape(self._suffix(name)) for name in self._datasets[0].structure_names())
        file_name = re.compile(rf"{re.escape(self._prefix)}(?:-[0-9]+)?(?:{suffixes})")
        left = sorted({path for path in self._output_dir.glob("*.parquet") if file_name.fullmatch(path.name)} - replaced)
        if left:
            raise FileExistsError(
                f"{', '.join(map(str, left))} of an earlier merge would be read together with the files of this one: "
                "remove what it does not replace, or merge into another directory"
            )

    def run(self, views: list[str]) -> None:
        """Check for collisions, then write every view."""
        if self._on_collision == "error":
            collisions = self.collisions(views)
            if collisions:
                raise ValueError(
                    "The datasets overlap: "
                    + "; ".join(collisions)
                    + ". Merging them as they are would count those rows twice, or give two rows one id: ids numbered "
                    "by relayout start at 1 in every dataset. Pass on_collision='namespace' to keep both, each under "
                    "its source's name, or on_collision='dedupe-identical' if they are copies of the same data."
                )
        outputs = {name: self._output_kinds(name) for name in views if name not in _METADATA_VIEWS}
        self._check_earlier_merge(views, outputs)
        self._warn_unmigrated(outputs)
        self._output_dir.mkdir(parents=True, exist_ok=True)
        for name in views:
            if name == "dataset":
                self._write_dataset_view()
            elif name == "ontology":
                self._write_ontology_view()
            elif name == "provenance":
                self._write_provenance_view(views)
            elif name == "pepmap":
                self._write_pepmap_view()
            elif name == "protein":
                self._write_protein_view()
            else:
                self._write_data_view(name, outputs[name])


def merge_views(collection: "DatasetCollection", requested: list[str] | None) -> list[str]:
    """The views to merge: warns about those that are left out, raises when none remain."""
    datasets = collection.datasets
    available = [set(ds.available_structures) for ds in datasets]
    if requested is None:
        views = sorted(set.intersection(*available)) if available else []
        dropped = sorted(set().union(*available) - set(views)) if available else []
        if dropped:
            logger.warning("Not merging %s: only views present in every dataset are merged by default", dropped)
    else:
        known = datasets[0].structure_names() if datasets else []
        unknown = sorted(set(requested) - set(known))
        if unknown:
            raise ValueError(f"Unknown structure(s) {unknown}. Valid: {sorted(known)}")
        for name in requested:
            missing = [str(ds.path) for ds, names in zip(datasets, available) if name not in names]
            if missing:
                logger.warning("%s is missing from %s", name, missing)
        views = [name for name in requested if any(name in names for names in available)]
    if not views:
        raise ValueError(f"Nothing to merge: the datasets have no {'common ' if requested is None else 'requested '}views")
    return views


def merge_datasets(
    collection: "DatasetCollection",
    output_dir: str | Path,
    structures: list[str] | None,
    prefix: str,
    on_collision: str,
) -> Path:
    """Merge the datasets of *collection* into *output_dir*; see :meth:`DatasetCollection.merge`."""
    if on_collision not in ON_COLLISION:
        raise ValueError(f"on_collision must be one of {ON_COLLISION}, got {on_collision!r}")
    views = merge_views(collection, structures)
    output_dir = Path(output_dir)
    _Merge(collection, output_dir, prefix, on_collision).run(views)
    return output_dir
