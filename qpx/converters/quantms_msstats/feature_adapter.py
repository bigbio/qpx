"""Convert QuantMS ``*_msstats_in.csv`` tables to QPX Features."""

from __future__ import annotations

import logging
import re
from collections import defaultdict
from collections.abc import Iterable, Iterator
from string import whitespace

import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.base import BaseConverter
from qpx.converters.channel_labels import (
    experiment_type_from_labels,
    normalize_label,
    read_sdrf_labels,
    resolve_channel_labels,
)
from qpx.converters.columnar import BatchColumns, scan_lists
from qpx.converters.openms_consensus.feature_adapter import to_modifications, to_proforma
from qpx.converters.quantms_msstats.queries import _NORMALIZED_SQL
from qpx.converters.sdrf import _SENTINELS, _is_sentinel
from qpx.converters.utils import canonical_accession
from qpx.core.files import RUN_FILE_EXTENSION, run_file_stem
from qpx.core.lazy_pandas import pd
from qpx.core.sdrf import read_sdrf, validate_sdrf_data_files
from qpx.core.sql import escape_path, sql_build, validate_identifier, validate_table
from qpx.writers.feature import FeatureWriter

logger = logging.getLogger(__name__)

FEATURE_IDENTITY_COMPOSITE = ("run_file_name", "peptidoform", "charge", "rt", "scan")

# Names of a run besides its data file.
_RUN_ALIAS_COLUMNS = (
    "comment[file uri]",
    "comment[associated file uri]",
    "assay name",
)
# The last part of a path, of Windows too.
_FILE_NAME = r"([^\\/\s][^\\/]*?)[\\/\s]*$"
# What a file name has before its extension, which the reference of a spectrum may follow: run.mzML_controllerType=0 ... scan=7
_BEFORE_EXTENSION = rf"(?i)^(.*\S)\s*{RUN_FILE_EXTENSION}(?:$|[._\s])"
# The number MSstats gives a run: 7, or its mixture, replicate and fraction, 1_2_1.
_RUN_NUMBER = r"\s*[0-9]+(?:_[0-9]+)*\s*"
_DECOY_PREFIXES = ("decoy_", "rev_", "reverse_")


def _names(row: dict) -> Iterator[tuple[str, str, str | None]]:
    """Each file or assay name in an SDRF *row*: its column, the name in lower case and what that has before a file extension.

    A placeholder is no name.
    """
    for column in ("comment[data file]", *_RUN_ALIAS_COLUMNS):
        value = row.get(column)
        if not isinstance(value, str) or _is_sentinel(value):
            continue
        match = re.search(_FILE_NAME, value.lower(), re.ASCII)
        name = match[1] if match else ""
        before = re.match(_BEFORE_EXTENSION, name, re.ASCII)
        yield column, name, before[1] if before else None


def _name_sql(column: str) -> str:
    """The name in *column* of the MSstats input, as :func:`_names` takes it from an SDRF row."""
    placeholders = ", ".join(f"'{value}'" for value in sorted(_SENTINELS))
    trimmed = f"lower(trim({column}, '{whitespace}'))"
    return f"CASE WHEN {trimmed} NOT IN ({placeholders}) THEN regexp_extract({trimmed}, '{_FILE_NAME}', 1) END"


def _run_names(rows: list[tuple[str, dict]]) -> pd.DataFrame:
    """The run that each name in the SDRF *rows*, given with their runs, stands for; empty if for none.

    ``bare`` is the run of a value that is the name, ``file`` that of a value with the name before an extension.
    13.mzXML can be the file of assay 12 and 15.mzXML that of assay 13: then 13 is either, and 12.mzXML is no run.
    The name of a data file stands for its run, whatever another row's URI says. Another name does if one run has it:
    one that several share, such as "run 1", and a placeholder such as "not available" stand for none.
    """
    stems: dict[str, str] = {}
    data_files: dict[str, str] = {}
    aliases, file_aliases, assays = (defaultdict(set) for _ in range(3))
    for run, row in rows:
        stem = run.strip().lower()
        if stems.setdefault(stem, run) != run:
            raise ValueError(f"SDRF run alias {stem!r} maps to both {stems[stem]!r} and {run!r}")
        for column, name, before in _names(row):
            if column == "comment[data file]" and name != stem:
                data_files[name] = run
            if before:
                file_aliases[before].add(run)
            for alias in filter(None, {run_file_stem(name), before}):
                aliases[alias].add(run)
                if column == "assay name":
                    assays[alias].add(run)

    def only(runs: dict[str, set[str]]) -> dict[str, str]:
        return {name: "".join(named) if len(named) == 1 else "" for name, named in runs.items()}

    bare = only(aliases) | {stem: "" if assays[stem] - {run} else run for stem, run in stems.items()} | data_files
    file = only(file_aliases) | stems
    return pd.DataFrame([(name, run, file.get(name, "")) for name, run in sorted(bare.items())], columns=["name", "bare", "file"])


def _split_proteins(values: Iterable[str]) -> list[str]:
    """Return distinct protein accessions in deterministic source order."""
    accessions: list[str] = []
    seen: set[str] = set()
    for raw in values:
        for value in str(raw).split(";"):
            accession = canonical_accession(value.strip())
            if accession and accession not in seen:
                seen.add(accession)
                accessions.append(accession)
    return accessions


def _is_decoy(accessions: list[str]) -> bool:
    """Return true only when every reported protein is a decoy accession."""
    return bool(accessions) and all(accession.lower().startswith(_DECOY_PREFIXES) for accession in accessions)


def _protein_fields(row: dict) -> tuple:
    """pg_accessions, anchor_protein and is_decoy of a feature's ProteinNames, joined by ``;``."""
    accessions = _split_proteins([row["proteins"]] if row["proteins"] else [])
    pg_accessions = [{"accession": accession, "start": None, "end": None, "pre": None, "post": None} for accession in accessions]
    return pg_accessions, accessions[0] if accessions else None, _is_decoy(accessions)


def _intensities(labels: pa.ListArray, values: pa.ListArray, kind: pa.ListType) -> pa.Array:
    """The intensity of each label of a feature; MSstats writes 0 for a channel without a quantity."""
    quantities = values.flatten()
    quantities = pc.if_else(pc.equal(quantities, 0), pa.scalar(None, quantities.type), quantities)
    entry = kind.value_type
    entries = pa.StructArray.from_arrays(
        [labels.flatten().cast(entry.field("label").type), quantities.cast(entry.field("intensity").type)], fields=list(entry)
    )
    return pa.ListArray.from_arrays(pc.subtract(labels.offsets, labels.offsets[0]), entries, type=kind)


def _as_channel_position(value: object) -> int | None:
    """Parse a one-based integer MSstats channel position."""
    try:
        numeric = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    position = int(numeric)
    return position if numeric == position and position > 0 else None


def _parse_peptide(raw: str) -> tuple[str, str, list[dict] | None]:
    """Convert an OpenMS peptide string into QPX sequence/PTM fields."""
    import pyopenms as oms

    try:
        aa_sequence = getattr(oms, "AASequence").fromString(raw)
    except RuntimeError as exc:
        raise ValueError(f"Invalid QuantMS PeptideSequence value: {raw!r}") from exc
    sequence = aa_sequence.toUnmodifiedString()
    peptidoform = to_proforma(aa_sequence)
    if not sequence or not peptidoform:
        raise ValueError(f"Invalid QuantMS PeptideSequence value: {raw!r}")
    return sequence, peptidoform, to_modifications(aa_sequence) or None


class QuantmsMsstatsFeatureAdapter(BaseConverter):
    """Convert one QuantMS MSstats input table into ``feature.parquet``."""

    _COLUMN_ALIASES = {
        "protein": ("ProteinName",),
        "peptide": ("PeptideSequence",),
        "charge": ("Charge", "PrecursorCharge"),
        "intensity": ("Intensity",),
        "run": ("Run",),
        "reference": ("Reference",),
        "channel": ("Channel",),
        "rt": ("RetentionTime",),
    }

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._columns: dict[str, str | None] = {}
        self._resolved: dict[str, str] = {}
        self._modifications: dict[str, list[dict] | None] = {}

    def convert(
        self,
        msstats_path: str,
        sdrf_path: str,
        output_path: str,
        chunksize: int = 50_000,
        creator: str = "quantms-msstats",
    ) -> None:
        """Validate and convert a QuantMS MSstats table."""
        self._load_msstats(msstats_path)
        self._resolve_columns()
        run_names, valid_pairs = self._load_sdrf_context(sdrf_path)
        self._register_frame("_run_names", run_names)
        self._register_frame("_valid_run_labels", valid_pairs)
        channel_map = self._build_channel_map(sdrf_path)
        if channel_map is not None:
            self._register_frame("_channel_map", channel_map)
        self._register_peptides()
        self._register_proteins()
        self._create_normalized_table(channel_map is not None)
        self._validate_normalized_rows()
        self._validate_run_labels()
        self._validate_feature_groups()
        self._write_features(output_path, chunksize, creator)

    def _load_msstats(self, path: str) -> None:
        safe_path = escape_path(path)
        self._conn.execute(
            sql_build(
                """
                CREATE OR REPLACE VIEW _msstats_input AS
                SELECT * FROM read_csv_auto(
                    '$path',
                    header=true,
                    all_varchar=true,
                    delim=',',
                    quote='"',
                    escape='"'
                )
                """,
                path=safe_path,
            )
        )
        count = self._conn.execute("SELECT count(*) FROM _msstats_input").fetchall()[0][0]
        if count == 0:
            raise ValueError("QuantMS MSstats input contains no data rows")
        self.logger.info("Loaded %d QuantMS MSstats rows from %s", count, path)

    def _resolve_columns(self) -> None:
        available = {
            row[0]
            for row in self._conn.execute(
                "SELECT column_name FROM information_schema.columns WHERE table_name='_msstats_input'"
            ).fetchall()
        }
        required = {"protein", "peptide", "charge", "intensity"}
        for field, aliases in self._COLUMN_ALIASES.items():
            self._columns[field] = next((name for name in aliases if name in available), None)
            if field in required and self._columns[field] is None:
                raise ValueError(f"QuantMS MSstats input is missing required column: {' or '.join(aliases)}")
        if self._columns["run"] is None and self._columns["reference"] is None:
            raise ValueError("QuantMS MSstats input requires a Run or Reference column")

        self._resolved = {
            "anchor_protein": self._columns["protein"],
            "pg_accessions": self._columns["protein"],
            "sequence": self._columns["peptide"],
            "peptidoform": self._columns["peptide"],
            "charge": self._columns["charge"],
            "intensities": self._columns["intensity"],
        }
        if self._columns["rt"]:
            self._resolved["rt"] = self._columns["rt"]
        if self._columns["reference"]:
            self._resolved["scan"] = self._columns["reference"]
        if self._columns["channel"]:
            self._resolved["intensity_label"] = self._columns["channel"]

    @staticmethod
    def _load_sdrf_context(path: str) -> tuple[pd.DataFrame, pd.DataFrame]:
        sdrf = read_sdrf(path)
        required = {"source name", "comment[data file]", "comment[label]"}
        missing = sorted(required - set(sdrf.columns))
        if missing:
            raise ValueError(f"SDRF input is missing required column(s): {', '.join(missing)}")
        validate_sdrf_data_files(sdrf)

        rows: list[tuple[str, dict]] = []
        valid_pairs: list[dict[str, str]] = []
        seen_pairs: dict[tuple[str, str], str] = {}
        for row in sdrf.to_dict("records"):
            data_file = str(row["comment[data file]"]).strip()
            run_file_name = run_file_stem(data_file)
            label = normalize_label(str(row["comment[label]"]).strip())
            sample = str(row["source name"]).strip()
            if not run_file_name or not label or not sample:
                raise ValueError("SDRF source name, data file, and label values must be non-empty")

            pair = (run_file_name, label)
            previous = seen_pairs.get(pair)
            if previous is not None:
                raise ValueError(
                    f"SDRF run {run_file_name!r} maps canonical label {label!r} more than once: {previous!r} and {sample!r}"
                )
            seen_pairs[pair] = sample
            valid_pairs.append({"run_file_name": run_file_name, "label": label})
            rows.append((run_file_name, row))

        if not rows:
            raise ValueError("SDRF input contains no usable run aliases")
        return _run_names(rows), pd.DataFrame(valid_pairs)

    def _build_channel_map(self, sdrf_path: str) -> pd.DataFrame | None:
        raw_labels = read_sdrf_labels(sdrf_path)
        experiment_type = experiment_type_from_labels(raw_labels)
        channel_column = self._columns["channel"]
        raw_channels = self._raw_channels(channel_column)

        if experiment_type == "LFQ":
            if raw_channels:
                raise ValueError("LFQ SDRF conflicts with non-empty MSstats Channel values")
            return None
        if channel_column is None:
            raise ValueError(f"{experiment_type} QuantMS MSstats input requires a Channel column")
        if not raw_channels:
            raise ValueError(f"{experiment_type} QuantMS MSstats input contains no Channel values")

        records = self._channel_records(experiment_type, raw_labels, raw_channels)
        return pd.DataFrame(records)

    def _raw_channels(self, channel_column: str | None) -> list[str]:
        """Return distinct non-empty MSstats channel values."""
        if channel_column is None:
            return []
        column = validate_identifier(channel_column)
        return [
            str(row[0]).strip()
            for row in self._conn.execute(
                sql_build(
                    "SELECT DISTINCT trim(CAST($channel AS VARCHAR)) FROM _msstats_input "
                    "WHERE NULLIF(trim(CAST($channel AS VARCHAR)), '') IS NOT NULL",
                    channel=column,
                )
            ).fetchall()
        ]

    @staticmethod
    def _channel_records(
        experiment_type: str,
        raw_labels: set[str] | None,
        raw_channels: list[str],
    ) -> list[dict]:
        """Resolve source channel values to canonical QPX labels."""
        numeric_positions = [position for value in raw_channels if (position := _as_channel_position(value))]
        position_map = resolve_channel_labels(experiment_type, raw_labels, numeric_positions)
        declared = {normalize_label(value) for value in raw_labels or set()}
        order_by_label = {label: order for order, label in position_map.items()}

        records: list[dict] = []
        for raw in raw_channels:
            position = _as_channel_position(raw)
            label = position_map.get(position) if position is not None else normalize_label(raw)
            if not label or label not in declared:
                raise ValueError(f"MSstats Channel {raw!r} does not match an SDRF {experiment_type} label")
            records.append(
                {
                    "source_channel": raw,
                    "canonical_label": label,
                    "channel_order": order_by_label.get(label, position or 0),
                }
            )
        return records

    def _register_peptides(self) -> None:
        peptide_column = validate_identifier(self._columns["peptide"])
        rows = self._conn.execute(
            sql_build(
                "SELECT DISTINCT trim(CAST($peptide AS VARCHAR)) FROM _msstats_input",
                peptide=peptide_column,
            )
        ).fetchall()
        records: list[dict[str, str]] = []
        for (raw_value,) in rows:
            raw = str(raw_value or "").strip()
            sequence, peptidoform, modifications = _parse_peptide(raw)
            self._modifications[raw] = modifications
            records.append(
                {
                    "peptide_raw": raw,
                    "sequence": sequence,
                    "peptidoform": peptidoform,
                }
            )
        self._register_frame("_peptide_lookup", pd.DataFrame(records))

    def _register_proteins(self) -> None:
        """Each ProteinName with its group: the distinct accessions it names, sorted, and how many there are."""
        protein_column = validate_identifier(self._columns["protein"])
        rows = self._conn.execute(
            sql_build(
                "SELECT DISTINCT trim(CAST($protein AS VARCHAR)) FROM _msstats_input WHERE $protein IS NOT NULL",
                protein=protein_column,
            )
        ).fetchall()
        records = []
        for (raw,) in rows:
            members = sorted(_split_proteins([raw]))
            records.append({"protein_raw": raw, "protein_group": ";".join(members), "protein_count": len(members)})
        self._register_frame("_protein_lookup", pd.DataFrame(records, columns=["protein_raw", "protein_group", "protein_count"]))

    def _create_normalized_table(self, is_isobaric: bool) -> None:
        if is_isobaric:
            channel_join = "LEFT JOIN _channel_map cm ON trim(m.channel) = cm.source_channel"
            label_expr = "cm.canonical_label"
            order_expr = "cm.channel_order"
        else:
            channel_join = ""
            label_expr = "'LFQ'"
            order_expr = "1"

        query = sql_build(
            _NORMALIZED_SQL,
            **{field: validate_identifier(column) if column else "NULL::VARCHAR" for field, column in self._columns.items()},
            reference_name=_name_sql("reference"),
            run_name=_name_sql("run"),
            run_number=_RUN_NUMBER,
            before_extension=_BEFORE_EXTENSION,
            label_expr=label_expr,
            order_expr=order_expr,
            channel_join=channel_join,
        )
        self._conn.execute(query)

    def _validate_normalized_rows(self) -> None:
        total, invalid, unresolved, conflicts = self._conn.execute(
            """
            SELECT count(*),
                   count(*) FILTER (
                       WHERE NULLIF(protein_raw, '') IS NULL
                          OR NULLIF(peptidoform, '') IS NULL
                          OR NULLIF(sequence, '') IS NULL
                          OR charge IS NULL OR charge <= 0
                          OR intensity IS NULL OR NOT isfinite(intensity)
                          OR NULLIF(intensity_label, '') IS NULL
                   ),
                   count(*) FILTER (WHERE run_file_name IS NULL),
                   count(*) FILTER (
                       WHERE reference_file IS NOT NULL AND run_file IS NOT NULL
                         AND reference_file <> run_file
                   )
            FROM _normalized
            """
        ).fetchall()[0]
        if invalid:
            raise ValueError(f"{invalid} of {total} QuantMS MSstats rows contain invalid required values")
        if unresolved:
            raise ValueError(
                f"{unresolved} of {total} QuantMS MSstats rows cannot be mapped to an SDRF data file; a name that "
                "several runs have, such as the file name of one and the assay name of another, maps to none"
            )
        if conflicts:
            raise ValueError(f"{conflicts} QuantMS MSstats rows map Run and Reference to different SDRF files")

    def _validate_run_labels(self) -> None:
        count, run_file_name, label = self._conn.execute(
            """
            SELECT count(*), min(n.run_file_name), min(n.intensity_label)
            FROM _normalized n
            LEFT JOIN _valid_run_labels v
              ON v.run_file_name = n.run_file_name AND v.label = n.intensity_label
            WHERE v.run_file_name IS NULL
            """
        ).fetchall()[0]
        if count:
            raise ValueError(f"{count} QuantMS MSstats rows have no SDRF sample for run {run_file_name!r} and label {label!r}")

    def _validate_feature_groups(self) -> None:
        conflict_count = self._conn.execute(
            """
            SELECT count(*) FROM (
                SELECT run_file_name, peptidoform, charge, rt, scan_number, intensity_label
                FROM _normalized
                GROUP BY ALL
                HAVING count(DISTINCT intensity) > 1
            )
            """
        ).fetchall()[0][0]
        if conflict_count:
            raise ValueError(f"{conflict_count} Feature/channel group(s) contain conflicting intensity values")

        location_count = self._conn.execute(
            """
            SELECT count(*) FROM (
                SELECT run_file_name, peptidoform, charge, rt, scan_number
                FROM _normalized
                GROUP BY ALL
                HAVING count(DISTINCT reference_raw) FILTER (WHERE reference_raw IS NOT NULL) > 1
            )
            """
        ).fetchall()[0][0]
        if location_count:
            raise ValueError(
                f"{location_count} Feature group(s) collapse distinct Reference values; "
                "the MSstats input lacks a sufficient RT/scan locator"
            )

    def _write_features(self, output_path: str, chunksize: int, creator: str) -> None:
        query = """
            WITH per_channel AS (
                SELECT run_file_name, peptide_raw, sequence, peptidoform, charge, rt, scan_number,
                       intensity_label, min(channel_order) AS channel_order,
                       first(intensity ORDER BY intensity) AS intensity
                FROM _normalized
                GROUP BY ALL
            ), proteins AS (
                SELECT run_file_name, peptidoform, charge, rt, scan_number,
                       list(DISTINCT protein_raw ORDER BY protein_raw) AS protein_names,
                       bool_and(is_unique) AS is_unique,
                       bool_and(is_group_unique) AS is_group_unique
                FROM _normalized
                GROUP BY ALL
            )
            SELECT c.run_file_name, c.peptide_raw, c.sequence, c.peptidoform, c.charge,
                   c.rt, c.scan_number,
                   list(c.intensity_label ORDER BY c.channel_order, c.intensity_label) AS labels,
                   list(c.intensity ORDER BY c.channel_order, c.intensity_label) AS intensity_values,
                   p.protein_names, p.is_unique, p.is_group_unique
            FROM per_channel c
            JOIN proteins p
              ON p.run_file_name = c.run_file_name
             AND p.peptidoform = c.peptidoform
             AND p.charge = c.charge
             AND p.rt IS NOT DISTINCT FROM c.rt
             AND p.scan_number IS NOT DISTINCT FROM c.scan_number
            GROUP BY c.run_file_name, c.peptide_raw, c.sequence, c.peptidoform,
                     c.charge, c.rt, c.scan_number, p.protein_names, p.is_unique, p.is_group_unique
            ORDER BY c.run_file_name, c.peptidoform, c.charge, c.rt, c.scan_number
        """
        written = 0
        with FeatureWriter(
            output_path,
            creator=creator,
            batch_size=chunksize,
            identity_composite=FEATURE_IDENTITY_COMPOSITE,
        ) as writer:
            schema = writer.record_schema
            for batch in self._query_batched(query, chunksize):
                writer.write_record_table(self._feature_table(batch, schema))
                written += batch.num_rows
        if not written:
            raise ValueError("QuantMS MSstats conversion produced no Feature rows")
        self.logger.info("Wrote %d Features to %s", written, output_path)

    def _feature_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> pa.Table:
        """The features of a batch of grouped MSstats rows on *schema*."""
        batch = batch.append_column("proteins", pc.binary_join(batch.column("protein_names"), ";"))
        columns = BatchColumns(batch, schema)
        columns.distinct(("pg_accessions", "anchor_protein", "is_decoy"), ["proteins"], _protein_fields)
        columns.distinct(("modifications",), ["peptide_raw"], lambda row: (self._modifications[row["peptide_raw"]],))
        for field, name in (
            ("sequence", "sequence"),
            ("peptidoform", "peptidoform"),
            ("charge", "charge"),
            ("run_file_name", "run_file_name"),
            ("id_run_file_name", "run_file_name"),
            ("rt", "rt"),
            ("unique", "is_unique"),
            ("is_group_unique", "is_group_unique"),
        ):
            columns[field] = batch.column(name).cast(columns.types[field])
        columns["scan"] = scan_lists(batch, "scan_number", columns.types["scan"])
        columns["intensities"] = _intensities(
            batch.column("labels"), batch.column("intensity_values"), columns.types["intensities"]
        )
        return columns.table()

    def _register_frame(self, name: str, frame: pd.DataFrame) -> None:
        table = validate_table(name)
        self._conn.execute(sql_build("DROP TABLE IF EXISTS $table", table=table))
        self._conn.from_df(frame).create(table)
