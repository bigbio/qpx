"""MaxQuant PG adapter -- proteinGroups.txt to pg.parquet.

Loads ``proteinGroups.txt`` into DuckDB, transforms protein-group rows
into ``PgSchema``, and writes through ``PgWriter``.

Key schema changes:
    - ``reference_file_name`` -> ``run_file_name``
    - ``is_decoy`` (int32, 0/1) -> ``is_decoy`` (bool)
    - Intensities struct: ``{sample_accession, channel, intensity}`` ->
      ``{label, intensity}``
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import NamedTuple, Optional

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.base import resolve_columns
from qpx.converters.channel_labels import experiment_runs_from_sdrf
from qpx.converters.columnar import by_distinct, entry_lists, float_array, floats, matrix
from qpx.converters.mappings import get_field_mappings
from qpx.converters.maxquant.base_adapter import MaxQuantBaseAdapter
from qpx.converters.maxquant.silac import multiplet_labels, ratio_columns, ratio_letters
from qpx.converters.maxquant.sites import convert_sites_file
from qpx.converters.utils import mq_flag_to_bool, safe_float
from qpx.core.files import run_file_stem
from qpx.core.lazy_pandas import pd
from qpx.writers.pg import PgWriter

logger = logging.getLogger(__name__)

# Derive field map from central mappings
_PG_MAP = get_field_mappings("maxquant", "pg")
_REPORTER_EXPERIMENT = re.compile(r"Reporter intensity (\d+)(?: (.+))?")


def _column(name: str, experiment: str) -> str:
    """The column of one experiment: ``Peptides exp1``, or ``Peptides`` for MaxQuant's one unnamed experiment."""
    return " ".join(filter(None, (name, experiment)))


def _intensity_experiment(column: str) -> str:
    """The experiment of an ``Intensity <experiment>`` column, ``""`` for ``Intensity``."""
    return column.removeprefix("Intensity").removeprefix(" ")


def _intensity_columns(columns: list[str], unnamed: bool) -> list[str]:
    """``Intensity <experiment>``, or the total ``Intensity`` of MaxQuant's one unnamed experiment."""
    if unnamed:
        return [c for c in columns if c == "Intensity"]
    return [c for c in columns if c.startswith("Intensity ")]


def _reporter_columns(columns: list[str], unnamed: bool) -> list[str]:
    """``Reporter intensity N <experiment>``, or the unsuffixed ones of MaxQuant's one unnamed experiment."""
    return [c for c in columns if (m := _REPORTER_EXPERIMENT.fullmatch(c)) and (m.group(2) is None) == unnamed]


def _positive(values: np.ndarray) -> np.ndarray:
    """The positive quantities of *values*, NaN for MaxQuant's blank or 0 (no value)."""
    return np.where(values > 0, values, np.nan)


def _experiment_floats(batch: pa.RecordBatch, name: str, experiments: list[str], suffix: str = "") -> np.ndarray:
    """The ``<name> <experiment><suffix>`` columns of *experiments*, ``(row, experiment)``, as safe_float reads them."""
    return matrix([floats(batch, _column(name, experiment) + suffix) for experiment in experiments], batch.num_rows)


def _texts(batch: pa.RecordBatch, name: str) -> np.ndarray:
    """The text values of the *name* column, None for any other; all None when the batch lacks it."""
    if name not in batch.schema.names:
        return np.full(batch.num_rows, None, dtype=object)
    inverse, values = by_distinct(batch, [name], lambda row: row[name] if isinstance(row[name], str) else None)
    return np.array(values, dtype=object)[inverse]


def _flags(batch: pa.RecordBatch, name: str) -> np.ndarray:
    """The MaxQuant ``+`` flags of the *name* column; all False when the batch lacks it."""
    if name not in batch.schema.names:
        return np.zeros(batch.num_rows, dtype=bool)
    inverse, values = by_distinct(batch, [name], lambda row: mq_flag_to_bool(row[name]))
    return np.array(values, dtype=bool)[inverse]


def _additional_intensities(kind: pa.ListType, labels: np.ndarray, names: np.ndarray, values: np.ndarray) -> pa.Array:
    """Per record, an ``additional_intensities`` entry for each of *labels* with a value; null for none.

    *values* holds each record's ``(label, name)`` values, NaN for none, and *names*
    the intensity name of each.
    """
    present = ~np.isnan(values)
    entries = present.any(axis=2)
    record, label = np.nonzero(entries)
    intensities = entry_lists(
        kind.value_type.field("intensities").type,
        present[record, label],
        {"intensity_name": names[label], "intensity_value": values[record, label]},
    )
    return entry_lists(kind, entries, {"label": labels, "intensities": intensities})


def _counts(kind: pa.StructType, values: list[np.ndarray], valid: np.ndarray) -> pa.StructArray:
    """Count structs of *kind*, one array of *values* per field, null where not *valid*.

    A null struct holds zeros, as its fields cannot be null.
    """
    fields = [pa.array(np.where(valid, value, 0)).cast(field.type) for value, field in zip(values, kind)]
    return pa.StructArray.from_arrays(fields, fields=list(kind), mask=pa.array(~valid))


def _reporter_experiments(reporter_cols: list[str]) -> tuple[dict[str, dict[int, str]], int]:
    """The reporter columns of each experiment by their number, and the number of the first channel (0 or 1)."""
    experiments: dict[str, dict[int, str]] = {}  # exp -> {col_idx: col_name}
    for col in reporter_cols:
        m = _REPORTER_EXPERIMENT.fullmatch(col)
        experiments.setdefault(m.group(2) or "", {})[int(m.group(1))] = col
    return experiments, 0 if any(0 in ch_cols for ch_cols in experiments.values()) else 1


class _Row:  # pylint: disable=too-few-public-methods
    """A row of a batch read with ``get``, as its ``DataFrame.to_dict`` record is, from the frame's columns."""

    __slots__ = ("columns", "index")

    def __init__(self, columns: dict[str, np.ndarray], index: int):
        self.columns = columns
        self.index = index

    def get(self, name: str, default=None):
        """The row's value of column *name*, or *default* without that column."""
        values = self.columns.get(name)
        return default if values is None else values[self.index]


class _Units(NamedTuple):
    """The intensity entries of each (row, experiment) of a batch, row by row."""

    experiments: list[str]
    """The experiments, in column order."""
    labels: list[str]
    """The label of each entry of an experiment."""
    keep: np.ndarray
    """``(row × experiment, label)``: whether the record has the entry."""
    intensity: np.ndarray
    """``(row × experiment, label)``: the entry's intensity, NaN for none."""
    names: np.ndarray
    """``(label, name)``: the names of each label's additional intensities."""
    additional: np.ndarray
    """``(row × experiment, label, name)``: the additional intensities, NaN for none."""


_LFQ_NAMES = np.array([["lfq", "ibaq", "spectral_count"]], dtype=object)
_CV_NAMES = np.array(["identification_type", "only_identified_by_site"], dtype=object)


class MaxQuantPgAdapter(MaxQuantBaseAdapter):
    """Convert MaxQuant ``proteinGroups.txt`` to ``pg.parquet``.

    Usage::

        with MaxQuantPgAdapter() as adapter:
            adapter.convert(
                protein_groups_path="proteinGroups.txt",
                output_path="pg.parquet",
                sdrf_path="sdrf.tsv",
            )
    """

    def __init__(self, experiment_runs: Optional[dict[str, list[str]]] = None, **kwargs):
        """*experiment_runs* is the Experiment -> raw files mapping of the evidence, when already read from it."""
        super().__init__(**kwargs)
        self._evidence_runs = experiment_runs
        self._experiment_to_runs: dict[str, list[str]] = {}
        self._sdrf_experiment_to_runs: dict[str, list[str]] | None = None
        # Dropped-TMT-channel warnings already emitted (once per experiment).
        self._warned_tmt_channels: set = set()
        # Canonical labels the SDRF assigns a sample, per run file stem.
        self._run_labels: dict[str, set[str]] = {}

    def convert(
        self,
        protein_groups_path: str,
        output_path: str,
        sdrf_path: Optional[str] = None,
        evidence_path: Optional[str] = None,
        chunksize: int = 100_000,
        creator: str = "maxquant",
    ) -> None:
        """Run the proteinGroups.txt -> pg.parquet conversion.

        Args:
            protein_groups_path: Path to MaxQuant ``proteinGroups.txt``.
            output_path: Destination Parquet path.
            sdrf_path: Optional SDRF for sample mapping.
            evidence_path: Optional ``evidence.txt``. When provided, it is used to
                map each MaxQuant *Experiment* (the token that names the intensity
                columns in ``proteinGroups.txt``) to its member *Raw file* names,
                so ``grouped_runs`` holds real ``run_file_name`` values. When it is
                absent, the SDRF (``sdrf_path``) is used as a fallback to map each
                Experiment (matched to a ``source name``) to its raw files. If
                neither evidence.txt nor the SDRF resolves an Experiment, conversion
                raises rather than emitting a dangling experiment token. An
                evidence.txt without an ``Experiment`` column comes from MaxQuant set
                up without experiment names: its raw files are one experiment, whose
                proteinGroups.txt columns have no suffix (``Intensity``).
            chunksize: Rows per batch.
            creator: Creator tag in Parquet metadata.
        """
        # Step 0: Build Experiment -> [run_file_name] mapping from evidence.txt,
        # with the SDRF source-name grouping as a fallback source.
        self._experiment_to_runs = (
            self._build_experiment_to_runs(evidence_path) if self._evidence_runs is None else self._evidence_runs
        )
        self._sdrf_experiment_to_runs = experiment_runs_from_sdrf(sdrf_path)

        # Step 1: Load proteinGroups.txt into DuckDB
        self._load_protein_groups(protein_groups_path)

        # Step 2: Resolve column mappings against actual input columns
        actual_cols = {
            c[0]
            for c in self._conn.execute(
                "SELECT column_name FROM information_schema.columns WHERE table_name='protein_groups'"
            ).fetchall()
        }
        self._require_protein_ids(actual_cols, protein_groups_path)
        self._resolved = resolve_columns(_PG_MAP, actual_cols)

        # Step 3: Load SDRF mapping and the SILAC labels
        self._run_labels, experiment_type, channels = self.load_sdrf(sdrf_path, actual_cols)
        self._multiplet = multiplet_labels(ratio_letters(actual_cols), self._run_labels, experiment_type)

        # Step 4: Detect intensity columns in the data, and require every
        # Experiment to resolve to raw files (evidence.txt first, then SDRF).
        intensity_cols = self._detect_intensity_columns(bool(channels))
        self._validate_experiment_run_mappings(intensity_cols)

        # Step 5: Stream and transform
        self.logger.info("Transforming MaxQuant protein groups ...")

        with PgWriter(output_path, creator=creator, struct_tables="maxquant") as writer:
            schema = writer.record_schema
            for batch in self._query_batched("SELECT * FROM protein_groups", chunksize):
                table = self._record_table(batch, intensity_cols, channels or [], schema)
                if table.num_rows:
                    scores = pc.struct_field(pc.list_flatten(table.column("additional_scores")), "score_name")
                    self._discovered_scores.update(name for name in pc.unique(scores).to_pylist() if name)
                    writer.write_record_table(table)

        self.logger.info("MaxQuant PG conversion complete -> %s", output_path)

    # ------------------------------------------------------------------
    # Data loading
    # ------------------------------------------------------------------

    def _load_protein_groups(self, path: str) -> None:
        """Load proteinGroups.txt into DuckDB."""
        # Protein groups are loaded, and written, in the order of the file's lines.
        self._conn.execute("SET preserve_insertion_order=true")
        self._conn.execute(
            "CREATE TABLE protein_groups AS SELECT * FROM read_csv_auto($1,"
            " delim='\\t', header=true, auto_detect=true, null_padding=true)",
            [path],
        )
        count = self._conn.execute("SELECT COUNT(*) FROM protein_groups").fetchall()[0][0]
        self.logger.info("Loaded %s MaxQuant protein groups", f"{count:,}")

    def write_sites(self, sites_files, evidence_file, sdrf_file, writer, experiment_runs=None) -> None:
        """Write ``Sites.txt`` tables, which name experiments, with each experiment's runs from the evidence or SDRF.

        *experiment_runs* is the mapping of *evidence_file*, when already read from it.
        """
        sdrf = str(sdrf_file) if sdrf_file else None
        if experiment_runs is None:
            experiment_runs = self._build_experiment_to_runs(str(evidence_file) if evidence_file else None)
        experiment_runs = experiment_runs or experiment_runs_from_sdrf(sdrf)
        if not experiment_runs:
            raise ValueError("Sites.txt names experiments, not runs: convert it with --evidence-file or --sdrf-file")
        for path in sites_files:
            convert_sites_file(Path(path), experiment_runs, lambda columns: self.load_sdrf(sdrf, columns), writer)

    def _build_experiment_to_runs(self, evidence_path: Optional[str]) -> dict[str, list[str]]:
        """Each MaxQuant *Experiment* of the evidence.txt at *evidence_path* and its raw files; empty without one.

        See :meth:`_experiment_runs`.
        """
        if not evidence_path:
            return {}
        return self._experiment_runs(
            "read_csv_auto($1, delim='\t', header=true, auto_detect=true, null_padding=true)", [evidence_path]
        )

    def _lookup_runs(self, experiment: str) -> list[str] | None:
        """Resolve an Experiment token to its member run files, or ``None``.

        evidence.txt mapping first, then the SDRF ``source name`` fallback.
        Non-raising — used by the upfront validation to collect the full set of
        unresolved experiments before any output is written.
        """
        runs = self._experiment_to_runs.get(experiment)
        if runs:
            return runs
        if self._sdrf_experiment_to_runs:
            runs = self._sdrf_experiment_to_runs.get(experiment)
            if runs:
                return runs
        return None

    def _has_sample(self, experiment: str, label: str) -> bool:
        """Whether the SDRF assigns ``label`` a sample in any run of ``experiment``."""
        runs = self._lookup_runs(experiment) or []
        return any(label in self._run_labels.get(run_file_stem(run), ()) for run in runs)

    def _runs_for(self, experiment: str) -> list[str]:
        """Expand an Experiment token to its member run files.

        evidence.txt mapping first, then the SDRF ``source name`` fallback; raises
        when neither resolves the experiment (no dangling experiment token).
        """
        runs = self._lookup_runs(experiment)
        if runs is not None:
            return runs
        raise ValueError(
            f"Cannot build grouped_runs for MaxQuant Experiment {experiment!r}: no "
            "Experiment->runs mapping. Provide evidence.txt (evidence_path) or an SDRF "
            "(sdrf_path) whose 'source name' matches the Experiment."
        )

    def _detect_experiments(self, intensity_cols: dict[str, list[str]]) -> set[str]:
        """The Experiment tokens embedded in the detected intensity columns.

        TMT/iTRAQ: ``Reporter intensity N <exp>``; SILAC: ``Intensity H <exp>``;
        LFQ: ``Intensity <exp>``. This is the set every emitted pg row will need a
        ``grouped_runs`` mapping for.
        """
        if intensity_cols.get("multiplet"):
            return set(intensity_cols["multiplet"])
        reporter_cols = intensity_cols.get("reporter", [])
        if reporter_cols:
            return {_REPORTER_EXPERIMENT.fullmatch(col).group(2) or "" for col in reporter_cols}
        return {_intensity_experiment(col) for col in intensity_cols.get("intensity", [])}

    def _detect_intensity_columns(self, isobaric: bool) -> dict[str, list[str]]:
        """Detect sample-specific intensity columns in proteinGroups.txt."""
        cols = self._conn.execute(
            "SELECT column_name FROM information_schema.columns WHERE table_name='protein_groups'"
        ).fetchall()
        col_names = [c[0] for c in cols]

        # MaxQuant set up without experiment names writes the totals of its one
        # experiment ("Intensity", "Reporter intensity N"); otherwise those are the
        # sums over the experiments' columns.
        unnamed = "" in self._experiment_to_runs
        # Find Intensity <sample> columns (LFQ-style)
        intensity_cols = _intensity_columns(col_names, unnamed)
        # SILAC experiments take precedence over "Intensity <experiment>", the sum over their labels.
        multiplet = [""] if unnamed and self._multiplet else self._multiplet_experiments(intensity_cols)
        lfq_cols = [c for c in col_names if c.startswith("LFQ intensity ")]
        ibaq_cols = [c for c in col_names if c.startswith("iBAQ ") and c != "iBAQ"]

        # TMT/iTRAQ: "Reporter intensity N <experiment>" columns
        reporter_cols = _reporter_columns(col_names, unnamed)
        if reporter_cols and not isobaric:
            logger.warning(
                "proteinGroups.txt has reporter intensity columns but no SDRF declares the channels; "
                "protein groups carry the MS1 intensity only"
            )
            reporter_cols = []

        return {
            "intensity": intensity_cols,
            "lfq": lfq_cols,
            "ibaq": ibaq_cols,
            "reporter": reporter_cols,
            "multiplet": multiplet,
        }

    def _multiplet_experiments(self, intensity_cols: list[str]) -> list[str]:
        """The experiments of the SILAC ``Intensity <letter> <experiment>`` columns; empty without SILAC."""
        if not self._multiplet:
            return []
        pattern = re.compile(rf"Intensity [{''.join(self._multiplet)}] (.+)")
        return sorted({match.group(1) for column in intensity_cols if (match := pattern.fullmatch(column))})

    def _validate_experiment_run_mappings(self, intensity_cols: dict[str, list[str]]) -> None:
        """Fail before writing, listing every intensity experiment that cannot resolve to runs."""
        experiments = self._detect_experiments(intensity_cols)
        if not experiments:
            raise ValueError(
                "proteinGroups.txt has no per-experiment intensity columns; the total Intensity of MaxQuant "
                "set up without experiment names needs evidence.txt, whose raw files are its grouped_runs"
            )
        missing = sorted(exp for exp in experiments if self._lookup_runs(exp) is None)
        if missing:
            raise ValueError(
                "Cannot build grouped_runs for MaxQuant Experiment(s) "
                + ", ".join(repr(m) for m in missing)
                + ": no Experiment->runs mapping. Provide evidence.txt (evidence_path) "
                "or an SDRF (sdrf_path) whose 'source name' matches the Experiment(s)."
            )

    # ------------------------------------------------------------------
    # Transform
    # ------------------------------------------------------------------

    def _record_table(
        self, batch: pa.RecordBatch, intensity_cols: dict[str, list[str]], channels: list[tuple[str, int]], schema: pa.Schema
    ) -> pa.Table:
        """The natural pg records of a batch of proteinGroups.txt rows, as a table on *schema*.

        MaxQuant PG rows contain intensities for ALL experiments in one row, so a
        row expands into one record per experiment with an intensity entry, in
        column order. ``grouped_runs`` is the experiment expanded to its member
        run files, so the intensity reported for this experiment attributes to
        every raw file it aggregates (MaxQuant already summed across fractions per
        experiment, so the tool-reported value is kept as-is). Counts and coverage
        are the experiment's own columns.
        """
        if intensity_cols.get("reporter"):
            units = self._reporter_units(batch, intensity_cols["reporter"], channels)
        elif intensity_cols.get("multiplet"):
            units = self._multiplet_units(batch, intensity_cols["multiplet"])
        else:
            units = self._lfq_units(batch, intensity_cols.get("intensity", []))
        pairs = np.flatnonzero(units.keep.any(axis=1))
        rows, experiments = np.divmod(pairs, len(units.experiments))
        keep = units.keep[pairs]
        entry = schema.field("intensities").type.value_type
        labels = np.array(units.labels, dtype=object)
        group, leaders_kept = self._group_columns(batch, schema)
        group = group.take(rows)
        columns = {
            **{name: group.column(name) for name in group.column_names},
            **self._experiment_columns(batch, units.experiments, schema, pairs, leaders_kept[rows]),
            "grouped_runs": pa.array(
                [self._runs_for(experiment) for experiment in units.experiments], schema.field("grouped_runs").type
            ).take(experiments),
            "intensities": entry_lists(
                schema.field("intensities").type,
                keep,
                {
                    "label": labels,
                    "intensity": units.intensity[pairs],
                    "cv_params": pa.nulls(int(keep.sum()), entry.field("cv_params").type),
                },
            ),
            "additional_intensities": _additional_intensities(
                schema.field("additional_intensities").type, labels, units.names, units.additional[pairs]
            ),
        }
        return pa.Table.from_arrays(
            [columns[field.name] if field.name in columns else pa.nulls(len(pairs), field.type) for field in schema],
            schema=schema,
        )

    def _group_columns(self, batch: pa.RecordBatch, schema: pa.Schema) -> tuple[pa.Table, np.ndarray]:
        """The fields the records of each row share, a row per protein group, on the fields of *schema*,
        and whether each group keeps MaxQuant's leader (:meth:`_leader_kept`)."""
        columns = {name: values.to_numpy() for name, values in batch.to_pandas().items()}
        records = [self._pg_common_fields(_Row(columns, row)) for row in range(batch.num_rows)]
        kept = np.array([self._leader_kept(_Row(columns, row), record["pg_accessions"]) for row, record in enumerate(records)])
        return pa.Table.from_pylist(records, schema=pa.schema([schema.field(name) for name in records[0]])), kept

    @staticmethod
    def _experiment_columns(
        batch: pa.RecordBatch, experiments: list[str], schema: pa.Schema, pairs: np.ndarray, leaders_kept: np.ndarray
    ) -> dict:
        """Peptide counts, coverage and identification type of each (row, experiment) of *pairs*.

        MaxQuant does not report feature (peptide-charge) counts, so ``feature_counts`` stays null. The coverage is
        that of MaxQuant's leader, null for a pair whose group leaves it out (*leaders_kept*).
        """

        def values(name: str, suffix: str = "") -> np.ndarray:
            return _experiment_floats(batch, name, experiments, suffix).reshape(-1)[pairs]

        unique, total = np.trunc(values("Unique peptides")), np.trunc(values("Peptides"))
        counted = ~np.isnan(unique) & ~np.isnan(total)
        identification = np.column_stack(
            [_texts(batch, _column("Identification type", experiment)) for experiment in experiments]
        ).reshape(-1)[pairs]
        by_site = _flags(batch, "Only identified by site")[pairs // len(experiments)]
        return {
            "peptide_counts": _counts(schema.field("peptide_counts").type, [unique, total], counted),
            "feature_counts": _counts(schema.field("feature_counts").type, [unique, total], np.zeros(len(pairs), dtype=bool)),
            "sequence_coverage": float_array(
                np.where(leaders_kept, values("Sequence coverage", " [%]"), np.nan), schema.field("sequence_coverage").type
            ),
            "cv_params": entry_lists(
                schema.field("cv_params").type,
                np.column_stack([pd.notna(identification), by_site]),
                {"cv_name": _CV_NAMES, "cv_value": np.column_stack([identification, np.full(len(pairs), "true", dtype=object)])},
            ),
        }

    @staticmethod
    def _lfq_units(batch: pa.RecordBatch, columns: list[str]) -> _Units:
        """An ``LFQ`` entry per ``Intensity <experiment>`` column, with the experiment's LFQ intensity, iBAQ and spectral count.

        A 0 ``LFQ intensity`` or ``iBAQ`` is MaxQuant's value for one it did not
        compute and is left out; ``MS/MS count <experiment>`` (razor and unique
        peptide spectra) is a count, kept when 0.
        """
        experiments = [_intensity_experiment(column) for column in columns]
        intensity = _positive(matrix([floats(batch, column) for column in columns], batch.num_rows)).reshape(-1, 1)
        spectra = _experiment_floats(batch, "MS/MS count", experiments).reshape(-1, 1)
        quantities = [
            _positive(_experiment_floats(batch, name, experiments)).reshape(-1, 1) for name in ("LFQ intensity", "iBAQ")
        ]
        # Global counts cannot establish identification in this unit.
        keep = ~np.isnan(intensity) | (spectra > 0)
        return _Units(experiments, ["LFQ"], keep, intensity, _LFQ_NAMES, np.stack([*quantities, spectra], axis=-1))

    def _reporter_units(self, batch: pa.RecordBatch, reporter_cols: list[str], channels: list[tuple[str, int]]) -> _Units:
        """An entry per SDRF channel of each reporter experiment, with its corrected reporter intensity.

        ``channels`` pairs each label with its 0-based reporter column (its
        position in the plex). A channel with an intensity has an entry, and so
        does a channel the SDRF assigns a sample in a plex identified by MS/MS: a
        plex-level identification covers only those channels.
        """
        experiments, ri_offset = _reporter_experiments(reporter_cols)
        labels = [label for label, _ in channels]
        columns = [[ch_cols.get(index + ri_offset) for _, index in channels] for ch_cols in experiments.values()]
        for experiment, names in zip(experiments, columns):
            self._warn_dropped_tmt_channels(experiment, [label for label, name in zip(labels, names) if not name])

        def values(rename) -> np.ndarray:
            per_experiment = [matrix([floats(batch, rename(name)) for name in names], batch.num_rows) for names in columns]
            return np.stack(per_experiment, axis=1).reshape(-1, len(labels))

        intensity = _positive(values(lambda name: name))
        corrected = values(lambda name: name and name.replace("Reporter intensity", "Reporter intensity corrected"))
        present = np.array([[bool(name) for name in names] for names in columns])
        assigned = np.array([[self._has_sample(experiment, label) for label in labels] for experiment in experiments])
        identified = _experiment_floats(batch, "MS/MS count", list(experiments)).reshape(-1, 1) > 0
        tiles = (batch.num_rows, 1)
        keep = np.tile(present, tiles) & (~np.isnan(intensity) | (identified & np.tile(assigned, tiles)))
        # Beside a missing reporter intensity, a zero is MaxQuant's sentinel.
        corrected[~keep | (np.isnan(intensity) & (corrected == 0))] = np.nan
        names = np.full((len(labels), 1), "reporter_intensity_corrected", dtype=object)
        return _Units(list(experiments), labels, keep, intensity, names, corrected[:, :, None])

    def _multiplet_units(self, batch: pa.RecordBatch, experiments: list[str]) -> _Units:
        """An entry per SDRF sample of each SILAC experiment, with its ratios as numerator.

        A label with an intensity has an entry, and so does each label of an experiment identified by MS/MS.
        """
        letters, labels = list(self._multiplet), list(self._multiplet.values())
        num_rows = batch.num_rows
        intensity = _positive(
            np.stack(
                [matrix([floats(batch, _column(f"Intensity {letter}", e)) for letter in letters], num_rows) for e in experiments],
                axis=1,
            ).reshape(-1, len(letters))
        )
        identified = _experiment_floats(batch, "MS/MS count", experiments).reshape(-1, 1) > 0
        assigned = np.array([[not self._run_labels or self._has_sample(e, label) for label in labels] for e in experiments])
        keep = np.tile(assigned, (num_rows, 1)) & (~np.isnan(intensity) | identified)
        width = 2 * (len(letters) - 1)
        names = np.full((len(letters), width), None, dtype=object)
        ratios = np.full((num_rows, len(experiments), len(letters), width), np.nan)
        for k, letter in enumerate(letters):
            for e, experiment in enumerate(experiments):
                for r, (column, name) in enumerate(ratio_columns(self._multiplet, letter, experiment)):
                    names[k, r] = name
                    ratios[:, e, k, r] = floats(batch, column)
        ratios = ratios.reshape(-1, len(letters), width)
        ratios[~keep] = np.nan
        return _Units(experiments, labels, keep, intensity, names, ratios)

    def _warn_dropped_tmt_channels(self, experiment: str, dropped_channels: list[str]) -> None:
        """Warn once per experiment about declared channels absent from proteinGroups.txt.

        A channel with no matching ``Reporter intensity N <experiment>`` column
        is silently dropped from the protein-group intensities; surface it.
        """
        if not dropped_channels:
            return
        key = (experiment, tuple(sorted(dropped_channels)))
        if key in self._warned_tmt_channels:
            return
        self._warned_tmt_channels.add(key)
        logger.warning(
            "SDRF declares %d TMT/iTRAQ channel(s) with no matching reporter intensity "
            "column for experiment %r in proteinGroups.txt; dropped: %s",
            len(dropped_channels),
            experiment,
            ", ".join(dropped_channels),
        )

    @staticmethod
    def _extract_gene_names(fasta_headers: str) -> list[str] | None:
        """Extract gene names from Fasta header lines using ``GN=`` tag."""
        genes: list[str] = []
        for header in fasta_headers.split(";"):
            m = re.search(r"GN=([^\s;]+)", header)
            if m:
                gene = m.group(1)
                if gene not in genes:
                    genes.append(gene)
        return genes or None

    @staticmethod
    def _count(row: dict, column: str) -> Optional[int]:
        value = safe_float(row.get(column))
        return int(value) if value is not None else None

    def _pg_gene_names(self, row: dict) -> list[str] | None:
        """Resolve gene symbols from columns or FASTA headers."""
        r = self._resolved
        gg_raw = row.get(r.get("gg_accessions", "Gene names"))
        gg_accessions = str(gg_raw).split(";") if pd.notna(gg_raw) and gg_raw else None
        # Fallback: try Fasta headers for gene names
        if not gg_accessions:
            fasta_col = r.get("fasta_headers", "Fasta headers")
            fasta_raw = row.get(fasta_col)
            if pd.notna(fasta_raw) and fasta_raw:
                gg_accessions = self._extract_gene_names(str(fasta_raw))
        return gg_accessions

    def _pg_anchor(self, row: dict, pg_accessions: list[str]) -> str:
        """Resolve the representative protein for a group."""
        # Anchor protein (first in Majority protein IDs, or first PG accession)
        return self._group_anchor(row.get(self._resolved.get("anchor_protein", "Majority protein IDs")), pg_accessions)

    def _leader_kept(self, row: dict, pg_accessions: list[str]) -> bool:
        """Whether the group keeps MaxQuant's leader, the first ``Majority protein IDs`` entry, whose sequence
        ``Mol. weight [kDa]`` and ``Sequence coverage [%]`` describe; a target group leaves it out when it is a ``REV__`` decoy."""
        leader = next(iter(self._protein_list(row.get(self._resolved.get("anchor_protein", "Majority protein IDs")))), None)
        return leader is None or leader in pg_accessions

    def _pg_identity_fields(self, row: dict) -> tuple:
        """Resolve protein membership, names, genes, and representative."""
        r = self._resolved
        # Protein group identity
        pg_accessions = self._group_members(row.get(r.get("pg_accessions", "Protein IDs")), row.get(r.get("is_decoy", "Reverse")))

        pg_names_raw = row.get(r.get("pg_names", "Protein names"))
        pg_names = str(pg_names_raw).split(";") if pd.notna(pg_names_raw) and pg_names_raw else None
        # Fallback: use bare accessions as names (already normalised by _norm_uniprot_id)
        if not pg_names and pg_accessions:
            pg_names = list(pg_accessions)

        gg_accessions = self._pg_gene_names(row)

        anchor_protein = self._pg_anchor(row, pg_accessions)
        return pg_accessions, pg_names, gg_accessions, anchor_protein

    def _pg_common_fields(self, row: dict) -> dict:
        """Build protein-group fields shared across experiments and channels."""
        r = self._resolved
        pg_accessions, pg_names, gg_accessions, anchor_protein = self._pg_identity_fields(row)

        # Quality metrics
        global_qvalue = safe_float(row.get(r.get("global_qvalue", "Q-value")))
        is_decoy = mq_flag_to_bool(row.get(r.get("is_decoy", "Reverse"), ""))
        contaminant_val = mq_flag_to_bool(row.get(r.get("contaminant", "Potential contaminant"), ""))

        mol_weight = (
            safe_float(row.get(r.get("molecular_weight", "Mol. weight [kDa]"))) if self._leader_kept(row, pg_accessions) else None
        )

        # Additional scores
        andromeda = safe_float(row.get(r.get("andromeda_score", "Score")))
        additional_scores = []
        if andromeda is not None:
            additional_scores.append(
                {
                    "score_name": "andromeda_score",
                    "score_value": andromeda,
                    "higher_better": True,
                }
            )

        return {
            "pg_accessions": pg_accessions,
            "pg_names": pg_names,
            "gg_accessions": gg_accessions,
            "gg_names": gg_accessions,
            "gg_qvalue": None,
            "anchor_protein": anchor_protein,
            "global_qvalue": global_qvalue,
            "pg_qvalue": global_qvalue,
            "is_decoy": is_decoy,
            "contaminant": contaminant_val,
            "peptides": self._peptides_per_protein(row, pg_accessions),
            "molecular_weight": mol_weight,
            "additional_scores": additional_scores or None,
        }

    def _peptides_per_protein(self, row: dict, pg_accessions: list[str]) -> list[dict]:
        """Per-protein peptide counts from ``Peptide counts (all)``, aligned with ``Protein IDs``."""
        proteins = self._protein_list(row.get(self._resolved.get("pg_accessions", "Protein IDs")))
        counts = str(row.get("Peptide counts (all)") or "").split(";")
        if len(counts) != len(proteins) or not all(count.strip().isdigit() for count in counts):
            total = self._count(row, self._resolved.get("peptide_count_total", "Peptides")) or 0
            counts = [str(total)] * len(proteins)
        by_protein = dict(zip(proteins, counts))
        return [{"protein_name": acc, "peptide_count": int(by_protein[acc])} for acc in pg_accessions]
