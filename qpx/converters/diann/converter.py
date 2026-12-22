"""DIA-NN orchestrator — composes Feature and PG adapters."""

from __future__ import annotations

import contextlib
import logging
import re
from pathlib import Path

from qpx._version import __version__
from qpx.converters.base import resolve_columns
from qpx.converters.diann.base_adapter import copy_report, fit_to_limit, report_batch_rows
from qpx.converters.diann.feature_adapter import DiannFeatureAdapter
from qpx.converters.diann.feature_sql import SCORE_SOURCE_COLUMNS
from qpx.converters.diann.pg_adapter import PG_SOURCE_COLUMNS, DiannPgAdapter
from qpx.converters.mappings import get_field_mappings, get_tool_meta
from qpx.converters.orchestrator import BaseOrchestrator, newly_written_views, view_inodes
from qpx.converters.sdrf import convert_sdrf_views
from qpx.core.constants import FEATURE, MZ, ONTOLOGY, PEPMAP, PG
from qpx.core.engine import create_connection
from qpx.core.files import decompressed_sizes
from qpx.core.memory import active_limit, hold_less_freed_memory
from qpx.core.scores import field_ontology_entries, score_ontology_entries
from qpx.writers.run_batches import sort_run_batches

logger = logging.getLogger(__name__)

# --fixed-mod / --var-mod NAME,MASS,SITES[,label] on the logged command line.
_DIANN_MOD_RE = re.compile(r"--(?:fixed-mod|var-mod)\s+([^,\s]+),([-+]?[\d.]+)")


def parse_diann_mod_masses(log_path: str | None) -> tuple[tuple[str, float], ...]:
    """The ``(name, mass delta)`` modifications declared on the logged DIA-NN command line."""
    if not log_path:
        return ()
    try:
        with open(log_path, encoding="utf-8", errors="replace") as fh:
            return tuple(dict.fromkeys((name, float(mass)) for line in fh for name, mass in _DIANN_MOD_RE.findall(line)))
    except OSError:
        logger.debug("Could not read DIA-NN log: %s", log_path)
    return ()


class DiaNNConverter(BaseOrchestrator):
    """Orchestrate full DIA-NN conversion to QPX format."""

    _DIANN_VERSION_RE = re.compile(r"DIA-NN\s+([\d.]+)")

    def __init__(
        self,
        report_path,
        sdrf_path=None,
        max_memory=None,
        max_cpus=None,
        diann_log: str | None = None,
    ):
        self.report_path = str(report_path)
        self.sdrf_path = str(sdrf_path) if sdrf_path else None
        self._memory = max_memory
        self._threads = max_cpus
        self._diann_log = diann_log
        self._ontology_entries: list[dict] = []
        self._resolved_mappings_by_view: dict[str, dict] = {}
        # Views written by this run, in write order; provenance lists only these.
        self._written_views: list[str] = []
        # The copy of the report that the feature and pg adapters both read (see copy_report).
        self._report_copy: str | None = None

    def convert_features(
        self,
        mzml_info_folder=None,
        qvalue_threshold=None,
        output_folder=".",
        output_prefix=None,
        fragments=False,
    ):
        output_folder = Path(output_folder)
        prefix = output_prefix or "diann"
        earlier = view_inodes(output_folder, prefix)
        with DiannFeatureAdapter(
            duckdb_memory=self._memory,
            duckdb_threads=self._threads,
        ) as adapter:
            adapter.convert(
                diann_report=self._report_copy or self.report_path,
                output_path=str(output_folder / f"{prefix}.feature.parquet"),
                mzml_info_folder=str(mzml_info_folder) if mzml_info_folder else None,
                sdrf_path=self.sdrf_path,
                qvalue_threshold=qvalue_threshold,
                batch_rows=report_batch_rows(self._memory),
                mod_masses=parse_diann_mod_masses(self._diann_log),
            )
            self._ontology_entries.extend(score_ontology_entries(adapter.get_discovered_scores(), view=FEATURE))
            cols = adapter.get_table_columns("report")
            mappings = {**get_field_mappings("diann", "feature"), **SCORE_SOURCE_COLUMNS}
            self._resolved_mappings_by_view[FEATURE] = resolve_columns(mappings, cols)
            adapter.write_pepmap(str(output_folder / f"{prefix}.pepmap.parquet"))
            if fragments:
                adapter.write_fragments(str(output_folder / f"{prefix}.fragment.parquet"), qvalue_threshold)
        self._written_views += newly_written_views(output_folder, prefix, earlier)
        logger.info("DIA-NN feature conversion complete")

    def convert_pg(
        self,
        pg_matrix_path=None,
        output_folder=".",
        output_prefix=None,
        qvalue_threshold=None,
    ):
        output_folder = Path(output_folder)
        prefix = output_prefix or "diann"
        pg_path = output_folder / f"{prefix}.pg.parquet"
        # A report without rows gives no file: one left by an earlier conversion would stand in for it.
        # The writer replaces the file only on success, so a failed conversion keeps the earlier one.
        earlier = pg_path.stat().st_ino if pg_path.is_file() else None
        with DiannPgAdapter(
            duckdb_memory=self._memory,
            duckdb_threads=self._threads,
            mod_masses=parse_diann_mod_masses(self._diann_log),
        ) as adapter:
            adapter.convert(
                diann_report=self._report_copy or self.report_path,
                pg_matrix_path=str(pg_matrix_path) if pg_matrix_path else None,
                sdrf_path=self.sdrf_path,
                output_path=str(pg_path),
                qvalue_threshold=qvalue_threshold,
                batch_rows=report_batch_rows(self._memory),
            )
            self._ontology_entries.extend(score_ontology_entries(adapter.get_discovered_scores(), view=PG))
            cols = adapter.get_table_columns("report")
            resolved = resolve_columns({**get_field_mappings("diann", "pg"), **PG_SOURCE_COLUMNS}, cols)
            if adapter.additional_maxlfq_from_matrix:
                resolved.pop("maxlfq", None)
            self._resolved_mappings_by_view[PG] = resolved
        if earlier is not None and pg_path.stat().st_ino == earlier:
            pg_path.unlink()
        # The adapter writes a few dozen runs at a time, fewer rows than a row group: a
        # protein query would read every group. Batches of runs sorted by protein serve
        # both protein and run queries (see RUN_BATCH), in batches that fit the room a limit leaves.
        if pg_path.is_file():
            limit = active_limit()
            sort_run_batches(
                pg_path,
                "anchor_run",
                ("anchor_protein", "anchor_run", "label", "pg_id"),
                memory=None if limit is None else limit.room(),
            )
            self._written_views.append(PG)
        logger.info("DIA-NN PG conversion complete")

    def convert_features_and_pg(
        self,
        mzml_info_folder=None,
        qvalue_threshold=None,
        output_folder=".",
        output_prefix=None,
        fragments=False,
        pg_matrix_path=None,
    ):
        """:meth:`convert_features` and then :meth:`convert_pg`, both reading one copy of a report that needs one.

        See :func:`copy_report`. The pg view follows the features rather than converting beside
        them, where its own DuckDB connection would hold its memory on top of theirs.
        """
        with self._shared_report_copy(pg_matrix_path):
            self.convert_features(
                mzml_info_folder=mzml_info_folder,
                qvalue_threshold=qvalue_threshold,
                output_folder=output_folder,
                output_prefix=output_prefix,
                fragments=fragments,
            )
            self.convert_pg(
                pg_matrix_path=pg_matrix_path,
                output_folder=output_folder,
                output_prefix=output_prefix,
                qvalue_threshold=qvalue_threshold,
            )

    @contextlib.contextmanager
    def _shared_report_copy(self, pg_matrix_path):
        """Have the feature and pg adapters read one copy of the report when it needs one, removed at the end.

        Under a command's --max-memory, the adapters get DuckDB resources that fit the report (see
        fit_to_limit), checked before the copy of a Parquet report and after that of a TSV report,
        whose copy is not stopped for passing the limit, so that a limit too low for the report
        and *pg_matrix_path* stops the command before it writes a view, with the limit they need.
        """
        limit = active_limit()
        parquet = self.report_path.endswith(".parquet")
        by_column = False
        matrix_bytes = decompressed_sizes(pg_matrix_path)[1] if limit is not None and pg_matrix_path else 0
        if limit is not None and parquet:
            by_column = self._fit_to_limit(self.report_path, limit, matrix_bytes)
        elif limit is not None:
            # The estimate comes after the copy, whose threads would keep arenas of their own.
            hold_less_freed_memory()
        copy = None
        try:
            with limit.deferred() if limit is not None and not parquet else contextlib.nullcontext():
                conn = create_connection(self._memory, self._threads)
                try:
                    copy = copy_report(conn, self.report_path, by_column)
                finally:
                    conn.close()
                if limit is not None and not parquet:
                    self._fit_to_limit(copy.path, limit, matrix_bytes)
            self._report_copy = copy.path if copy else None
            yield
        finally:
            self._report_copy = None
            if copy:
                copy.remove()

    def _fit_to_limit(self, report: str, limit, matrix_bytes: int) -> bool:
        self._memory, self._threads, by_column = fit_to_limit(report, limit, matrix_bytes)
        return by_column

    def convert_mz(
        self,
        mzml_statistics_folder,
        output_folder=".",
        output_prefix=None,
        matched_scans=None,
        feature_parquet=None,
    ):
        """Generate the ``mz`` view from mzML-statistics MS2 spectra.

        Writes only the feature-matched MS2 scans (the PSM fragment spectra).
        ``matched_scans`` (a set of ``(run_file_name, scan)`` tuples) may be
        supplied directly; otherwise it is read from ``feature_parquet``, the
        generated feature view (default ``{prefix}.feature.parquet`` in
        ``output_folder``), whose ``scan`` column links each feature to its MS2
        scan. The view is skipped when that feature view cannot be read.
        Peak arrays are written to the ``mz`` / ``intensity`` float32 list columns.
        """
        from qpx.converters.diann.mz_adapter import DiannMzAdapter

        output_folder = Path(output_folder)
        prefix = output_prefix or "diann"
        if not mzml_statistics_folder or not list(Path(mzml_statistics_folder).glob("*_ms2_info.parquet")):
            logger.warning("no *_ms2_info.parquet in %s; skipping m/z view", mzml_statistics_folder)
            return None
        if matched_scans is None:
            matched_scans = self._extract_matched_scans_from_feature(
                feature_parquet or output_folder / f"{prefix}.feature.parquet"
            )
            if matched_scans is None:
                return None
        adapter = DiannMzAdapter()
        written = adapter.convert(
            mzml_statistics_folder=str(mzml_statistics_folder),
            output_path=str(output_folder / f"{prefix}.mz.parquet"),
            matched_scans=matched_scans,
        )
        # The writer creates no file when no spectrum matched.
        if written:
            self._written_views.append(MZ)
        logger.info("DIA-NN mz conversion complete")
        return written

    def _extract_matched_scans_from_feature(self, feature_parquet) -> set[tuple[str, int]] | None:
        """Return the ``(run_file_name, scan)`` pairs from a generated feature view.

        The feature view's ``scan`` column (filled by the DIA-NN feature adapter,
        e.g. via RT matching in ``_merge_scan_info``) is the authoritative
        feature-to-MS2-scan link. Returns ``None`` if the columns are absent.
        """
        import pyarrow as pa
        import pyarrow.compute as pc
        import pyarrow.parquet as pq

        try:
            table = pq.read_table(str(feature_parquet), columns=["run_file_name", "scan"])
        except (FileNotFoundError, KeyError, pa.ArrowInvalid, pa.ArrowIOError):
            logger.warning("could not read run_file_name/scan from %s; skipping m/z view", feature_parquet)
            return None
        scans = table.column("scan")
        pairs = (
            pa.table(
                {
                    "run": table.column("run_file_name").take(pc.call_function("list_parent_indices", [scans])),
                    "scan": pc.call_function("list_flatten", [scans]),
                }
            )
            .filter(pc.field("scan").is_valid())
            .group_by(["run", "scan"])
            .aggregate([])
        )
        matched = set(zip(pairs.column("run").to_pylist(), pairs.column("scan").to_pylist()))
        logger.info("matched %s (run_file_name, scan) from feature view", len(matched))
        return matched

    def convert_sdrf(
        self,
        output_folder: str | Path,
        prefix: str = "diann",
    ) -> None:
        """Convert SDRF to sample.parquet and run.parquet."""
        output_folder = Path(output_folder)
        if not self.sdrf_path:
            logger.warning("No SDRF given: no sample or run view is written, and missed_cleavages stays null without its enzyme")
            return
        written = convert_sdrf_views(self.sdrf_path, output_folder, prefix, self._ontology_entries)
        self._written_views += written
        if written:
            logger.info("SDRF conversion complete (sample + run)")

    def write_ontology(self, output_folder: str | Path, prefix: str = "diann") -> None:
        """Write combined ontology.parquet with all accumulated entries."""
        entries = list(self._ontology_entries)
        for view_name, mappings in self._resolved_mappings_by_view.items():
            entries.extend(
                field_ontology_entries(
                    view=view_name,
                    resolved_mappings=mappings,
                    tool_name=get_tool_meta("diann")["tool_name"],
                )
            )
        if self._write_ontology(Path(output_folder), prefix, entries) is not None:
            self._written_views.append(ONTOLOGY)

    def write_provenance(self, output_folder: str | Path, prefix: str = "diann") -> None:
        """Write provenance.parquet with DIA-NN + QPX conversion steps."""
        records = [
            {
                "step_order": 1,
                "step_category": "quantification",
                "step_name": "precursor_quantification",
                "tool_name": "DIA-NN",
                "tool_version": self._diann_version,
                "tool_uri": None,
                "parameters": None,
                "config": None,
                "output_views": [view for view in self._written_views if view in (FEATURE, PG, PEPMAP, "fragment")],
            },
            {
                "step_order": 2,
                "step_category": "format_conversion",
                "step_name": "diann_to_qpx",
                "tool_name": "qpx",
                "tool_version": __version__,
                "tool_uri": None,
                "parameters": [
                    {"key": "report_path", "value": Path(self.report_path).name},
                ],
                "config": None,
                "output_views": list(self._written_views),
            },
        ]
        self._write_provenance(Path(output_folder), prefix, records)

    def write_dataset(
        self,
        output_folder: str | Path,
        prefix: str = "diann",
        project_accession: str | None = None,
    ) -> None:
        """Write dataset.parquet with project-level metadata."""
        self._write_dataset(
            Path(output_folder),
            prefix,
            project_accession,
            software_name="DIA-NN",
            software_version=self._diann_version,
        )

    @property
    def _diann_version(self) -> str | None:
        """The DIA-NN version named in the summary log."""
        return self._parse_diann_version(self._diann_log)

    @classmethod
    def _parse_diann_version(cls, log_path: str | None) -> str | None:
        """Extract the first DIA-NN version found in a summary log."""
        if not log_path:
            return None
        try:
            with open(log_path, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    match = cls._DIANN_VERSION_RE.search(line)
                    if match:
                        return match.group(1)
        except OSError:
            logger.debug("Could not read DIA-NN log: %s", log_path)
        return None
