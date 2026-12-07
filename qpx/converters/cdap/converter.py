"""CDAP orchestrator -- composes PSM, Feature, and PG adapters."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Iterable, Optional

from qpx._version import __version__
from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter
from qpx.converters.cdap.pg_adapter import CdapPgAdapter
from qpx.converters.cdap.psm_adapter import CdapPsmAdapter
from qpx.converters.channel_labels import fraction_groups_from_sdrf
from qpx.converters.mappings import get_tool_meta
from qpx.converters.orchestrator import BaseOrchestrator, newly_written_views, view_inodes
from qpx.core.constants import FEATURE, PG, PSM
from qpx.core.engine import create_converter_connection, set_command_resources
from qpx.core.files import text_sizes
from qpx.core.memory import DUCKDB_FLOOR, MemoryLimit, active_limit, megabytes
from qpx.core.scores import field_ontology_entries, score_ontology_entries

logger = logging.getLogger(__name__)

# Memory a CDAP command holds under --max-memory beside the process's baseline and DuckDB's share,
# from runs with DuckDB at 256MiB and 1GB, and for the larger studies at their smallest share and
# at 4.5 to 11GB, on eight threads, 168MB at the start. The PSM files of a study of at least 79 MB
# hold a fixed part and a part per byte of them, a smaller one about 16 bytes per byte. Three
# prefixes of PDC000251's files (5.5, 15 and 39 MB) and the studies PDC000251, PDC000451, PDC000245,
# PDC000441 and PDC000615 (71, 110, 257, 607 and 1258 MB) held 0.04, 0.22, 0.61, 0.86, 1.30, 1.45,
# 2.20 and 3.58 GB, 1 to 32% below these, bar the 5.5 MB prefix (0.04 GB). The LFQ study
# PDC000109 (944 MB) held 1.23 GB, under half of them.
_CONVERSION_BYTES = 1_105_000_000
_CONVERSION_BYTES_PER_PSM_BYTE = 2
_SMALL_BYTES_PER_PSM_BYTE = 16

# The smallest DuckDB share the PSM files convert on: a part per row and one per byte. PDC000451,
# PDC000245, PDC000441, PDC000615 and PDC000109 converted on 462, 1068, 2437, 3875 and 5062 MB and not
# on 450, 1012, 2375, 3718 and 4781 MB, 4 to 15% below these; the smaller studies converted on the floor.
_MIN_SHARE_PER_ROW = 1_200
_MIN_SHARE_PER_PSM_BYTE = 2

# Rows per DuckDB->pandas batch: a batch is held as Python objects until it is written.
_BATCH_SIZE = 50_000
# A protein group carries the values of all its features, so fewer of them make a batch.
_PG_BATCH_SIZE = 5_000


class CdapConverter(BaseOrchestrator):  # pylint: disable=too-few-public-methods
    """Orchestrate full CDAP conversion to QPX format.

    A CPTAC study directory (e.g. ``PDC000440``) contains many ``*.psm``
    tab-separated files.  The orchestrator runs three adapters in sequence:

    1. :class:`CdapPsmAdapter` -- one PSM record per ``.psm`` row.
    2. :class:`CdapFeatureAdapter` -- aggregate PSMs into peptidoform features.
    3. :class:`CdapPgAdapter` -- aggregate features into protein groups,
       reading the feature parquet just written.
    """

    def __init__(
        self,
        max_memory: str | None = None,
        max_cpus: int | None = None,
    ):
        self._max_memory = max_memory
        self._max_cpus = max_cpus
        self._resolved_mappings_by_view: dict[str, dict] = {}

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def convert(
        self,
        psm_dir: str | Path,
        output_folder: str | Path,
        output_prefix: str = "cdap",
        structures: Optional[Iterable[str]] = None,
        project_accession: Optional[str] = None,
        sdrf_path: Optional[str | Path] = None,
        run_units: Optional[dict[str, list[str]]] = None,
    ) -> None:
        """Convert a single CDAP study directory to QPX Parquet files.

        Args:
            psm_dir: Directory containing one study's ``*.psm`` files.
            output_folder: Destination directory for QPX outputs.
            output_prefix: Prefix for output filenames (default: ``cdap``).
            structures: Iterable of structures to produce (subset of
                ``{psm, feature, pg}``). When ``None`` all three are produced.
            project_accession: PDC study accession written into
                ``dataset.parquet``.
            sdrf_path: SDRF defining the ``grouped_runs`` quantification units.
            run_units: Run -> runs of its quantification unit, as PDC metadata
                gives them; takes precedence over ``sdrf_path``. Runs named by
                neither are grouped by their ``_fNN`` suffix.
        """
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        limit = active_limit()
        if limit is not None:
            self._fit_to_limit(limit, list(Path(psm_dir).glob("*.psm")))
        prefix = output_prefix or "cdap"
        earlier = view_inodes(output_folder, prefix)

        requested = self._normalize_structures(structures)
        logger.info("CDAP converter producing: %s", sorted(requested))

        ontology_entries: list[dict] = []
        psm_path = output_folder / f"{prefix}.psm.parquet"
        feature_path = output_folder / f"{prefix}.feature.parquet"
        pg_path = output_folder / f"{prefix}.pg.parquet"
        if PG in requested and FEATURE not in requested and not feature_path.exists():
            raise ValueError(
                f"The pg view is aggregated from {feature_path.name}: request the feature view too, or write it first"
            )

        self._convert_psm_and_feature(requested, psm_dir, psm_path, feature_path, ontology_entries)
        self._convert_pg(
            requested,
            feature_path,
            pg_path,
            ontology_entries,
            run_units or fraction_groups_from_sdrf(sdrf_path and str(sdrf_path)),
        )
        self._write_metadata(output_folder, prefix, earlier, ontology_entries, project_accession)

    # ------------------------------------------------------------------
    # Conversion sub-steps
    # ------------------------------------------------------------------

    def _fit_to_limit(self, limit: MemoryLimit, psm_files: list[Path]) -> None:
        """Give the adapters the DuckDB memory and threads that the *psm_files* leave under *limit*.

        Raises MemoryLimitExceeded, with the limit the files need, when the estimate of the
        command's peak with DuckDB at the most it needs to the smallest share it converts on
        passes the limit less its reserve, before a view is written. DuckDB gets the most that
        the estimate leaves. Views requested one by one take less than the estimate, which
        is of the three together. The estimate reads the files once, to count their rows.
        """
        psm_bytes = sum(path.stat().st_size for path in psm_files)
        rows = sum(text_sizes(path)[1] for path in psm_files)

        def peak(share: int) -> int:
            held = min(_SMALL_BYTES_PER_PSM_BYTE * psm_bytes, _CONVERSION_BYTES + _CONVERSION_BYTES_PER_PSM_BYTE * psm_bytes)
            return max(share, _MIN_SHARE_PER_ROW * rows + _MIN_SHARE_PER_PSM_BYTE * psm_bytes) + held

        limit.require(peak(DUCKDB_FLOOR))
        share = limit.share(peak)
        threads = limit.duckdb_threads(share)
        set_command_resources(f"{share}B", threads)
        self._max_memory, self._max_cpus = f"{share}B", threads
        logger.info(
            "Under --max-memory %s, DuckDB gets %s on %d threads for the PSM files", limit.text, megabytes(share), threads
        )

    def _convert_psm_and_feature(self, requested, psm_dir, psm_path, feature_path, ontology_entries):
        """Run PSM and Feature adapters with shared DuckDB connection."""
        need_shared = PSM in requested and FEATURE in requested
        shared_conn = create_converter_connection(memory_limit=self._max_memory, threads=self._max_cpus) if need_shared else None
        try:
            if PSM in requested:
                with CdapPsmAdapter(
                    duckdb_memory=self._max_memory,
                    duckdb_threads=self._max_cpus,
                    conn=shared_conn,
                ) as adapter:
                    adapter.convert(psm_dir=str(psm_dir), output_path=str(psm_path), chunksize=_BATCH_SIZE)
                    ontology_entries.extend(score_ontology_entries(adapter.get_discovered_scores(), view=PSM))
                    self._resolved_mappings_by_view[PSM] = adapter.get_resolved_columns()
                logger.info("CDAP PSM conversion complete")

            if FEATURE in requested:
                with CdapFeatureAdapter(
                    duckdb_memory=self._max_memory,
                    duckdb_threads=self._max_cpus,
                    conn=shared_conn,
                ) as adapter:
                    adapter.convert(psm_dir=str(psm_dir), output_path=str(feature_path), chunksize=_BATCH_SIZE)
                    ontology_entries.extend(score_ontology_entries(adapter.get_discovered_scores(), view=FEATURE))
                    self._resolved_mappings_by_view[FEATURE] = adapter.get_resolved_columns()
                logger.info("CDAP feature conversion complete")
        finally:
            if shared_conn is not None:
                shared_conn.close()

    def _convert_pg(self, requested, feature_path, pg_path, ontology_entries, run_units=None):
        """Run PG adapter using existing feature.parquet."""
        if PG not in requested:
            return
        if not feature_path.exists():
            # No PSM passed the feature filters, such as AmbiguousMatch: no protein group is quantified.
            logger.warning("No features were written, so the pg view is not written either")
            return
        with CdapPgAdapter(
            duckdb_memory=self._max_memory,
            duckdb_threads=self._max_cpus,
        ) as adapter:
            adapter.convert(
                feature_path=str(feature_path), output_path=str(pg_path), chunksize=_PG_BATCH_SIZE, run_units=run_units
            )
            ontology_entries.extend(score_ontology_entries(adapter.get_discovered_scores(), view=PG))
        logger.info("CDAP PG conversion complete")

    def _write_metadata(self, output_folder, prefix, earlier, ontology_entries, project_accession):
        """Write ontology, provenance, and dataset files."""
        tool_meta = get_tool_meta("cdap")
        for view_name, mappings in self._resolved_mappings_by_view.items():
            ontology_entries.extend(
                field_ontology_entries(view=view_name, resolved_mappings=mappings, tool_name=tool_meta["tool_name"])
            )
        self._write_ontology(output_folder, prefix, ontology_entries)
        self._write_provenance(output_folder, prefix, newly_written_views(output_folder, prefix, earlier))
        self._write_dataset(
            output_folder,
            prefix,
            project_accession,
            software_name=tool_meta["tool_name"],
            software_version=tool_meta.get("tool_versions"),
        )

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _normalize_structures(structures: Optional[Iterable[str]]) -> set[str]:
        """Resolve the requested structures (defaulting to PSM+Feature+PG)."""
        valid = {PSM, FEATURE, PG}
        if structures is None:
            return set(valid)
        requested = {s.strip().lower() for s in structures if s and s.strip()}
        unknown = requested - valid
        if unknown:
            raise ValueError(f"Unknown CDAP structures: {sorted(unknown)}")
        return requested or set(valid)

    def _write_provenance(
        self,
        output_folder: Path,
        prefix: str,
        records: list[str],
    ) -> None:
        """Write provenance.parquet with CDAP + QPX conversion steps; *records* are the views written."""
        prov_records = [
            {
                "step_order": 1,
                "step_category": "database_search",
                "step_name": "cdap_msgf_search",
                "tool_name": "MS-GF+",
                "tool_version": None,
                "tool_uri": "https://github.com/MSGFPlus/msgfplus",
                "parameters": None,
                "config": None,
                "output_views": [view for view in records if view in (FEATURE, PG, PSM)],
            },
            {
                "step_order": 2,
                "step_category": "format_conversion",
                "step_name": "cdap_to_qpx",
                "tool_name": "qpx",
                "tool_version": __version__,
                "tool_uri": None,
                "parameters": None,
                "config": None,
                "output_views": records,
            },
        ]
        super()._write_provenance(output_folder, prefix, prov_records)
