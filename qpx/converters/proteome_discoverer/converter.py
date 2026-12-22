"""Proteome Discoverer orchestrator: PSM, feature and pg views from the text exports."""

from __future__ import annotations

import logging
from pathlib import Path

from qpx._version import __version__
from qpx.converters.channel_labels import experiment_runs_from_sdrf, normalize_label, read_sdrf_labels
from qpx.converters.mappings import get_tool_meta
from qpx.converters.orchestrator import BaseOrchestrator, newly_written_views, view_inodes
from qpx.converters.proteome_discoverer.feature_adapter import ProteomeDiscovererFeatureAdapter, reporter_channels
from qpx.converters.proteome_discoverer.pg_adapter import ProteomeDiscovererPgAdapter, master_groups, read_proteins
from qpx.converters.proteome_discoverer.psm_adapter import ProteomeDiscovererPsmAdapter
from qpx.converters.proteome_discoverer.reports import runs_by_file_id
from qpx.core.constants import FEATURE, PEPMAP, PG, PSM
from qpx.core.engine import set_command_resources
from qpx.core.files import decompressed_sizes, is_gzip
from qpx.core.memory import DUCKDB_FLOOR, MemoryLimit, active_limit, megabytes
from qpx.core.scores import field_ontology_entries, score_ontology_entries

logger = logging.getLogger(__name__)
_TOOL = "proteome_discoverer"

# Memory a Proteome Discoverer command holds under --max-memory beside the process's baseline and
# DuckDB's share, from runs with DuckDB at 256MiB and 1GB on eight threads, 168MB at the start. An
# export of at least 76 MB holds a fixed part and a part per byte of it, a smaller one about 14.5
# bytes per byte: the PSMs.txt of PXD083739, PXD073725 and PXD081613 (8.9, 30.7 and 144 MB), two
# prefixes of the last (18 and 55 MB) and a file of four times its rows (578 MB) held 0.10, 0.38,
# 1.14, 0.26, 0.70 and 1.60 GB, 0 to 36% below these.
_CONVERSION_BYTES = 1_025_000_000
_CONVERSION_BYTES_PER_PSM_BYTE = 1
_SMALL_BYTES_PER_PSM_BYTE = 14.5

# The smallest DuckDB share the PSM export converts on, per byte of it: four copies of
# PXD081613's (578 MB) converted on 675 MB and not on 637 MB, a smaller one converted on the floor.
_MIN_SHARE_PER_PSM_BYTE = 1.25

# The smallest share a gzipped export converts on, whatever its size: DuckDB reads it through two
# buffers of 16 times the max_line_size it is read with (see reports.load_psms), 640 MB. Gzipped, the
# PSMs.txt of PXD081613 and PXD073725 (144 and 31 MB) converted on 644 and 665 MB and not on 625 and 628 MB.
_GZIP_MIN_SHARE = 700_000_000


class ProteomeDiscovererConverter(BaseOrchestrator):
    """Orchestrate the conversion of Proteome Discoverer ``PSMs.txt`` and ``Proteins.txt``."""

    def __init__(self, output_directory, max_memory=None, max_cpus=None):
        self._output_dir = Path(output_directory)
        self._adapter_options = {"duckdb_memory": max_memory, "duckdb_threads": max_cpus}
        self._resolved_mappings_by_view: dict[str, dict] = {}

    def convert(self, psm_file, proteins_file=None, *, input_files=None, sdrf_file=None, output_prefix=None, **options):
        """Write the views the exports support; *input_files* names the raw run of each ``File ID``."""
        out = self._output_dir
        out.mkdir(parents=True, exist_ok=True)
        limit = active_limit()
        if limit is not None:
            self._fit_to_limit(limit, psm_file)
        prefix = output_prefix or _TOOL
        earlier = view_inodes(out, prefix)
        runs = runs_by_file_id(input_files) if input_files else None
        ontology_entries: list[dict] = []
        groups, genes = {}, {}
        proteins = read_proteins(str(proteins_file)) if proteins_file else None
        if proteins is not None:
            groups, genes = master_groups(proteins)

        with ProteomeDiscovererPsmAdapter(**self._adapter_options) as psm_adapter:
            psm_adapter.load_psms(str(psm_file), runs)
            if sdrf_file:
                _check_sdrf(sdrf_file, psm_adapter.get_table_columns("pd_psms"), psm_adapter.runs())
            # The pg file groups take their runs through File ID, which the psm view does not need.
            psm_runs = (runs or psm_adapter.runs_by_file_id()) if proteins is not None else None
            psm_adapter.convert(str(out / f"{prefix}.psm.parquet"), rank1_only=options.get("rank1_only", False))
            ontology_entries.extend(score_ontology_entries(psm_adapter.get_discovered_scores(), view=PSM))
            self._resolved_mappings_by_view[PSM] = psm_adapter.get_resolved_columns()

        with ProteomeDiscovererFeatureAdapter(**self._adapter_options) as feature_adapter:
            feature_adapter.load_psms(str(psm_file), runs)
            feature_adapter.load_protein_groups(groups, genes)
            if feature_adapter.convert(str(out / f"{prefix}.feature.parquet")):
                ontology_entries.extend(score_ontology_entries(feature_adapter.get_discovered_scores(), view=FEATURE))
                feature_adapter.write_pepmap(str(out / f"{prefix}.pepmap.parquet"))

        if proteins is not None:
            with ProteomeDiscovererPgAdapter(**self._adapter_options) as pg_adapter:
                pg_adapter.convert(proteins, str(out / f"{prefix}.pg.parquet"), psm_runs)
                ontology_entries.extend(score_ontology_entries(pg_adapter.get_discovered_scores(), view=PG))
                self._resolved_mappings_by_view[PG] = pg_adapter.get_resolved_columns()

        if sdrf_file:
            ontology_entries.extend(self.convert_sdrf(sdrf_file, prefix))
        self._write_metadata(out, prefix, earlier, ontology_entries, options.get("project_accession"))

    def _fit_to_limit(self, limit: MemoryLimit, psm_file) -> None:
        """Give the adapters the DuckDB memory and threads that the PSM export *psm_file*, plain or gzipped, leaves under *limit*.

        Raises MemoryLimitExceeded, with the limit the export needs, when the estimate of the
        command's peak with DuckDB at the most it needs to the smallest share it converts on
        passes the limit less its reserve, before a view is written. DuckDB gets the most that
        the estimate leaves.
        """
        psm_bytes = decompressed_sizes(psm_file)[1]
        min_share = max(_MIN_SHARE_PER_PSM_BYTE * psm_bytes, _GZIP_MIN_SHARE if is_gzip(psm_file) else 0)

        def peak(share: int) -> int:
            held = min(_SMALL_BYTES_PER_PSM_BYTE * psm_bytes, _CONVERSION_BYTES + _CONVERSION_BYTES_PER_PSM_BYTE * psm_bytes)
            return int(max(share, min_share) + held)

        limit.require(peak(DUCKDB_FLOOR))
        share = limit.share(peak)
        threads = limit.duckdb_threads(share)
        set_command_resources(f"{share}B", threads)
        self._adapter_options = {"duckdb_memory": f"{share}B", "duckdb_threads": threads}
        logger.info(
            "Under --max-memory %s, DuckDB gets %s on %d threads for the PSM export", limit.text, megabytes(share), threads
        )

    def convert_sdrf(self, sdrf_file, prefix: str) -> list[dict]:
        """Write the sample and run views of an SDRF; returns their ontology terms."""
        from qpx.converters.sdrf import SdrfConverter

        with SdrfConverter() as conv:
            conv.convert(
                sdrf_path=str(sdrf_file),
                sample_output=str(self._output_dir / f"{prefix}.sample.parquet"),
                run_output=str(self._output_dir / f"{prefix}.run.parquet"),
            )
            return conv.run_ontology_entries()

    def _write_metadata(self, out, prefix, earlier, ontology_entries, project_accession):
        tool_name = get_tool_meta(_TOOL)["tool_name"]
        for view_name, mappings in self._resolved_mappings_by_view.items():
            ontology_entries.extend(field_ontology_entries(view=view_name, resolved_mappings=mappings, tool_name=tool_name))
        self._write_ontology(out, prefix, ontology_entries)
        self._write_provenance(out, prefix, self._provenance(newly_written_views(out, prefix, earlier)))
        self._write_dataset(out, prefix, project_accession, software_name=tool_name, software_version=None)

    @staticmethod
    def _provenance(written: list[str]) -> list[dict]:
        """The steps that gave the *written* views."""
        common = {"tool_version": None, "tool_uri": None, "parameters": None, "config": None}
        return [
            {
                **common,
                "step_order": 1,
                "step_category": "database_search",
                "step_name": "spectrum_identification",
                "tool_name": "Proteome Discoverer",
                "output_views": [view for view in written if view in (FEATURE, PEPMAP, PG, PSM)],
            },
            {
                **common,
                "step_order": 2,
                "step_category": "format_conversion",
                "step_name": "proteome_discoverer_to_qpx",
                "tool_name": "qpx",
                "tool_version": __version__,
                "output_views": written,
            },
        ]


def _check_sdrf(sdrf_file, columns, runs) -> None:
    """Check an SDRF against the *runs* of a PSM export and its *columns* before a view is written.

    A run the SDRF does not list is warned about, as no run or sample row describes it. When the export
    has reporter columns, an SDRF that lists none of its runs stops the conversion, as its samples cannot be
    the channels, and so does a label the SDRF names for one of its runs that none of them reports; the rows
    of runs the export lacks are not its channels.
    """
    listed = {run for files in (experiment_runs_from_sdrf(str(sdrf_file)) or {}).values() for run in files}
    channels = set(reporter_channels(columns).values())
    if channels and not runs & listed:
        raise ValueError(
            f"The SDRF lists none of the runs of the PSM export ({_first(runs)}), so its samples are not the reporter "
            f"channels; the SDRF lists {_first(listed) or 'no run'}"
        )
    if absent := sorted(runs - listed):
        logger.warning(
            "%d run(s) of the PSM export are not in the SDRF, so no run or sample row describes them: %s",
            len(absent),
            ", ".join(absent),
        )
    if not channels:
        return
    missing = {normalize_label(label) for label in read_sdrf_labels(str(sdrf_file), runs) or ()} - channels
    if missing:
        raise ValueError(
            f"SDRF labels {', '.join(sorted(missing))} are not reporter channels of the PSM export ({', '.join(sorted(channels))})"
        )


def _first(runs, shown: int = 3) -> str:
    """The first *shown* of *runs*, sorted, for a message."""
    names = sorted(runs)
    return ", ".join(names[:shown]) + (f" and {len(names) - shown} more" if len(names) > shown else "")
