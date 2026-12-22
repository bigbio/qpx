"""Orchestrate QuantMS MSstats and SDRF conversion to QPX."""

from __future__ import annotations

import json
import logging
from pathlib import Path

from qpx._version import __version__
from qpx.converters.orchestrator import BaseOrchestrator
from qpx.converters.quantms_msstats.feature_adapter import (
    FEATURE_IDENTITY_COMPOSITE,
    QuantmsMsstatsFeatureAdapter,
)
from qpx.converters.sdrf import SdrfConverter
from qpx.core.constants import FEATURE, ONTOLOGY, RUN, SAMPLE
from qpx.core.engine import set_command_resources
from qpx.core.files import open_decompressed, sha256_file, text_sizes
from qpx.core.memory import DUCKDB_FLOOR, MemoryLimit, active_limit, megabytes
from qpx.core.scores import field_ontology_entries

logger = logging.getLogger(__name__)

# Memory a quantms MSstats command holds under --max-memory beside the process's baseline and
# DuckDB's share, from runs with DuckDB at 256MiB and 1GB, and for the larger tables at their
# smallest share and at 11GB, on eight threads, 168MB at the start. A table of at least 36 MB holds a
# fixed part and a part per byte of it, a smaller one about 16.8 bytes per byte. The tables of
# PXD001819, PXD009815, PXD036786, PXD019777, PXD007683, PXD066672, PXD056598, PXD014750 (TMTpro
# and TMT11), PXD046444, PXD071205 and PXD015261 (12 to 1234 MB) held 0.17, 0.45, 0.51, 0.37, 0.66,
# 0.68, 0.52, 0.69, 0.59, 0.60, 0.50 and 0.89 GB, 2 to 84% below these. Prefixes of three of them
# (10 to 149 MB) held 0.15 to 0.38 GB, up to four times less.
_CONVERSION_BYTES = 580_000_000
_CONVERSION_BYTES_PER_CSV_BYTE = 0.4
_SMALL_BYTES_PER_CSV_BYTE = 16.8

# The smallest DuckDB share the table converts on, per row, by the table's columns: with a Channel
# column (TMT), with a Reference but no Channel column, and the rest (DIA-NN). PXD066672,
# PXD071205, PXD046444, PXD056598 and PXD036786 (the rest) converted on 702, 2187, 1593, 1512 and
# 317 MB and not on 663, 2125, 1512, 1431 and 309 MB, and PXD019777 (Reference) on 787 and not on 750
# MB, 4 to 26% below these. The Channel tables converted on the floor but PXD015261 (4.6 M rows), on
# 400 MB and not on 268 MB, which leaves their rate bounded above, not measured.
_MIN_SHARE_PER_ROW = 360
_MIN_SHARE_PER_ROW_CHANNEL = 135
_MIN_SHARE_PER_ROW_REFERENCE = 510

# Feature records the writer buffers per write; each write is split into row groups of the writer's size.
_BATCH_SIZE = 50_000


def dataset_prefix(msstats_file: Path) -> str:
    """The output prefix of a conversion that is given none: the name of the dataset that quantms put in *msstats_file*'s."""
    return msstats_file.stem.removesuffix(".sdrf_openms_design_msstats_in") or "quantms_msstats"


class QuantmsMsstatsConverter(BaseOrchestrator):
    """Convert QuantMS legacy MSstats plus SDRF input to QPX Parquet."""

    def __init__(
        self,
        max_memory: str | None = None,
        max_cpus: int | None = None,
    ):
        self._max_memory = max_memory
        self._max_cpus = max_cpus

    def convert(
        self,
        msstats_file: str | Path,
        sdrf_file: str | Path,
        output_folder: str | Path,
        output_prefix: str | None = None,
        project_accession: str | None = None,
    ) -> str:
        """Run Feature, SDRF, and metadata conversion."""
        msstats_file = Path(msstats_file)
        sdrf_file = Path(sdrf_file)
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        limit = active_limit()
        if limit is not None:
            self._fit_to_limit(limit, msstats_file)
        prefix = output_prefix or dataset_prefix(msstats_file)

        feature_path = output_folder / f"{prefix}.feature.parquet"
        resolved = self._write_features(msstats_file, sdrf_file, feature_path)

        with SdrfConverter(
            duckdb_memory=self._max_memory,
            duckdb_threads=self._max_cpus,
        ) as sdrf_converter:
            sdrf_converter.convert(
                sdrf_path=str(sdrf_file),
                sample_output=str(output_folder / f"{prefix}.sample.parquet"),
                run_output=str(output_folder / f"{prefix}.run.parquet"),
            )
            ontology_entries = sdrf_converter.run_ontology_entries()

        ontology_entries.extend(
            field_ontology_entries(
                view=FEATURE,
                resolved_mappings=resolved,
                tool_name="QuantMS/MSstats",
            )
        )
        self._write_ontology(output_folder, prefix, ontology_entries)
        provenance_records = self.provenance_records(msstats_file, sdrf_file, resolved)
        self._write_provenance(output_folder, prefix, provenance_records)
        self._write_dataset(
            output_folder,
            prefix,
            project_accession,
            software_name="QuantMS/MSstats",
            software_version=None,
            provenance_records=provenance_records,
        )
        return prefix

    def _fit_to_limit(self, limit: MemoryLimit, msstats_file: Path) -> None:
        """Give the adapters the DuckDB memory and threads that the *msstats_file* leaves under *limit*.

        Raises MemoryLimitExceeded, with the limit the table needs, when the estimate of the
        command's peak with DuckDB at the most it needs to the smallest share it converts on
        passes the limit less its reserve, before a view is written. DuckDB gets the most that
        the estimate leaves. The estimate reads the table once, to count its rows.
        """
        csv_bytes, rows = text_sizes(msstats_file)
        with open_decompressed(msstats_file) as handle:
            header = handle.readline()
        if b"Channel" in header:
            min_share_per_row = _MIN_SHARE_PER_ROW_CHANNEL
        elif b"Reference" in header:
            min_share_per_row = _MIN_SHARE_PER_ROW_REFERENCE
        else:
            min_share_per_row = _MIN_SHARE_PER_ROW

        def peak(share: int) -> int:
            held = min(_SMALL_BYTES_PER_CSV_BYTE * csv_bytes, _CONVERSION_BYTES + _CONVERSION_BYTES_PER_CSV_BYTE * csv_bytes)
            return int(max(share, min_share_per_row * rows) + held)

        limit.require(peak(DUCKDB_FLOOR))
        share = limit.share(peak)
        threads = limit.duckdb_threads(share)
        set_command_resources(f"{share}B", threads)
        self._max_memory, self._max_cpus = f"{share}B", threads
        logger.info(
            "Under --max-memory %s, DuckDB gets %s on %d threads for the MSstats table", limit.text, megabytes(share), threads
        )

    def _write_features(self, msstats_file: Path, sdrf_file: Path, feature_path: Path) -> dict[str, str]:
        """Write feature batches and return the resolved source columns."""
        with QuantmsMsstatsFeatureAdapter(
            duckdb_memory=self._max_memory,
            duckdb_threads=self._max_cpus,
        ) as adapter:
            adapter.convert(
                msstats_path=str(msstats_file),
                sdrf_path=str(sdrf_file),
                output_path=str(feature_path),
                chunksize=_BATCH_SIZE,
            )
            return adapter.get_resolved_columns()

    @staticmethod
    def provenance_records(
        msstats_file: Path,
        sdrf_file: Path,
        resolved: dict[str, str],
    ) -> list[dict]:
        """Build source and conversion provenance records."""
        output_views = [FEATURE, SAMPLE, RUN, ONTOLOGY]
        config = json.dumps(
            {
                "source_columns": resolved,
                "identity_composite": list(FEATURE_IDENTITY_COMPOSITE),
                "missing_values": "typed null; scan uses an empty list when unavailable",
                "protein_aggregation": "not performed",
                "unique_peptide": ("true only when a sequence maps to one ProteinName value containing one accession"),
            },
            sort_keys=True,
        )
        return [
            {
                "step_order": 1,
                "step_category": "quantification",
                "step_name": "quantms_msstats_feature_quantification",
                "tool_name": "QuantMS/MSstats",
                "tool_version": None,
                "tool_uri": "https://github.com/bigbio/quantms",
                "parameters": None,
                "config": None,
                "output_views": [FEATURE],
            },
            {
                "step_order": 2,
                "step_category": "format_conversion",
                "step_name": "quantms_msstats_to_qpx",
                "tool_name": "qpx",
                "tool_version": __version__,
                "tool_uri": "https://github.com/bigbio/qpx",
                "parameters": [
                    {"key": "msstats_file", "value": msstats_file.name},
                    {"key": "msstats_sha256", "value": sha256_file(msstats_file)},
                    {"key": "sdrf_file", "value": sdrf_file.name},
                    {"key": "sdrf_sha256", "value": sha256_file(sdrf_file)},
                ],
                "config": config,
                "output_views": output_views,
            },
        ]
