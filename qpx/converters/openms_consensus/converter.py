"""Orchestrate consensusXML (+ SDRF) -> a QPX dataset (feature/psm/pg [+ run/sample]).

Interim quantms path while OpenMS ``-out_qpx`` is pre-1.1. pg carries the protein
abundance OpenMS recorded in the file, else an unnormalized unique-peptide sum.
run/sample come from the SDRF (reusing :class:`SdrfConverter`) when an
SDRF is provided; when it is, the consensusXML channels are also checked against
the SDRF ``comment[label]`` and mismatches are logged as warnings.
"""

from __future__ import annotations

import logging
import os
from collections.abc import Sequence
from pathlib import Path
from typing import Optional, Union

import pyarrow as pa
import pyarrow.parquet as pq

from qpx.converters.openms_consensus.conversion import (
    _ConversionConfig,
    _convert_in_memory,
    _convert_streaming,
    _OutputConfig,
)
from qpx.converters.openms_consensus.pg_adapter import dataset_proteins
from qpx.converters.openms_consensus.provenance import _build_provenance
from qpx.converters.orchestrator import BaseOrchestrator, newly_written_views, view_inodes
from qpx.core.constants import DATASET, FEATURE, ONTOLOGY, PG, PROVENANCE, PSM, RUN, SAMPLE
from qpx.core.engine import set_command_resources
from qpx.core.files import decompressed_sizes
from qpx.core.memory import DUCKDB_FLOOR, MemoryLimit, active_limit, megabytes
from qpx.core.scores import score_ontology_entries

_log = logging.getLogger(__name__)
_STRUCTURE_ALL = ("feature", "psm", "pg", "run", "sample")


def _as_paths(consensusxml_path) -> list[str]:
    """Normalise one path or a sequence of paths to a non-empty list of strings."""
    if isinstance(consensusxml_path, (str, os.PathLike)):
        return [str(consensusxml_path)]
    paths = [str(p) for p in consensusxml_path]
    if not paths:
        raise ValueError("At least one consensusXML input is required")
    return paths


# Above this decompressed consensusXML size, auto-select the streaming reader. A whole
# in-memory conversion peaks at ~7x the file in RAM (~7 GB at this size); streaming
# peaks at ~2.3x and takes ~1.7x as long.
_STREAM_THRESHOLD_BYTES = 1024**3


def _should_stream(path: str) -> bool:
    from qpx.converters.openms_consensus.streaming import exceeds_xml_size

    try:
        return exceeds_xml_size(path, _STREAM_THRESHOLD_BYTES)
    except OSError:
        return False


# Memory a consensusXML conversion holds beside DuckDB, per decompressed byte of the files, from runs with
# 256MiB for DuckDB on two threads and 167MB held at the start. The whole-file reader on PXD003472 (two
# groups), PXD002099, PXD001385, PXD002370, PXD001819, PXD028735, PXD007683, PXD022169 and PXD003881, of 89
# to 976MB, peaked at 0.76, 0.76, 1.40, 1.88, 1.92, 3.12, 3.62, 5.17, 4.99 and 6.42GB, 1 to 37% below these.
# The streaming reader on PXD003472, PXD002370, PXD007683, PXD009815, PXD021425, PXD014777 and PXD019777, of
# 89MB to 3.4GB, peaked at 0.53, 0.92, 1.93, 2.66, 3.15, 3.50 and 6.54GB, 2 to 33% below these. Building the
# MuData view peaked lower than either on all of them.
_IN_MEMORY_BYTES_PER_BYTE = 6.2
_STREAMING_BYTES_PER_BYTE = 2.0


def _fit_to_limit(size: int, use_stream: bool, limit: MemoryLimit) -> None:
    """Give DuckDB the memory that an estimate of the command's peak leaves under *limit*, for consensusXML files of *size* decompressed bytes.

    Raises MemoryLimitExceeded, with the limit the input needs, when the estimate with DuckDB at its
    floor passes the limit less its reserve; the connections the command opens after this get the same.
    """
    conversion = int((_STREAMING_BYTES_PER_BYTE if use_stream else _IN_MEMORY_BYTES_PER_BYTE) * size)

    def peak(share: int) -> int:
        return share + conversion

    limit.require(peak(DUCKDB_FLOOR))
    share = limit.share(peak)
    threads = limit.duckdb_threads(share)
    set_command_resources(f"{share}B", threads)
    _log.info("Under --max-memory %s, DuckDB gets %s on %d threads for the consensusXML", limit.text, megabytes(share), threads)


def _choose_reader(paths: list[str], streaming: Optional[bool]) -> bool:
    """Whether to read the consensusXML files with the streaming reader: *streaming* if given, else when one is above
    :data:`_STREAM_THRESHOLD_BYTES` or a --max-memory is too low for the in-memory reader.

    Under a --max-memory, the files are first checked to fit it for the reader chosen, which stops a
    command whose limit is too low for them.
    """
    use_stream = streaming if streaming is not None else any(_should_stream(p) for p in paths)
    limit = active_limit()
    if limit is not None:
        with limit.deferred():
            size = sum(decompressed_sizes(p)[1] for p in paths)
            if streaming is None and not use_stream:
                use_stream = DUCKDB_FLOOR + _IN_MEMORY_BYTES_PER_BYTE * size > limit.held()
                if use_stream:
                    _log.info(
                        "Reading with the streaming reader, as --max-memory %s is too low for the in-memory one", limit.text
                    )
            _fit_to_limit(size, use_stream, limit)
    return use_stream


def default_structures(sdrf_path) -> tuple[str, ...]:
    """The views a conversion writes unless told which: those of the sample metadata need the SDRF."""
    return _STRUCTURE_ALL if sdrf_path else (FEATURE, PSM, PG)


def _validate_structures(structures: tuple[str, ...], sdrf_path: Optional[str]) -> None:
    """Reject unknown structure names and run/sample requested without an SDRF."""
    unknown = [s for s in structures if s not in _STRUCTURE_ALL]
    if unknown:
        raise ValueError(f"Unknown structure(s) {unknown}; valid values are {list(_STRUCTURE_ALL)}")
    metadata = set(structures).intersection({"run", "sample"})
    if metadata and not sdrf_path:
        raise ValueError(f"An SDRF is required to write {sorted(metadata)}")


def _collect_score_names(table_path: Path) -> set[str]:
    """Read ``additional_scores`` score names from a written parquet file."""
    table = pq.read_table(str(table_path), columns=["additional_scores"])
    names: set[str] = set()
    for row in table.column("additional_scores").to_pylist():
        if row:
            for score in row:
                if score and score.get("score_name"):
                    names.add(score["score_name"])
    return names


def _write_sdrf_metadata(
    output_folder: Path,
    output_prefix: str,
    sdrf_path: str,
    requested: set[str],
) -> tuple[dict[str, Path], list[dict]]:
    """Write the requested SDRF-backed run/sample structures.

    Returns ``(paths, run_ontology_entries)`` — the paths of those written, none for an
    SDRF without a row, and the entries collected from the same ``SdrfConverter``
    instance (its parse state populates the run ontology), so callers need not
    re-parse the SDRF.
    """
    metadata = requested.intersection({"run", "sample"})
    if not metadata:
        return {}, []

    from qpx.converters.sdrf import SdrfConverter

    paths = {
        "sample": output_folder / f"{output_prefix}.sample.parquet",
        "run": output_folder / f"{output_prefix}.run.parquet",
    }
    earlier = view_inodes(output_folder, output_prefix)
    with SdrfConverter() as sdrf_converter:
        sdrf_converter.convert(
            sdrf_path=sdrf_path,
            sample_output=str(paths["sample"]) if "sample" in metadata else None,
            run_output=str(paths["run"]) if "run" in metadata else None,
        )
        run_ontology = list(sdrf_converter.run_ontology_entries())
    return {name: paths[name] for name in newly_written_views(output_folder, output_prefix, earlier)}, run_ontology


def _remove_orphaned_metadata(output_folder: Path, output_prefix: str) -> None:
    """Remove metadata after an empty rerun only if no same-prefix data remains."""
    if any((output_folder / f"{output_prefix}.{view}.parquet").is_file() for view in _STRUCTURE_ALL):
        return
    for view in (DATASET, ONTOLOGY, PROVENANCE):
        (output_folder / f"{output_prefix}.{view}.parquet").unlink(missing_ok=True)


class OpenMSConsensusConverter(BaseOrchestrator):  # pylint: disable=too-few-public-methods
    """consensusXML + SDRF -> QPX views.

    A single-entry orchestrator (``convert``) — the interim counterpart to the
    other converter classes, kept as a class for call-site symmetry with them.
    """

    def convert(
        self,
        consensusxml_path: Union[str, os.PathLike, Sequence[Union[str, os.PathLike]]],
        output_folder: str,
        output_prefix: str = "openms",
        sdrf_path: Optional[str] = None,
        structures: Optional[tuple[str, ...]] = None,
        creator: str = "openms-consensus",
        streaming: Optional[bool] = None,
        project_accession: Optional[str] = None,
        include_unassigned_psms: bool = True,
    ) -> dict[str, Path]:
        """Write the requested QPX views and return ``{structure: parquet path}``.

        ``consensusxml_path`` is one consensusXML or a sequence of them. Several
        inputs (e.g. one per sample group) become ONE dataset: each file keeps its
        own column -> run mapping and identification metadata, rows go to the same
        views, pg spans all inputs and provenance lists every input. Two inputs
        must not contain the same run (``ValueError``).

        ``include_unassigned_psms`` (default ``True``) controls whether
        unassigned PeptideIdentifications from the source reach ``psm.parquet``.
        They are retained to preserve identification evidence; pass ``False``
        to exclude them.

        Requested feature/PSM/PG views with no exportable records are skipped
        with a warning and excluded from output metadata. After successful core
        conversion, remove any existing file for each skipped view and this
        output prefix so Dataset cannot discover stale records. Other requested
        views are still exported; an entirely empty export returns an empty dict.
        When no same-prefix core or run/sample views remain, their orphaned
        ontology/provenance/dataset metadata is also removed.

        ``feature_id`` records a link in the exported dataset, not quantification
        status. It is only populated when both feature and PSM views are emitted;
        PSM-only output leaves it null even for assigned identifications.
        ``PSM.with_feature()`` and ``PSM.without_feature()`` filter these links.

        The feature view always omits consensus features without peptide hits.
        Protein inference always uses every identification, regardless of this
        option.

        ``structures`` selects which of feature/psm/pg/run/sample to emit; by
        default all of them with an SDRF, else feature, psm and pg. pg
        carries the protein abundance OpenMS recorded in the file, else an
        unnormalized unique-peptide sum. The sum stays an additional intensity
        beside OpenMS' value.

        ``streaming`` picks the consensusXML reader: ``None`` (default) auto-selects
        — the low-memory streaming reader when any input is above ``_STREAM_THRESHOLD_BYTES``
        or a --max-memory is too low for the in-memory reader (an in-memory conversion
        peaks at ~7x the file in RAM, streaming at ~2.3x), else
        the faster in-memory pyopenms load. ``True``/``False`` forces the choice.

        ``project_accession`` (e.g. ``PXD001819``) is stamped into dataset.parquet.
        """
        if structures is None:
            structures = default_structures(sdrf_path)
        _validate_structures(structures, sdrf_path)
        consensusxml_paths = _as_paths(consensusxml_path)
        requested = set(structures)

        out = Path(output_folder)
        out.mkdir(parents=True, exist_ok=True)
        written: dict[str, Path] = {}

        dataset = dataset_proteins(consensusxml_paths) if "feature" in requested else None
        config = _ConversionConfig(
            _OutputConfig(out, output_prefix, creator), structures, sdrf_path, include_unassigned_psms, dataset
        )

        if {"feature", "psm", "pg"}.intersection(structures):
            use_stream = _choose_reader(consensusxml_paths, streaming)
            if use_stream:
                # A shared identification pre-pass precedes batched output of all
                # views; the complete XML map is never retained in memory.
                written.update(_convert_streaming(consensusxml_paths, config))
            else:
                # In-memory path: pyopenms loads the map once (fast for smaller files);
                # the adapters iterate it cheaply. Both paths write the same rows; a few
                # float values (PEP, mass error) can differ in the last bit.
                written.update(_convert_in_memory(consensusxml_paths, config))

        for view in (FEATURE, PSM, PG):
            if view in requested and view not in written:
                (out / f"{output_prefix}.{view}.parquet").unlink(missing_ok=True)
                _log.warning("No exportable %s records; skipping %s Parquet output.", view.upper(), view.upper())

        sdrf_paths, run_ontology = _write_sdrf_metadata(out, output_prefix, sdrf_path, requested)
        written.update(sdrf_paths)

        # Metadata tables (ontology / provenance / dataset) — written when the
        # core + run/sample structures they describe are present. Best-effort:
        # ontology entries only materialise when a PSI-MS term resolves.
        if written:
            self._write_metadata(config, written, consensusxml_paths, run_ontology, project_accession)
        else:
            _remove_orphaned_metadata(out, output_prefix)

        return written

    def _write_metadata(
        self,
        config: _ConversionConfig,
        written: dict[str, Path],
        consensusxml_paths: list[str],
        run_ontology: list[dict],
        project_accession: Optional[str] = None,
    ) -> None:
        """Write ontology/provenance/dataset metadata tables (best-effort).

        Mirrors the ``openms`` enrichment path: ontology collects the run-level
        terms from the SDRF plus the score names discovered in the written core
        tables; provenance records the consensusXML -> QPX conversion steps; the
        dataset table carries the project-level metadata.
        """
        out, output_prefix = config.output.folder, config.output.prefix
        requested = set(config.structures)
        ontology_entries = list(run_ontology)
        for view in (PSM, FEATURE, PG):
            path = written.get(view)
            if not path:
                continue
            try:
                names = _collect_score_names(path)
            except (KeyError, pa.ArrowInvalid):
                continue
            if names:
                ontology_entries.extend(score_ontology_entries(names, view=view))  # noqa: PERF401
        ontology = self._write_ontology(out, output_prefix, ontology_entries)

        structures = sorted(requested.intersection(written, {PSM, FEATURE, PG, RUN, SAMPLE}))
        if ontology is not None:
            structures.append(ONTOLOGY)
        provenance_records, software_name, software_version = _build_provenance(structures, consensusxml_paths)
        self._write_provenance(out, output_prefix, provenance_records)
        # No provenance_records here: a None version would take the first step's version (the search engine).
        self._write_dataset(
            out,
            output_prefix,
            project_accession,
            software_name=software_name,
            software_version=software_version,
        )
