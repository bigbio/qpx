"""MaxQuant orchestrator — composes PSM, Feature, and PG adapters."""

import csv
import logging
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import ExitStack
from functools import partial
from pathlib import Path
from typing import Callable, Optional

from qpx._version import __version__
from qpx.converters.mappings import get_tool_meta
from qpx.converters.maxquant.base_adapter import MaxQuantBaseAdapter
from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter
from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter
from qpx.converters.maxquant.protein_fields import write_protein_view
from qpx.converters.maxquant.psm_adapter import MaxQuantPsmAdapter
from qpx.converters.orchestrator import BaseOrchestrator, newly_written_views, view_inodes
from qpx.converters.sdrf import convert_sdrf_views
from qpx.core.constants import FEATURE, PEPMAP, PG, PSM
from qpx.core.files import open_decompressed
from qpx.core.scores import field_ontology_entries, score_ontology_entries
from qpx.core.sdrf import SDRFHandler
from qpx.writers import SiteWriter

logger = logging.getLogger(__name__)

# Rows per batch read from each MaxQuant table.
_BATCH_SIZE = 100_000


def _views_with_input(msms_file, evidence_file, protein_groups_file) -> list[str]:
    """The views whose MaxQuant input file was given."""
    inputs = ((PSM, msms_file), (FEATURE, evidence_file), (PG, protein_groups_file))
    return [view for view, path in inputs if path]


def _wants(structures, view: str, path) -> bool:
    """Whether *view* is among the *structures* asked for and its MaxQuant input file given."""
    return view in structures and bool(path)


class _EvidenceRuns:
    """The Experiment -> raw files mapping of the evidence loaded for the features, and the pg view that takes it.

    With a *pool*, the protein groups are converted on it as soon as the evidence is loaded.
    """

    def __init__(self, pg_view: Callable, pool: Optional[ThreadPoolExecutor] = None):
        self.runs: Optional[dict[str, list[str]]] = None
        self._pg_view = pg_view
        self._pool = pool
        self._written: Optional[Future] = None

    def loaded(self, runs: dict[str, list[str]]) -> None:
        """Keep the mapping of the evidence just loaded, and start the pg view when there is a pool."""
        self.runs = runs
        if self._pool is not None:
            self._written = self._pool.submit(self._pg_view, runs)

    def pg_view(self):
        """The ontology entries and source mappings of the pg view, waiting for it when it runs on the pool."""
        return self._written.result() if self._written is not None else self._pg_view(self.runs)


class MaxQuantConverter(BaseOrchestrator):
    """Orchestrate full MaxQuant conversion to QPX format."""

    def __init__(self, max_memory=None, max_cpus=None, beside=None):
        """*beside*: whether the protein groups, SDRF views and msms.txt load beside the features, by default only without limits.

        Each table's DuckDB connection gets *max_memory* and *max_cpus*.
        """
        self._memory = max_memory
        self._cpus = max_cpus
        self._together = max_memory is None and max_cpus is None if beside is None else beside
        self._resolved_mappings_by_view: dict[str, dict] = {}

    def convert(
        self,
        output_folder,
        msms_file=None,
        evidence_file=None,
        protein_groups_file=None,
        sdrf_file=None,
        output_prefix=None,
        structures=None,
        spectral_data=False,
        project_accession=None,
        sites_files=(),
        peptides_file=None,
    ):
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        prefix = output_prefix or "maxquant"
        earlier = view_inodes(output_folder, prefix)

        if structures is None:
            structures = _views_with_input(msms_file, evidence_file, protein_groups_file)

        ontology_entries: list[dict] = []
        pg = _wants(structures, PG, protein_groups_file)
        features = _wants(structures, FEATURE, evidence_file)
        psms = _wants(structures, PSM, msms_file)
        self._place_channels(sdrf_file, features and evidence_file, pg and protein_groups_file, *sites_files)
        pg_view = partial(self._convert_pg, protein_groups_file, evidence_file, sdrf_file, output_folder / f"{prefix}.pg.parquet")
        psm_view = partial(
            self._convert_psms,
            msms_file=msms_file,
            sdrf_file=sdrf_file,
            output_path=output_folder / f"{prefix}.psm.parquet",
            spectral_data=spectral_data,
        )
        # The pool stops before the PSM adapter closes, as it may still be writing with it.
        with ExitStack() as stack, ThreadPoolExecutor(max_workers=4, thread_name_prefix="qpx-maxquant") as pool:
            side = self._beside(pool, features)
            sdrf_written = self._start_sdrf(sdrf_file, output_folder, prefix, ontology_entries, side)
            beside_psms, msms_loaded = self._open_psms_beside(stack, side, psms, msms_file, spectral_data)
            psms_written = None
            evidence = _EvidenceRuns(pg_view, side if pg else None)

            def loaded(runs: dict[str, list[str]]) -> None:
                # The SDRF views are written, and an unsupported SDRF has failed, before any other view.
                if sdrf_written is not None:
                    sdrf_written.result()
                if pg or sites_files:
                    evidence.loaded(runs)

            def converted(evidence_feature_ids: dict) -> None:
                nonlocal psms_written
                psms_written = pool.submit(psm_view, beside_psms, evidence_feature_ids=evidence_feature_ids, loading=msms_loaded)

            # Features go first: each PSM links to its feature through msms.txt "Evidence ID", and
            # the protein groups and sites take the experiments of the evidence loaded for them.
            evidence_feature_ids = None
            if features:
                entries, evidence_feature_ids = self._convert_features(
                    evidence_file,
                    protein_groups_file,
                    sdrf_file,
                    output_folder / f"{prefix}.feature.parquet",
                    peptides_path=peptides_file,
                    link_evidence=psms,
                    loaded=loaded if pg or sites_files or sdrf_written is not None else None,
                    converted=converted if beside_psms else None,
                    pool=side,
                )
                ontology_entries.extend(entries)
                logger.info("MaxQuant feature conversion complete")

            if psms:
                entries, self._resolved_mappings_by_view[PSM] = self._psm_view(psm_view, psms_written, evidence_feature_ids)
                ontology_entries.extend(entries)
                logger.info("MaxQuant PSM conversion complete")

            if pg:
                entries, self._resolved_mappings_by_view[PG] = evidence.pg_view()
                ontology_entries.extend(entries)
                logger.info("MaxQuant PG conversion complete")

        if sites_files:
            self._convert_sites(sites_files, evidence_file, sdrf_file, output_folder / f"{prefix}.site.parquet", evidence.runs)

        self._write_conversion_metadata(output_folder, prefix, earlier, project_accession, ontology_entries)

    @staticmethod
    def _place_channels(sdrf_file, *tables) -> None:
        """Place the SDRF channels in the reporter columns of each of the *tables* to be read, so one none places fails first.

        Called before any view is written; the adapters place them again in the tables they read. A falsy table is skipped.
        """
        if not sdrf_file:
            return
        for path in filter(None, tables):
            with open_decompressed(path) as table:
                columns = next(csv.reader([table.readline().decode(errors="replace").rstrip("\r\n")], delimiter="\t"))
            MaxQuantBaseAdapter.load_sdrf(str(sdrf_file), columns)

    def _beside(self, pool, features: bool):
        """*pool*, to load the protein groups, SDRF views and msms.txt beside the features, or None.

        Beside, the SDRF views and msms.txt load on threads while the evidence loads, and the
        PSMs are written while the feature file closes and the pepmap is written. Under a limit
        too low for a connection per table the views are converted one after the other.
        """
        return pool if features and self._together else None

    def _psm_adapter(self) -> MaxQuantPsmAdapter:
        return MaxQuantPsmAdapter(duckdb_memory=self._memory, duckdb_threads=self._cpus)

    def _open_psms_beside(self, stack: ExitStack, pool, psms: bool, msms_file, spectral_data: bool):
        """With a *pool*, open the PSM adapter on *stack* and start loading msms.txt on the pool; returns both.

        Converted one after the other, the PSM adapter opens only once the features are written.
        """
        if pool is None or not psms:
            return None, None
        adapter = stack.enter_context(self._psm_adapter())
        return adapter, pool.submit(adapter.load_msms, str(msms_file), spectral_data)

    def _start_sdrf(self, sdrf_file, output_folder: Path, prefix: str, ontology_entries: list[dict], pool=None):
        """Write the SDRF views, on *pool* when given; returns that write, which goes on beside the caller."""
        if not sdrf_file:
            return None
        if pool is not None:
            return pool.submit(self._convert_sdrf, sdrf_file, output_folder, prefix, ontology_entries)
        self._convert_sdrf(sdrf_file, output_folder, prefix, ontology_entries)
        return None

    def _psm_view(self, psm_view: Callable, written: Optional[Future], evidence_feature_ids):
        """The ontology entries and source mappings of the PSM view: of its *written* beside the features, or written now."""
        if written is not None:
            return written.result()
        with self._psm_adapter() as adapter:
            return psm_view(adapter, evidence_feature_ids=evidence_feature_ids)

    @staticmethod
    def _convert_sdrf(sdrf_file, output_folder: Path, prefix: str, ontology_entries: list[dict]) -> None:
        """Write sample/run metadata (if the SDRF has the required columns).

        The channel design is resolved first, so an unsupported SDRF fails before any view is written.
        """
        SDRFHandler(str(sdrf_file)).get_experiment_type_from_sdrf()
        if convert_sdrf_views(str(sdrf_file), output_folder, prefix, ontology_entries):
            logger.info("SDRF conversion complete")

    def _write_provenance(self, output_folder: Path, prefix: str, records: list[str]) -> None:
        """Write provenance.parquet with MaxQuant + QPX conversion steps; *records* are the views written."""
        steps = [
            {
                "step_order": 1,
                "step_category": "database_search",
                "step_name": "spectrum_identification",
                "tool_name": "MaxQuant",
                "tool_version": None,
                "tool_uri": None,
                # The primary intensities: `Reporter intensity` and `Intensity`, not their corrected or LFQ forms.
                "parameters": [{"key": "isotope_corrected", "value": "false"}, {"key": "normalization", "value": "none"}],
                "config": None,
                "output_views": [view for view in records if view in (FEATURE, PEPMAP, PG, PSM, "protein", "site")],
            },
            {
                "step_order": 2,
                "step_category": "format_conversion",
                "step_name": "maxquant_to_qpx",
                "tool_name": "qpx",
                "tool_version": __version__,
                "tool_uri": None,
                "parameters": None,
                "config": None,
                "output_views": records,
            },
        ]
        super()._write_provenance(output_folder, prefix, steps)

    @staticmethod
    def _convert_psms(adapter, msms_file, sdrf_file, output_path, spectral_data, evidence_feature_ids=None, loading=None):
        """Write PSMs with *adapter*; returns their ontology entries and source mappings.

        *loading* is the load of msms.txt into *adapter* already started, if any.
        """
        if loading is None:
            adapter.load_msms(str(msms_file), spectral_data)
        else:
            loading.result()
        adapter.convert_loaded(
            msms_path=str(msms_file),
            output_path=str(output_path),
            chunksize=_BATCH_SIZE,
            sdrf_path=str(sdrf_file) if sdrf_file else None,
            evidence_feature_ids=evidence_feature_ids,
        )
        return score_ontology_entries(adapter.get_discovered_scores(), view=PSM), adapter.get_resolved_columns()

    def _convert_features(self, evidence_file, protein_groups_file, sdrf_file, output_path, converted=None, **options):
        """Write features and their pepmap.

        Returns the features' ontology entries and the evidence id -> feature_id map.
        *converted*, when given, is called with the map before the feature file closes.
        *options*, ``peptides_path``, ``link_evidence``, ``loaded`` and ``pool``, go to :meth:`MaxQuantFeatureAdapter.convert`.
        """
        pepmap_path = f"{str(output_path).removesuffix('feature.parquet')}pepmap.parquet"

        def written(evidence_feature_ids: dict) -> None:
            # The pepmap is written while the last features are encoded.
            if converted:
                converted(evidence_feature_ids)
            adapter.write_pepmap(pepmap_path)

        with MaxQuantFeatureAdapter(
            duckdb_memory=self._memory,
            duckdb_threads=self._cpus,
        ) as adapter:
            adapter.convert(
                evidence_path=str(evidence_file),
                output_path=str(output_path),
                sdrf_path=str(sdrf_file) if sdrf_file else None,
                protein_groups_path=(str(protein_groups_file) if protein_groups_file else None),
                chunksize=_BATCH_SIZE,
                converted=written,
                **options,
            )
            entries = score_ontology_entries(adapter.get_discovered_scores(), view=FEATURE)
            self._resolved_mappings_by_view[FEATURE] = adapter.get_resolved_columns()
            return entries, adapter.evidence_feature_ids

    def _convert_pg(self, protein_groups_file, evidence_file, sdrf_file, output_path, experiment_runs=None):
        """Write protein groups; returns their ontology entries and source mappings."""
        with MaxQuantPgAdapter(
            experiment_runs=experiment_runs,
            duckdb_memory=self._memory,
            duckdb_threads=self._cpus,
        ) as adapter:
            adapter.convert(
                protein_groups_path=str(protein_groups_file),
                output_path=str(output_path),
                sdrf_path=str(sdrf_file) if sdrf_file else None,
                evidence_path=str(evidence_file) if evidence_file else None,
                chunksize=_BATCH_SIZE,
            )
            entries = score_ontology_entries(adapter.get_discovered_scores(), view=PG)
            mappings = adapter.get_resolved_columns()
        write_protein_view(str(protein_groups_file), f"{str(output_path).removesuffix('pg.parquet')}protein.parquet")
        return entries, mappings

    def _convert_sites(self, sites_files, evidence_file, sdrf_file, output_path, experiment_runs=None) -> None:
        """Write the site view of the ``Sites.txt`` tables."""
        with (
            MaxQuantPgAdapter(duckdb_memory=self._memory, duckdb_threads=self._cpus) as adapter,
            SiteWriter(output_path) as writer,
        ):
            adapter.write_sites(sites_files, evidence_file, sdrf_file, writer, experiment_runs)

    def _write_conversion_metadata(self, output_folder, prefix, earlier, project_accession, ontology_entries):
        """Write field ontology, provenance, and dataset metadata."""
        for view_name, mappings in self._resolved_mappings_by_view.items():
            ontology_entries.extend(
                field_ontology_entries(
                    view=view_name,
                    resolved_mappings=mappings,
                    tool_name=get_tool_meta("maxquant")["tool_name"],
                )
            )

        self._write_ontology(output_folder, prefix, ontology_entries)
        self._write_provenance(output_folder, prefix, newly_written_views(output_folder, prefix, earlier))
        self._write_dataset(
            output_folder,
            prefix,
            project_accession,
            software_name="MaxQuant",
            software_version=None,
        )
