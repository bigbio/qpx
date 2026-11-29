"""MaxQuant orchestrator — composes PSM, Feature, and PG adapters."""

import logging
from concurrent.futures import Future, ThreadPoolExecutor
from functools import partial
from pathlib import Path
from typing import Callable, Optional

from qpx._version import __version__
from qpx.converters.mappings import get_tool_meta
from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter
from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter
from qpx.converters.maxquant.protein_fields import write_protein_view
from qpx.converters.maxquant.psm_adapter import MaxQuantPsmAdapter
from qpx.converters.orchestrator import BaseOrchestrator
from qpx.converters.sdrf import convert_sdrf_views
from qpx.core.constants import FEATURE, ONTOLOGY, PEPMAP, PG, PSM, RUN, SAMPLE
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

    def __init__(self, max_memory=None, max_cpus=None):
        self._memory = max_memory
        self._cpus = max_cpus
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
    ):
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        prefix = output_prefix or "maxquant"

        if structures is None:
            structures = _views_with_input(msms_file, evidence_file, protein_groups_file)

        ontology_entries: list[dict] = []
        if sdrf_file:
            self._convert_sdrf(sdrf_file, output_folder, prefix, ontology_entries)

        pg = _wants(structures, PG, protein_groups_file)
        features = _wants(structures, FEATURE, evidence_file)
        pg_view = partial(self._convert_pg, protein_groups_file, evidence_file, sdrf_file, output_folder / f"{prefix}.pg.parquet")
        with ThreadPoolExecutor(max_workers=1, thread_name_prefix="qpx-maxquant-pg") as pool:
            evidence = _EvidenceRuns(pg_view, pool if self._converts_pg_beside(pg, features) else None)

            # Features go first: each PSM links to its feature through msms.txt "Evidence ID", and
            # the protein groups and sites take the experiments of the evidence loaded for them.
            evidence_feature_ids = None
            if features:
                entries, evidence_feature_ids, wrote_pepmap = self._convert_features(
                    evidence_file,
                    protein_groups_file,
                    sdrf_file,
                    output_folder / f"{prefix}.feature.parquet",
                    link_evidence=_wants(structures, PSM, msms_file),
                    loaded=evidence.loaded if pg or sites_files else None,
                )
                ontology_entries.extend(entries)
                if wrote_pepmap:
                    structures = [*structures, PEPMAP]
                logger.info("MaxQuant feature conversion complete")

            if _wants(structures, PSM, msms_file):
                self._convert_psms(
                    msms_file,
                    sdrf_file,
                    output_folder / f"{prefix}.psm.parquet",
                    spectral_data,
                    ontology_entries,
                    evidence_feature_ids,
                )
                logger.info("MaxQuant PSM conversion complete")

            if pg:
                entries, self._resolved_mappings_by_view[PG] = evidence.pg_view()
                ontology_entries.extend(entries)
                logger.info("MaxQuant PG conversion complete")

        if sites_files:
            self._convert_sites(sites_files, evidence_file, sdrf_file, output_folder / f"{prefix}.site.parquet", evidence.runs)
            structures = [*structures, "site"]

        self._write_conversion_metadata(output_folder, prefix, structures, project_accession, ontology_entries)

    def _converts_pg_beside(self, pg: bool, features: bool) -> bool:
        """Whether the protein groups are converted on a thread beside the features.

        Under a memory or thread limit the views are converted one after the other,
        as a second connection would take the limit again.
        """
        return pg and features and self._memory is None and self._cpus is None

    @staticmethod
    def _convert_sdrf(sdrf_file, output_folder: Path, prefix: str, ontology_entries: list[dict]) -> None:
        """Write sample/run metadata (if the SDRF has the required columns).

        The channel design is resolved first, so an unsupported SDRF fails before any view is written.
        """
        SDRFHandler(str(sdrf_file)).get_experiment_type_from_sdrf()
        if convert_sdrf_views(str(sdrf_file), output_folder, prefix, ontology_entries):
            logger.info("SDRF conversion complete")

    def _write_provenance(self, output_folder: Path, prefix: str, structures: list[str]) -> None:
        """Write provenance.parquet with MaxQuant + QPX conversion steps."""
        records = [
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
                "output_views": structures,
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
                "output_views": structures + [SAMPLE, RUN, ONTOLOGY],
            },
        ]
        super()._write_provenance(output_folder, prefix, records)

    def _convert_psms(self, msms_file, sdrf_file, output_path, spectral_data, ontology_entries, evidence_feature_ids=None):
        """Write PSMs and collect their ontology and source mappings."""
        with MaxQuantPsmAdapter(
            duckdb_memory=self._memory,
            duckdb_threads=self._cpus,
        ) as adapter:
            adapter.convert(
                msms_path=str(msms_file),
                output_path=str(output_path),
                chunksize=_BATCH_SIZE,
                spectral_data=spectral_data,
                sdrf_path=str(sdrf_file) if sdrf_file else None,
                evidence_feature_ids=evidence_feature_ids,
            )
            ontology_entries.extend(score_ontology_entries(adapter.get_discovered_scores(), view=PSM))
            self._resolved_mappings_by_view[PSM] = adapter.get_resolved_columns()

    def _convert_features(self, evidence_file, protein_groups_file, sdrf_file, output_path, link_evidence, loaded=None):
        """Write features and their pepmap.

        Returns the features' ontology entries, the evidence id -> feature_id map and
        whether a pepmap was written. *loaded*, when given, is called with the
        Experiment -> raw files mapping of the evidence as soon as it is loaded.
        """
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
                link_evidence=link_evidence,
                loaded=(lambda: loaded(adapter.experiment_runs())) if loaded else None,
            )
            entries = score_ontology_entries(adapter.get_discovered_scores(), view=FEATURE)
            self._resolved_mappings_by_view[FEATURE] = adapter.get_resolved_columns()
            wrote_pepmap = adapter.write_pepmap(str(output_path).replace(".feature.parquet", ".pepmap.parquet"))
            return entries, adapter.evidence_feature_ids, wrote_pepmap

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
        write_protein_view(str(protein_groups_file), str(output_path).replace(".pg.parquet", ".protein.parquet"))
        return entries, mappings

    def _convert_sites(self, sites_files, evidence_file, sdrf_file, output_path, experiment_runs=None) -> None:
        """Write the site view of the ``Sites.txt`` tables."""
        with (
            MaxQuantPgAdapter(duckdb_memory=self._memory, duckdb_threads=self._cpus) as adapter,
            SiteWriter(output_path) as writer,
        ):
            adapter.write_sites(sites_files, evidence_file, sdrf_file, writer, experiment_runs)

    def _write_conversion_metadata(self, output_folder, prefix, structures, project_accession, ontology_entries):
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
        self._write_provenance(output_folder, prefix, sorted(structures))
        self._write_dataset(
            output_folder,
            prefix,
            project_accession,
            software_name="MaxQuant",
            software_version=None,
        )
