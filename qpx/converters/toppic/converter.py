"""TopPIC converter — top-down PrSM and proteoform XML to QPX.

Writes two views:

* ``prsm.parquet`` — one row per proteoform-spectrum match (the ``*_prsm.xml``
  file, one ``prsm`` element per spectrum).
* ``proteoform_composition.parquet`` — one row per representative composition. Each
  TopPIC cluster uses the PrSM in the ``*_proteoform.xml`` file when supplied,
  or its lowest-e-value PrSM otherwise.

Every PrSM links to the id of its cluster's representative, derived from the
protein accession, sequence, termini and modification signature. A PrSM
without a cluster uses its own composition. Each PrSM keeps its annotation,
including its own localisation ranges in ``mass_shifts``.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from itertools import islice
from pathlib import Path

from qpx._version import __version__
from qpx.converters.base import BaseConverter
from qpx.converters.mzml_spectra import MzmlPeaks
from qpx.converters.orchestrator import BaseOrchestrator, build_provenance_step, newly_written_views, view_inodes
from qpx.converters.toppic.reader import ProteoformAnnotation, ToppicPrsm, iter_prsms, parse_prsm
from qpx.core.constants import PROTEOFORM_COMPOSITION, PRSM
from qpx.core.data import ProteoformCompositionSchema
from qpx.core.data.identity import derive_composite_id
from qpx.core.engine import set_command_resources
from qpx.core.memory import DUCKDB_FLOOR, active_limit, megabytes
from qpx.writers import ProteoformCompositionWriter, PrsmWriter, RunWriter

logger = logging.getLogger(__name__)

PROTEOFORM_COMPOSITE = ProteoformCompositionSchema.identity_composite

_BATCH = 10_000

# Peak RSS above the pandas-loaded baseline, with 256 MiB for DuckDB on two threads.
# Repeating the TopPIC test PrSM with unique PrSM, spectrum, cluster and protein IDs
# gave 288 and 712 MB at 38 and 137 MB of XML. Unmodified records gave 459 and
# 728 MB at 66 and 135 MB. Two 38 MB XMLs (PrSM and reference) gave 292 MB.
_XML_FIXED_BYTES_AT_FLOOR = 145_000_000
_XML_BYTES_PER_BYTE = 5.5


def _fit_to_limit(prsm_path: str | Path, proteoform_path: str | Path | None) -> None:
    """Reserve memory for the XML conversion before creating output."""
    limit = active_limit()
    if limit is None:
        return
    with limit.deferred():
        size = Path(prsm_path).stat().st_size
        if proteoform_path is not None:
            size += Path(proteoform_path).stat().st_size
        peak_at_floor = max(DUCKDB_FLOOR, _XML_FIXED_BYTES_AT_FLOOR + int(_XML_BYTES_PER_BYTE * size))
        limit.require(peak_at_floor)
        share = DUCKDB_FLOOR + limit.held() - peak_at_floor
        threads = limit.duckdb_threads(share)
        set_command_resources(f"{share}B", threads)
        logger.info("Under --max-memory %s, DuckDB gets %s on %d threads for TopPIC", limit.text, megabytes(share), threads)


def _proteoform_row(annotation: ProteoformAnnotation, run_file_name: str) -> dict:
    """The identity-bearing columns of a proteoform composition, shared by both views."""
    return {
        "protein_accession": annotation.protein_accession,
        "sequence": annotation.sequence,
        "protein_start": annotation.start,
        "protein_end": annotation.end,
        "modification_signature": annotation.signature,
        "grouped_runs": [run_file_name],
        "label": "LFQ",
    }


def proteoform_composition_id(annotation: ProteoformAnnotation, run_file_name: str) -> int:
    """The opaque id of a proteoform composition, derived from its composition and run (see the schema)."""
    return derive_composite_id(_proteoform_row(annotation, run_file_name), PROTEOFORM_COMPOSITE)


def _mass_error_ppm(prsm: ToppicPrsm) -> float | None:
    """``1e6 * (adjusted precursor mass - proteoform mass) / proteoform mass``, when both are known."""
    theoretical = prsm.proteoform.proteoform_mass
    observed = prsm.adjusted_precursor_mass
    if not theoretical or observed is None:
        return None
    return 1e6 * (observed - theoretical) / theoretical


def prsm_record(prsm: ToppicPrsm, pid: int) -> dict:
    """A ``prsm`` view row for one PrSM."""
    annotation = prsm.proteoform
    return {
        "prsm_id": prsm.prsm_id,
        "proteoform_composition_id": pid,
        "run_file_name": prsm.run_file_name,
        "scan": [prsm.scan],
        "spectrum_id": prsm.spectrum_id,
        "spectrum_number": prsm.spectrum_number,
        "sequence": annotation.sequence,
        "peptidoform": annotation.peptidoform,
        "modifications": annotation.modifications or None,
        "modification_candidates": None,
        "proteoform_level": None,
        "modification_signature": annotation.signature,
        "charge": None,
        "observed_mz": None,
        "calculated_mz": None,
        "precursor_mass": prsm.precursor_mass,
        "precursor_mass_qscore": None,
        "precursor_snr": None,
        "adjusted_precursor_mass": prsm.adjusted_precursor_mass,
        "proteoform_mass": annotation.proteoform_mass,
        "proteoform_mass_source": None,
        "mass_error_ppm": _mass_error_ppm(prsm),
        "protein_accessions": [annotation.protein_accession],
        "protein_start": annotation.start,
        "protein_end": annotation.end,
        "termini_determined": True,
        "prev_amino_acid": annotation.prev_amino_acid,
        "next_amino_acid": annotation.next_amino_acid,
        "n_terminal_form": annotation.n_terminal_form,
        "mass_shifts": annotation.mass_shifts or None,
        "variable_ptm_num": annotation.variable_ptm_num,
        "unexpected_ptm_num": annotation.unexpected_ptm_num,
        "qvalue": prsm.qvalue,
        "proteoform_qvalue": prsm.proteoform_qvalue,
        "protein_qvalue": prsm.protein_qvalue,
        "e_value": prsm.e_value,
        "p_value": prsm.p_value,
        "is_decoy": annotation.is_decoy,
        "rt": prsm.rt,
        "sample_feature_id": prsm.sample_feature_id,
        "intensity": prsm.intensity,
        "label": "LFQ",
        "proteo_cluster_id": annotation.proteo_cluster_id,
        "prot_id": annotation.prot_id,
        "additional_scores": prsm.additional_scores,
        "cv_params": [],
    }


# A cluster belongs to one run: the run is the quantification unit, and the
# composition id hashes it, so a cluster id that repeats across runs must not
# merge them into one id.
_ClusterKey = tuple[str, str, int]


def _cluster_key(prsm: ToppicPrsm) -> _ClusterKey:
    cluster_id = prsm.proteoform.proteo_cluster_id
    if cluster_id is not None:
        return ("cluster", prsm.run_file_name, cluster_id)
    return ("composition", prsm.run_file_name, proteoform_composition_id(prsm.proteoform, prsm.run_file_name))


@dataclass(slots=True)
class _Cluster:
    """The representative and the retained PrSMs of one TopPIC cluster."""

    representative: ToppicPrsm
    proteoform_composition_id: int
    psm_count: int = 0
    runs: set[str] = field(default_factory=set)
    features: dict[int, float] = field(default_factory=dict)
    proteoform_qvalue: float | None = None

    def add(self, prsm: ToppicPrsm) -> None:
        """Accumulate the retained PrSM and a measurement of its LC-MS feature."""
        self.psm_count += 1
        self.runs.add(prsm.run_file_name)
        if prsm.sample_feature_id is not None and prsm.intensity is not None:
            self.features.setdefault(prsm.sample_feature_id, prsm.intensity)
        self.proteoform_qvalue = _best(self.proteoform_qvalue, prsm.proteoform_qvalue)


@dataclass(slots=True)
class _ProteoformSummary:
    """One QPX composition, which may represent more than one TopPIC cluster."""

    representative: ToppicPrsm
    psm_count: int = 0
    runs: set[str] = field(default_factory=set)
    features: dict[int, float] = field(default_factory=dict)
    reported_intensity: float | None = None
    proteoform_qvalue: float | None = None

    def add(self, cluster: _Cluster, from_reference: bool) -> None:
        """Combine the retained evidence and quantification of another cluster of this composition."""
        representative = cluster.representative
        if _better_evalue(representative, self.representative):
            self.representative = representative
        self.psm_count += cluster.psm_count
        self.runs.update(cluster.runs or [representative.run_file_name])

        qvalue = representative.proteoform_qvalue if from_reference else None
        if qvalue is None:
            qvalue = cluster.proteoform_qvalue
        self.proteoform_qvalue = _best(self.proteoform_qvalue, qvalue)

        intensity = representative.proteoform.intensity if from_reference else None
        if intensity is not None:
            self.reported_intensity = (self.reported_intensity or 0.0) + intensity
        else:
            for feature, value in cluster.features.items():
                self.features.setdefault(feature, value)

    @property
    def intensity(self) -> float | None:
        """The reported totals and the distinct feature measurements used in their absence."""
        if self.features:
            return (self.reported_intensity or 0.0) + sum(self.features.values())
        return self.reported_intensity


def _best(current: float | None, candidate: float | None) -> float | None:
    """The better (lower) of two q-values; either may be missing."""
    if candidate is None:
        return current
    return candidate if current is None else min(current, candidate)


def _better_evalue(candidate: ToppicPrsm, current: ToppicPrsm) -> bool:
    return candidate.e_value is not None and (current.e_value is None or candidate.e_value < current.e_value)


def _passes_qvalue(qvalue: float | None, cutoff: float | None) -> bool:
    return cutoff is None or (qvalue is not None and qvalue <= cutoff)


def _read_clusters(
    path: str | Path, run_file_name: str | None, max_qvalue: float | None, from_reference: bool
) -> dict[_ClusterKey, _Cluster]:
    """Choose representatives in file order, taking the best e-value when a cluster repeats.

    Only PrSMs within *max_qvalue* represent a cluster: by the proteoform-level q-value of a
    proteoform file, and by the PrSM-level one of a PrSM file, the PrSMs the prsm view keeps.
    """
    clusters = {}
    for element in iter_prsms(path):
        prsm = parse_prsm(element, run_file_name)
        if not _passes_qvalue(prsm.proteoform_qvalue if from_reference else prsm.qvalue, max_qvalue):
            continue
        key = _cluster_key(prsm)
        current = clusters.get(key)
        if current is None or _better_evalue(prsm, current.representative):
            clusters[key] = _Cluster(prsm, proteoform_composition_id(prsm.proteoform, prsm.run_file_name))
    return clusters


def _summarize(clusters: dict[_ClusterKey, _Cluster], from_reference: bool) -> dict[int, _ProteoformSummary]:
    """Combine distinct TopPIC clusters that share a representative composition."""
    summaries = {}
    for cluster in clusters.values():
        if not cluster.psm_count and not from_reference:
            continue
        pid = cluster.proteoform_composition_id
        if pid not in summaries:
            summaries[pid] = _ProteoformSummary(cluster.representative)
        summaries[pid].add(cluster, from_reference)
    return summaries


class ToppicConverter(BaseConverter, BaseOrchestrator):
    """Convert TopPIC PrSM (and optionally proteoform) XML to QPX views."""

    def convert(
        self,
        prsm_path: str | Path,
        output_folder: str | Path,
        output_prefix: str = "toppic",
        *,
        proteoform_path: str | Path | None = None,
        run_file_name: str | None = None,
        max_qvalue: float | None = None,
        mzml_dir: str | Path | None = None,
        project_accession: str | None = None,
    ) -> Path:
        """Convert a TopPIC PrSM XML (and its proteoform XML) to a QPX dataset.

        Args:
            prsm_path: ``*_prsm.xml`` (or ``*_prsm_cutoff.xml``).
            output_folder: Dataset directory to write.
            output_prefix: Prefix of the QPX files.
            proteoform_path: ``*_proteoform.xml`` (or ``*_proteoform_cutoff.xml``);
                when omitted, the proteoform view is aggregated from the PrSMs.
            run_file_name: Run name for every row; the base name of ``file_name`` by default.
            max_qvalue: Keep PrSMs at or below this PrSM-level q-value. A supplied
                proteoform file uses the proteoform-level q-value for the same cutoff.
            mzml_dir: Directory of the run's mzML files for attaching peaks to
                PrSMs that come from a single scan.
            project_accession: PRIDE/ProteomeXchange accession for ``dataset.parquet``.
        """
        _fit_to_limit(prsm_path, proteoform_path)
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        earlier = view_inodes(output_folder, output_prefix)
        peaks = MzmlPeaks(mzml_dir) if mzml_dir is not None else None

        from_reference = proteoform_path is not None
        clusters = _read_clusters(proteoform_path or prsm_path, run_file_name, max_qvalue, from_reference)
        prsm_view = output_folder / f"{output_prefix}.prsm.parquet"
        tool_version = self._write_prsms(prsm_path, prsm_view, clusters, run_file_name, max_qvalue, peaks) or __version__
        if peaks is not None:
            peaks.clear()
        summaries = _summarize(clusters, from_reference)
        del clusters
        self._write_proteoforms(output_folder / f"{output_prefix}.proteoform_composition.parquet", summaries)
        self._write_runs(output_folder, output_prefix, summaries)
        written = newly_written_views(output_folder, output_prefix, earlier)

        provenance = [
            build_provenance_step(
                step_category="identification",
                step_name="top-down proteoform identification",
                tool_name="toppic",
                tool_version=tool_version,
                parameters=[
                    {"key": "prsm_file", "value": str(prsm_path)},
                    *([{"key": "proteoform_file", "value": str(proteoform_path)}] if proteoform_path is not None else []),
                ],
                output_views=[view for view in (PRSM, PROTEOFORM_COMPOSITION) if view in written],
                step_order=1,
            )
        ]
        self._write_provenance(output_folder, output_prefix, provenance)
        self._write_dataset(output_folder, output_prefix, project_accession, provenance_records=provenance)
        return output_folder

    @staticmethod
    def _write_runs(output_folder: Path, output_prefix: str, summaries: dict[int, "_ProteoformSummary"]) -> None:
        """Write a minimal run view covering every proteoform's grouped runs.

        A top-down converter has no SDRF; ``qpxc convert sdrf`` or ``pdc2qpx`` adds
        the sample channels. The run rows keep ``run_file_name`` resolvable by
        strict validation.
        """
        runs = sorted({run for summary in summaries.values() for run in summary.runs})
        if not runs:
            return
        path = output_folder / f"{output_prefix}.run.parquet"
        with RunWriter(path, creator="toppic") as writer:
            writer.write_batch([{"run_accession": run, "run_file_name": run, "samples": []} for run in runs])
        logger.info("Wrote %d runs to %s", len(runs), path)

    # ------------------------------------------------------------------
    # PrSM view
    # ------------------------------------------------------------------

    def _write_prsms(
        self,
        prsm_path: str | Path,
        path: Path,
        clusters: dict[_ClusterKey, _Cluster],
        run_file_name: str | None,
        max_qvalue: float | None,
        peaks: MzmlPeaks | None,
    ) -> str | None:
        """Write PrSMs linked to the retained clusters and collect their quantification."""
        tool_version = None
        total = 0
        by_composition = None
        with PrsmWriter(path, creator="toppic") as writer:
            batch: list[dict] = []
            for element in iter_prsms(prsm_path):
                prsm = parse_prsm(element, run_file_name)
                tool_version = tool_version or prsm.version
                if not _passes_qvalue(prsm.qvalue, max_qvalue):
                    continue
                key = _cluster_key(prsm)
                cluster = clusters.get(key)
                if cluster is None and key[0] == "composition":
                    if by_composition is None:
                        by_composition = {entry.proteoform_composition_id: entry for entry in clusters.values()}
                    cluster = by_composition.get(key[2])
                if cluster is None:
                    continue
                record = prsm_record(prsm, cluster.proteoform_composition_id)
                if peaks is not None and not prsm.combined_spectrum:
                    record["mz_array"], record["intensity_array"] = peaks.arrays(record["run_file_name"], prsm.scan)
                cluster.add(prsm)
                batch.append(record)
                total += 1
                if len(batch) >= _BATCH:
                    writer.write_batch(batch)
                    batch = []
            if batch:
                writer.write_batch(batch)
            if peaks is not None and peaks.attached:
                writer.add_footer_metadata({b"spectrum_content": b"all_peaks"})
        logger.info("Wrote %d PrSMs to %s", total, path)
        return tool_version

    # ------------------------------------------------------------------
    # Proteoform view
    # ------------------------------------------------------------------

    def _write_proteoforms(self, path: Path, summaries: dict[int, _ProteoformSummary]) -> None:
        """Write one ``proteoform_composition`` row per representative composition."""
        records = (self._proteoform_record(summary) for summary in summaries.values())
        with ProteoformCompositionWriter(path, creator="toppic") as writer:
            while batch := list(islice(records, _BATCH)):
                writer.write_batch(batch)
        logger.info("Wrote %d proteoforms to %s", len(summaries), path)

    @staticmethod
    def _proteoform_record(summary: _ProteoformSummary) -> dict:
        """A ``proteoform_composition`` row of the representative and its aggregated evidence.

        ``proteoform_composition_id`` is left null: the writer derives it from the composite, so
        its footer records a derived identity and ``--check-identity`` can verify it.
        """
        annotation = summary.representative.proteoform
        return {
            "proteoform_composition_id": None,
            "sequence": annotation.sequence,
            "peptidoform": annotation.peptidoform,
            "modifications": annotation.modifications or None,
            "modification_signature": annotation.signature,
            "protein_accession": annotation.protein_accession,
            "protein_start": annotation.start,
            "protein_end": annotation.end,
            "prev_amino_acid": annotation.prev_amino_acid,
            "next_amino_acid": annotation.next_amino_acid,
            "n_terminal_form": annotation.n_terminal_form,
            "mass_shifts": annotation.mass_shifts or None,
            "proteoform_mass": annotation.proteoform_mass,
            "proteoform_qvalue": summary.proteoform_qvalue,
            "psm_count": summary.psm_count or None,
            "is_decoy": annotation.is_decoy,
            "grouped_runs": sorted(summary.runs),
            "label": "LFQ",
            "intensity": summary.intensity,
            "proteo_cluster_id": annotation.proteo_cluster_id,
            "prot_id": annotation.prot_id,
            "additional_intensities": [],
            "additional_scores": [],
            "cv_params": [],
        }
