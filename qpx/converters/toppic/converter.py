"""TopPIC converter — top-down PrSM and proteoform XML to QPX.

Writes two views:

* ``prsm.parquet`` — one row per proteoform-spectrum match (the ``*_prsm.xml``
  file, one ``prsm`` element per spectrum).
* ``td_proteoform.parquet`` — one row per proteoform (the ``*_proteoform.xml``
  file, one ``prsm`` element per proteoform, the representative PrSM).

Both name a proteoform by the same ``proteoform_id``, derived from the
proteoform's composition (protein, termini, N-terminal form and modifications),
so a PrSM links to its proteoform without joining on the sequence. Localisation
ranges differ between the spectra of one proteoform and are evidence, not
identity: they are in ``mass_shifts``.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from qpx._version import __version__
from qpx.converters.base import BaseConverter
from qpx.converters.mzml_spectra import MzmlPeaks
from qpx.converters.orchestrator import BaseOrchestrator, build_provenance_step
from qpx.converters.toppic.reader import ProteoformAnnotation, ToppicPrsm, iter_prsms, parse_prsm
from qpx.core.data import TdProteoformSchema
from qpx.core.data.identity import derive_composite_id
from qpx.writers import PrsmWriter, RunWriter, TdProteoformWriter

logger = logging.getLogger(__name__)

# The proteoform's identity, as the td_proteoform schema declares it: composition
# only, so the spectra of one proteoform share the id whatever range each localises.
PROTEOFORM_COMPOSITE = TdProteoformSchema.identity_composite or (
    "protein_accession",
    "sequence",
    "protein_start",
    "protein_end",
    "n_terminal_form",
    "modifications",
    "label",
)

_BATCH = 10_000


def _proteoform_row(annotation: ProteoformAnnotation) -> dict:
    """The identity-bearing columns of a proteoform, shared by both views."""
    return {
        "protein_accession": annotation.protein_accession,
        "sequence": annotation.sequence,
        "protein_start": annotation.start,
        "protein_end": annotation.end,
        "modification_signature": annotation.signature,
    }


def proteoform_id(annotation: ProteoformAnnotation) -> int:
    """The opaque id of a proteoform, derived from its composition (see the schema)."""
    return derive_composite_id(_proteoform_row(annotation), PROTEOFORM_COMPOSITE)


def _mass_error_ppm(prsm: ToppicPrsm) -> float | None:
    """``1e6 * (adjusted precursor mass - proteoform mass) / proteoform mass``, when both are known."""
    theoretical = prsm.proteoform.proteoform_mass
    observed = prsm.adjusted_precursor_mass
    if not theoretical or observed is None:
        return None
    return 1e6 * (observed - theoretical) / theoretical


def prsm_record(prsm: ToppicPrsm, *, label: str | None = None) -> dict:
    """A ``prsm`` view row for one PrSM."""
    annotation = prsm.proteoform
    return {
        "prsm_id": prsm.prsm_id,
        "proteoform_id": proteoform_id(annotation),
        "run_file_name": prsm.run_file_name,
        "scan": [prsm.scan],
        "spectrum_id": prsm.spectrum_id,
        "spectrum_number": prsm.spectrum_number,
        "sequence": annotation.sequence,
        "peptidoform": annotation.peptidoform,
        "modifications": annotation.modifications or None,
        "modification_signature": annotation.signature,
        "charge": None,
        "observed_mz": None,
        "calculated_mz": None,
        "precursor_mass": prsm.precursor_mass,
        "adjusted_precursor_mass": prsm.adjusted_precursor_mass,
        "proteoform_mass": annotation.proteoform_mass,
        "mass_error_ppm": _mass_error_ppm(prsm),
        "protein_accessions": [annotation.protein_accession],
        "protein_start": annotation.start,
        "protein_end": annotation.end,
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
        "label": label,
        "proteo_cluster_id": annotation.proteo_cluster_id,
        "prot_id": annotation.prot_id,
        "additional_scores": prsm.additional_scores,
        "cv_params": [],
    }


@dataclass
class _ProteoformSummary:
    """What the PrSMs of one proteoform establish, for its ``td_proteoform`` row."""

    annotation: ProteoformAnnotation
    psm_count: int = 0
    runs: set[str] = field(default_factory=set)
    features: set[int] = field(default_factory=set)
    intensity: float = 0.0
    qvalue: float | None = None
    proteoform_qvalue: float | None = None

    def add(self, prsm: ToppicPrsm) -> None:
        """Add one PrSM: its run, its distinct feature and its q-values."""
        self.psm_count += 1
        self.runs.add(prsm.run_file_name)
        if prsm.sample_feature_id is not None and prsm.sample_feature_id not in self.features:
            self.features.add(prsm.sample_feature_id)
            self.intensity += prsm.intensity or 0.0
        self.qvalue = _best(self.qvalue, prsm.qvalue)
        self.proteoform_qvalue = _best(self.proteoform_qvalue, prsm.proteoform_qvalue)


def _best(current: float | None, candidate: float | None) -> float | None:
    """The better (lower) of two q-values; either may be missing."""
    if candidate is None:
        return current
    return candidate if current is None else min(current, candidate)


class ToppicConverter(BaseConverter, BaseOrchestrator):
    """Convert TopPIC PrSM (and optionally proteoform) XML to QPX views."""

    def __init__(self, *args, **kwargs):
        """Initialize the converter; ``_tool_version`` is filled from the first PrSM."""
        super().__init__(*args, **kwargs)
        self._tool_version: str | None = None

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
            max_qvalue: Keep PrSMs at or below this PrSM-level q-value (and proteoforms
                below the corresponding proteoform q-value); all rows by default.
            mzml_dir: Directory of the run's mzML files; when given, each PrSM gets the
                peaks of its scan in ``mz_array`` and ``intensity_array``.
            project_accession: PRIDE/ProteomeXchange accession for ``dataset.parquet``.
        """
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        summaries: dict[int, _ProteoformSummary] = {}
        peaks = MzmlPeaks(mzml_dir) if mzml_dir is not None else None

        # The proteoform file is the producer's cutoff result: it decides which
        # proteoforms the dataset reports, and the PrSMs of the others are left out
        # so that every prsm row resolves to a td_proteoform row.
        reference = (
            self._read_proteoform_reference(proteoform_path, run_file_name, max_qvalue) if proteoform_path is not None else None
        )
        self._write_prsms(
            prsm_path,
            output_folder,
            output_prefix,
            run_file_name,
            max_qvalue,
            summaries,
            allowed=set(reference) if reference is not None else None,
            peaks=peaks,
        )
        self._write_proteoforms(reference, output_folder, output_prefix, summaries)
        self._write_runs(output_folder, output_prefix, summaries)
        if peaks is not None:
            peaks.clear()

        tool_version = self._tool_version or __version__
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
                output_views=["prsm", "td_proteoform"],
                step_order=1,
            )
        ]
        self._write_provenance(output_folder, output_prefix, provenance)
        self._write_dataset(
            output_folder,
            output_prefix,
            project_accession,
            software_name="toppic",
            software_version=tool_version,
            provenance_records=provenance,
        )
        return output_folder

    @staticmethod
    def _write_runs(output_folder: Path, output_prefix: str, summaries: dict[int, "_ProteoformSummary"]) -> None:
        """Write a minimal run view: the runs the PrSMs name, with no sample channels.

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
        output_folder: Path,
        output_prefix: str,
        run_file_name: str | None,
        max_qvalue: float | None,
        summaries: dict[int, _ProteoformSummary],
        *,
        allowed: set[int] | None = None,
        peaks: MzmlPeaks | None = None,
    ) -> None:
        """Write ``prsm.parquet``, summarising each proteoform as it goes.

        *allowed* restricts the view to the proteoforms the proteoform file reports,
        and *peaks* attaches the peaks of each PrSM's scan.
        """
        path = output_folder / f"{output_prefix}.prsm.parquet"
        total = 0
        with PrsmWriter(path, creator="toppic") as writer:
            batch: list[dict] = []
            for element in iter_prsms(prsm_path):
                prsm = parse_prsm(element)
                if self._tool_version is None and prsm.version:
                    self._tool_version = prsm.version
                if run_file_name:
                    prsm.run_file_name = run_file_name
                if max_qvalue is not None and prsm.qvalue is not None and prsm.qvalue > max_qvalue:
                    continue
                record = prsm_record(prsm)
                if allowed is not None and record["proteoform_id"] not in allowed:
                    continue
                if peaks is not None:
                    record["mz_array"], record["intensity_array"] = peaks.arrays(record["run_file_name"], prsm.scan)
                summary = summaries.get(record["proteoform_id"])
                if summary is None:
                    summary = summaries[record["proteoform_id"]] = _ProteoformSummary(annotation=prsm.proteoform)
                summary.add(prsm)
                batch.append(record)
                total += 1
                if len(batch) >= _BATCH:
                    writer.write_batch(batch)
                    batch = []
            if batch:
                writer.write_batch(batch)
            if peaks is not None and peaks.attached:
                writer.add_footer_metadata({b"spectrum_content": b"all_peaks"})
        logger.info("Wrote %d PrSMs of %d proteoform(s) to %s", total, len(summaries), path)

    # ------------------------------------------------------------------
    # Proteoform view
    # ------------------------------------------------------------------

    def _read_proteoform_reference(
        self,
        proteoform_path: str | Path,
        run_file_name: str | None,
        max_qvalue: float | None,
    ) -> dict[int, dict]:
        """The proteoforms the proteoform XML reports, by id, with their annotation and quantity."""
        reference: dict[int, dict] = {}
        for element in iter_prsms(proteoform_path):
            prsm = parse_prsm(element)
            if run_file_name:
                prsm.run_file_name = run_file_name
            if max_qvalue is not None and prsm.proteoform_qvalue is not None and prsm.proteoform_qvalue > max_qvalue:
                continue
            pid = proteoform_id(prsm.proteoform)
            reference.setdefault(
                pid,
                {
                    "annotation": prsm.proteoform,
                    "intensity": prsm.intensity,
                    "proteoform_qvalue": prsm.proteoform_qvalue,
                    "run_file_name": prsm.run_file_name,
                },
            )
        return reference

    def _write_proteoforms(
        self,
        reference: dict[int, dict] | None,
        output_folder: Path,
        output_prefix: str,
        summaries: dict[int, _ProteoformSummary],
    ) -> None:
        """Write ``td_proteoform.parquet`` from the proteoform XML, or from the PrSMs."""
        path = output_folder / f"{output_prefix}.td_proteoform.parquet"
        if reference is not None:
            records = [
                self._proteoform_record(
                    pid,
                    summaries.get(pid),
                    annotation=entry["annotation"],
                    proteoform_qvalue=entry["proteoform_qvalue"],
                    run_file_name=entry["run_file_name"],
                )
                for pid, entry in reference.items()
            ]
        else:
            records = [self._proteoform_record(pid, summary) for pid, summary in summaries.items()]
        with TdProteoformWriter(path, creator="toppic") as writer:
            for start in range(0, len(records), _BATCH):
                writer.write_batch(records[start : start + _BATCH])
        logger.info("Wrote %d proteoforms to %s", len(records), path)

    @staticmethod
    def _proteoform_record(
        pid: int,
        summary: _ProteoformSummary | None,
        *,
        annotation: ProteoformAnnotation | None = None,
        proteoform_qvalue: float | None = None,
        run_file_name: str | None = None,
    ) -> dict:
        """A ``td_proteoform`` row, from the proteoform file or the PrSM summary.

        ``proteoform_id`` is left null: the writer derives it from the composite, so
        its footer records a derived identity and ``--check-identity`` can verify it.
        """
        annotation = annotation or (summary.annotation if summary is not None else None)
        if annotation is None:
            raise ValueError(f"proteoform {pid} has no annotation")
        return {
            "proteoform_id": None,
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
            "proteoform_qvalue": proteoform_qvalue
            if proteoform_qvalue is not None
            else (summary.proteoform_qvalue if summary is not None else None),
            "psm_count": summary.psm_count if summary is not None else None,
            "is_decoy": annotation.is_decoy,
            "grouped_runs": sorted(summary.runs)
            if summary is not None and summary.runs
            else ([run_file_name] if run_file_name else []),
            "label": None,
            "intensity": summary.intensity if summary is not None else None,
            "proteo_cluster_id": annotation.proteo_cluster_id,
            "prot_id": annotation.prot_id,
            "additional_intensities": [],
            "additional_scores": [],
            "cv_params": [],
        }
