"""mzIdentML (1.2/1.3) top-down conversion — PrSMs and intact proteoforms.

An intact proteoform is written in mzIdentML as a ``Peptide`` whose
``PeptideSequence`` is the whole proteoform, with its modifications, and a
``PeptideEvidence`` that names the protein and the 1-based ``start``/``end``
(so ``start = 2`` with ``pre = M`` is initiator-Met excision). The
``SpectrumIdentificationItem`` is then the spectrum's measurement: charge,
measured and theoretical m/z.

That object model maps onto [prsm](../docs/spec/prsm.md) almost field for field.
This module reads it into ``prsm.parquet`` and aggregates the PrSMs of one
composition into ``td_proteoform.parquet``. It does not write ``pg`` or
``pepmap``: a top-down experiment has no digest.

mzIdentML cannot carry everything a top-down result states, and the gaps are
filled the way the specification defines them:

* **No neutral mass.** mzIdentML has m/z and charge, so ``precursor_mass`` and
  ``proteoform_mass`` are derived as ``(m/z - proton) * charge``. The producer's
  own adjusted mass (after a label or the N-terminal form) has no field and stays
  null.
* **No range localisation.** ``Modification@location`` is one residue; a
  modification without ``location`` is reported with ``residues`` (the residue
  types it may sit on) and no position. It is kept in ``modifications`` (the
  composition) and named in ``cv_params``; it is not placed in ``peptidoform``
  or ``mass_shifts``, because neither can state an unknown internal position.
* **No proteoform-level q-value or quantification.** A PrSM's q-value, when the
  producer reports one, is in ``additional_scores``; ``proteoform_qvalue`` and
  ``intensity`` stay null.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from qpx._version import __version__
from qpx.converters.base import BaseConverter
from qpx.converters.mzidentml.document import MzidDocument, is_true, stream_results
from qpx.converters.mzidentml.psm_adapter import modification_identity_param
from qpx.converters.mzidentml.psm_records import _parse_native_id
from qpx.converters.mzidentml.scores import _extract_scores
from qpx.converters.mzml_spectra import MzmlPeaks
from qpx.converters.orchestrator import BaseOrchestrator, build_provenance_step
from qpx.converters.ptm import PROTON_MASS, build_proforma, canonical_mod_tag
from qpx.converters.utils import canonical_accession
from qpx.core.cv_terms import CV_SCAN_START_TIME
from qpx.core.data import TdProteoformSchema
from qpx.core.data.identity import derive_composite_id
from qpx.core.files import run_file_stem
from qpx.writers import PrsmWriter, TdProteoformWriter

logger = logging.getLogger(__name__)

# The proteoform's identity, as the td_proteoform schema declares it: composition
# only, so the spectra of one proteoform share the id whatever each localises.
PROTEOFORM_COMPOSITE = TdProteoformSchema.identity_composite or (
    "protein_accession",
    "sequence",
    "protein_start",
    "protein_end",
    "n_terminal_form",
    "modifications",
    "label",
)
# N-terminal acetylation is the N-terminal form, not a modification of a residue.
_ACETYL_TAG = "UNIMOD:1"
_BATCH = 10_000


@dataclass
class _Modification:
    """One ``Modification`` of a peptide, with its position when the producer localised it."""

    location: int | None
    tag: str
    name: str
    accession: str | None
    mass: float | None


@dataclass
class _Evidence:
    """One ``PeptideEvidence``: the protein and the 1-based span of the proteoform in it."""

    accession: str
    start: int | None
    end: int | None
    pre: str | None
    post: str | None
    is_decoy: bool


@dataclass
class _Annotation:
    """A proteoform's composition and localisation, as the two views write them."""

    sequence: str
    peptidoform: str
    modifications: list[dict]
    mass_shifts: list[dict]
    n_terminal_form: str | None
    unlocated: list[dict]


@dataclass
class _Summary:
    """What the PrSMs of one proteoform establish, for its ``td_proteoform`` row."""

    annotation: _Annotation
    protein_accession: str
    protein_start: int
    protein_end: int
    prev_amino_acid: str | None
    next_amino_acid: str | None
    is_decoy: bool
    psm_count: int = 0
    runs: set[str] = field(default_factory=set)

    def add(self, record: dict) -> None:
        self.psm_count += 1
        self.runs.add(record["run_file_name"])


def _parse_evidence(root, ns: str, decoys: set[str]) -> dict[str, _Evidence]:
    """Map PeptideEvidence id → the protein, span and flanking residues it names."""
    accessions = {
        sequence.get("id"): canonical_accession(sequence.get("accession", sequence.get("id", "")))
        for sequence in root.iter(f"{{{ns}}}DBSequence")
    }
    evidence: dict[str, _Evidence] = {}
    for element in root.iter(f"{{{ns}}}PeptideEvidence"):
        db_ref = element.get("dBSequence_ref", "")
        start, end = element.get("start"), element.get("end")
        evidence[element.get("id", "")] = _Evidence(
            accession=accessions.get(db_ref, db_ref),
            start=int(start) if start is not None else None,
            end=int(end) if end is not None else None,
            pre=element.get("pre"),
            post=element.get("post"),
            is_decoy=db_ref in decoys or is_true(element.get("isDecoy", "false")),
        )
    return evidence


def _parse_peptides(root, ns: str) -> dict[str, tuple[str, list[_Modification]]]:
    """Map Peptide id → (sequence, modifications), keeping the localisation when there is one."""
    peptides: dict[str, tuple[str, list[_Modification]]] = {}
    for peptide in root.iter(f"{{{ns}}}Peptide"):
        element = peptide.find(f"{{{ns}}}PeptideSequence")
        sequence = (element.text or "") if element is not None else ""
        modifications = []
        for modification in peptide.findall(f"{{{ns}}}Modification"):
            identity = modification_identity_param(modification, ns)
            name = identity.get("name", "") if identity is not None else ""
            accession = identity.get("accession") if identity is not None else None
            mass_text = modification.get("monoisotopicMassDelta")
            mass = float(mass_text) if mass_text else None
            location = modification.get("location")
            located = int(location) if location is not None else None
            residue = sequence[located - 1] if located is not None and 0 < located <= len(sequence) else None
            terminus = "N" if located == 0 else "C" if located is not None and located > len(sequence) else None
            # canonical_mod_tag needs the residue mass context only to choose an
            # accession; a top-down modification is written by its Unimod id.
            tag = canonical_mod_tag(accession, name, mass, residue, terminus)
            modifications.append(
                _Modification(location=located, tag=tag.split("|", 1)[0], name=name, accession=accession, mass=mass)
            )
        peptides[peptide.get("id", "")] = (sequence, modifications)
    return peptides


def _parse_spectra_data(root, ns: str) -> dict[str, tuple[str, str]]:
    """Map SpectraData id → (run file stem, location), so its peaks can be found later."""
    return {
        data.get("id", ""): (run_file_stem(data.get("location", "")), data.get("location", ""))
        for data in root.iter(f"{{{ns}}}SpectraData")
    }


def _annotation(sequence: str, modifications: list[_Modification], start: int | None, pre: str | None) -> _Annotation:
    """Build the ProForma, composition, mass shifts and N-terminal form of one proteoform.

    A modification without a position is in the composition and the ``cv_params``
    only: ProForma can state an unknown position only at the N-terminus, and
    ``mass_shifts`` needs a range, so neither can carry an internal ambiguity.
    """
    acetylated = any(modification.tag == _ACETYL_TAG and modification.location == 0 for modification in modifications)
    if acetylated and start == 1:
        n_terminal_form = "M_ACETYLATION"
    elif acetylated and start == 2:
        n_terminal_form = "NME_ACETYLATION"
    elif start == 2 and pre:
        n_terminal_form = "NME"
    else:
        n_terminal_form = None

    located: list[tuple[int, str]] = []
    composition: list[dict] = []
    mass_shifts: list[dict] = []
    unlocated: list[dict] = []
    for modification in modifications:
        is_form = n_terminal_form is not None and modification.tag == _ACETYL_TAG and modification.location == 0
        if not is_form:
            composition.append({"name": modification.name, "accession": modification.accession, "positions": []})
        if modification.location is None:
            unlocated.append({"cv_name": "mzid_unlocated_modification", "cv_value": modification.tag})
            continue
        located.append((modification.location, modification.tag))
        if 1 <= modification.location <= len(sequence):
            mass_shifts.append(
                {
                    "left_bp_pos": modification.location,
                    "right_bp_pos": modification.location,
                    "shift": modification.mass or 0.0,
                    "alterations": [
                        {
                            "left_bp_pos": modification.location,
                            "right_bp_pos": modification.location,
                            "alteration_type": "modification",
                            "mass": modification.mass or 0.0,
                            "original_amino_acid": None,
                            "modified_amino_acid": sequence[modification.location - 1],
                            "modification_name": modification.name,
                            "modification_accession": modification.accession,
                        }
                    ],
                }
            )
    located.sort(key=lambda entry: entry[0])
    composition.sort(key=lambda entry: (entry["accession"] or "", entry["name"] or ""))
    return _Annotation(
        sequence=sequence,
        peptidoform=build_proforma(sequence, located) if sequence else "",
        modifications=composition,
        mass_shifts=mass_shifts,
        n_terminal_form=n_terminal_form,
        unlocated=unlocated,
    )


def _proteoform_id(annotation: _Annotation, protein_accession: str, start: int, end: int) -> int:
    """The opaque id of a proteoform, derived from its composition (see the schema)."""
    return derive_composite_id(
        {
            "protein_accession": protein_accession,
            "sequence": annotation.sequence,
            "protein_start": start,
            "protein_end": end,
            "n_terminal_form": annotation.n_terminal_form,
            "modifications": annotation.modifications,
            "label": None,
        },
        PROTEOFORM_COMPOSITE,
    )


def _parse_result(result, ns: str) -> dict:
    """Read one SpectrumIdentificationResult: its spectrum references and its SIIs."""
    return {
        "spectrum_id": result.get("spectrumID", ""),
        "spectra_data_ref": result.get("spectraData_ref", ""),
        "siis": [
            {
                "id": sii.get("id", ""),
                "charge": int(sii.get("chargeState", "0")),
                "exp_mz": float(sii.get("experimentalMassToCharge", "0")),
                "calc_mz": float(sii.get("calculatedMassToCharge")) if sii.get("calculatedMassToCharge") else None,
                "rank": int(sii.get("rank", "1")),
                "pass_threshold": is_true(sii.get("passThreshold", "false")),
                "peptide_ref": sii.get("peptide_ref", ""),
                "cv_params": [
                    {"accession": cv.get("accession", ""), "name": cv.get("name", ""), "value": cv.get("value", "")}
                    for cv in sii.findall(f"{{{ns}}}cvParam")
                ],
                "peptide_evidence_refs": [
                    ref.get("peptideEvidence_ref", "") for ref in sii.findall(f"{{{ns}}}PeptideEvidenceRef")
                ],
            }
            for sii in result.findall(f"{{{ns}}}SpectrumIdentificationItem")
        ],
        "rt": _spectrum_rt(result, ns),
    }


def _spectrum_rt(result, ns: str) -> float | None:
    """Scan start time in seconds from the result cvParams (minutes are converted)."""
    for cv in result.findall(f"{{{ns}}}cvParam"):
        if cv.get("accession") != CV_SCAN_START_TIME:
            continue
        try:
            value = float(cv.get("value", ""))
        except (TypeError, ValueError):
            return None
        return value * 60.0 if "minute" in cv.get("unitName", "").lower() else value
    return None


def _prsm_record(
    sii: dict, result: dict, sequences: dict, evidence: dict[str, _Evidence], runs: dict[str, tuple[str, str]]
) -> dict | None:
    """A ``prsm`` row for one SII, or None when it names no peptide."""
    sequence, modifications = sequences.get(sii["peptide_ref"], ("", []))
    if not sequence:
        return None
    peptide_evidence = [evidence[ref] for ref in sii["peptide_evidence_refs"] if ref in evidence]
    if not peptide_evidence:
        return None
    first = peptide_evidence[0]
    annotation = _annotation(sequence, modifications, first.start, first.pre)
    start = first.start if first.start is not None else 1
    end = first.end if first.end is not None else len(sequence)
    proteoform_id = _proteoform_id(annotation, first.accession, start, end)
    charge = sii["charge"] or None
    observed = sii["exp_mz"] or None
    calculated = sii["calc_mz"]
    precursor_mass = (observed - PROTON_MASS) * charge if observed and charge else None
    proteoform_mass = (calculated - PROTON_MASS) * charge if calculated and charge else None
    mass_error_ppm = 1e6 * (observed - calculated) / calculated if observed and calculated else None
    additional_scores = _extract_scores(sii["cv_params"])
    additional_scores.append({"score_name": "rank", "score_value": float(sii["rank"]), "higher_better": False})
    return {
        "prsm_id": None,
        "proteoform_id": proteoform_id,
        "run_file_name": runs.get(result["spectra_data_ref"], ("unknown", ""))[0],
        "scan": _parse_native_id(result["spectrum_id"])[0],
        "spectrum_id": None,
        "spectrum_number": None,
        "sequence": sequence,
        "peptidoform": annotation.peptidoform,
        "modifications": annotation.modifications,
        "charge": charge,
        "observed_mz": observed,
        "calculated_mz": calculated,
        "precursor_mass": precursor_mass,
        "adjusted_precursor_mass": None,
        "proteoform_mass": proteoform_mass,
        "mass_error_ppm": mass_error_ppm,
        "protein_accessions": [first.accession],
        "protein_start": start,
        "protein_end": end,
        "prev_amino_acid": first.pre,
        "next_amino_acid": first.post,
        "n_terminal_form": annotation.n_terminal_form,
        "mass_shifts": annotation.mass_shifts,
        "variable_ptm_num": len(annotation.modifications),
        "unexpected_ptm_num": None,
        "qvalue": None,
        "proteoform_qvalue": None,
        "protein_qvalue": None,
        "e_value": None,
        "p_value": None,
        "pass_threshold": sii["pass_threshold"],
        "is_decoy": first.is_decoy,
        "rt": result["rt"],
        "sample_feature_id": None,
        "intensity": None,
        "label": None,
        "proteo_cluster_id": None,
        "prot_id": None,
        "additional_scores": additional_scores,
        "cv_params": [
            {"cv_name": "mzidentml_spectrum_identification_item_id", "cv_value": sii["id"]},
            *annotation.unlocated,
        ],
    }


def _td_record(proteoform_id: int, summary: _Summary) -> dict:
    """The ``td_proteoform`` row of one proteoform."""
    annotation = summary.annotation
    return {
        "proteoform_id": proteoform_id,
        "sequence": annotation.sequence,
        "peptidoform": annotation.peptidoform,
        "modifications": annotation.modifications,
        "protein_accession": summary.protein_accession,
        "protein_start": summary.protein_start,
        "protein_end": summary.protein_end,
        "prev_amino_acid": summary.prev_amino_acid,
        "next_amino_acid": summary.next_amino_acid,
        "n_terminal_form": annotation.n_terminal_form,
        "mass_shifts": annotation.mass_shifts,
        "proteoform_mass": None,
        "proteoform_qvalue": None,
        "psm_count": summary.psm_count,
        "is_decoy": summary.is_decoy,
        "grouped_runs": sorted(summary.runs),
        "label": None,
        "intensity": None,
        "proteo_cluster_id": None,
        "prot_id": None,
        "additional_intensities": [],
        "additional_scores": [],
        "cv_params": [],
    }


def looks_top_down(document: MzidDocument) -> bool:
    """Whether most PeptideEvidence spans most of its protein, the mark of a top-down file.

    Read before :meth:`MzidDocument.release_sequences`. A bottom-up peptide spans
    a few residues of a long protein; an intact proteoform spans the protein
    (starting at residue 1 or 2, for the excised initiator Met, and ending at the
    protein's last residue).
    """
    root, ns = document.root, document.ns
    if root is None:
        return False
    lengths = {
        sequence.get("id"): int(sequence.get("length"))
        for sequence in root.iter(f"{{{ns}}}DBSequence")
        if sequence.get("length", "").isdigit()
    }
    intact = 0
    spans = 0
    for element in root.iter(f"{{{ns}}}PeptideEvidence"):
        start, end = element.get("start"), element.get("end")
        length = lengths.get(element.get("dBSequence_ref", ""))
        if start is None or end is None or not length:
            continue
        spans += 1
        if int(end) - int(start) + 1 >= 0.8 * length:
            intact += 1
    return bool(spans) and intact * 2 > spans


class MzIdentMLTopDownConverter(BaseConverter, BaseOrchestrator):
    """Convert a top-down mzIdentML file to the QPX ``prsm`` and ``td_proteoform`` views."""

    def convert(
        self,
        mzid_path: str | Path,
        output_folder: str | Path,
        output_prefix: str = "mzidentml",
        *,
        rank1_only: bool = False,
        include_spectra: bool = False,
        mzml_dir: str | Path | None = None,
        project_accession: str | None = None,
    ) -> Path:
        """Write ``prsm.parquet`` and ``td_proteoform.parquet`` from *mzid_path*.

        Args:
            mzid_path: Top-down mzIdentML 1.2/1.3 file (optionally gzipped).
            output_folder: Dataset directory.
            output_prefix: Prefix of the QPX files.
            rank1_only: Keep only the first-ranked SII of each spectrum.
            include_spectra: Attach the peaks of each spectrum as ``mz_array`` and
                ``intensity_array``, read from the mzML its ``SpectraData@location`` names.
            mzml_dir: Directory holding the mzML files, when the locations are not
                readable as they are.
            project_accession: PRIDE/ProteomeXchange accession for ``dataset.parquet``.
        """
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)
        document = MzidDocument()
        summaries: dict[int, _Summary] = {}
        path = output_folder / f"{output_prefix}.prsm.parquet"
        total = 0
        sections: dict | None = None
        peaks: MzmlPeaks | None = None
        with PrsmWriter(path, creator="mzidentml") as writer:
            batch: list[dict] = []
            for result in stream_results(mzid_path, document):
                if sections is None:
                    if not looks_top_down(document):
                        logger.warning(
                            "%s does not look top-down (few peptides span the protein); converting it as "
                            "top-down anyway. Omit --top-down to convert a bottom-up file.",
                            mzid_path,
                        )
                    sections = self._sections(document)
                    document.release_sequences()
                    if include_spectra:
                        peaks = MzmlPeaks(mzml_dir, locations={stem: location for stem, location in sections["runs"].values()})
                parsed = _parse_result(result, document.ns)
                for sii in parsed["siis"]:
                    if rank1_only and sii["rank"] > 1:
                        continue
                    record = _prsm_record(sii, parsed, sections["sequences"], sections["evidence"], sections["runs"])
                    if record is None:
                        continue
                    if peaks is not None and record["scan"]:
                        record["mz_array"], record["intensity_array"] = peaks.arrays(record["run_file_name"], record["scan"][0])
                    summary = summaries.get(record["proteoform_id"])
                    if summary is None:
                        evidence = sections["evidence"][sii["peptide_evidence_refs"][0]]
                        summary = summaries[record["proteoform_id"]] = _Summary(
                            annotation=_annotation(
                                record["sequence"],
                                sections["sequences"][sii["peptide_ref"]][1],
                                evidence.start,
                                evidence.pre,
                            ),
                            protein_accession=record["protein_accessions"][0],
                            protein_start=record["protein_start"],
                            protein_end=record["protein_end"],
                            prev_amino_acid=record["prev_amino_acid"],
                            next_amino_acid=record["next_amino_acid"],
                            is_decoy=record["is_decoy"],
                        )
                    summary.add(record)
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

        td_path = output_folder / f"{output_prefix}.td_proteoform.parquet"
        records = [_td_record(proteoform_id, summary) for proteoform_id, summary in summaries.items()]
        with TdProteoformWriter(td_path, creator="mzidentml") as writer:
            for start in range(0, len(records), _BATCH):
                writer.write_batch(records[start : start + _BATCH])
        logger.info("Wrote %d proteoforms to %s", len(records), td_path)

        provenance = [
            build_provenance_step(
                step_category="identification",
                step_name="top-down proteoform identification",
                tool_name="mzidentml",
                tool_version=__version__,
                parameters=[{"key": "mzidentml_file", "value": str(mzid_path)}],
                output_views=["prsm", "td_proteoform"],
                step_order=1,
            )
        ]
        self._write_provenance(output_folder, output_prefix, provenance)
        self._write_dataset(
            output_folder,
            output_prefix,
            project_accession,
            software_name="mzidentml",
            software_version=__version__,
            provenance_records=provenance,
        )
        return output_folder

    @staticmethod
    def _sections(document: MzidDocument) -> dict:
        """The sections before the first result, which the results refer to."""
        root, ns = document.root, document.ns
        return {
            "sequences": _parse_peptides(root, ns),
            "evidence": _parse_evidence(root, ns, document.decoy_sequences),
            "runs": _parse_spectra_data(root, ns),
        }
