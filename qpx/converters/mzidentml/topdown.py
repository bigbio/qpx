"""mzIdentML (1.2/1.3) top-down conversion — PrSMs and intact proteoforms.

An intact proteoform is written in mzIdentML as a ``Peptide`` whose
``PeptideSequence`` is the whole proteoform, with its modifications, and a
``PeptideEvidence`` that names the protein and the 1-based ``start``/``end``
(so ``start = 2`` with ``pre = M`` is initiator-Met excision). The
``SpectrumIdentificationItem`` is then the spectrum's measurement: charge,
measured and theoretical m/z.

That object model maps onto [prsm](../docs/spec/prsm.md) almost field for field.
This module reads it into ``prsm.parquet`` and aggregates the PrSMs of one
composition into ``proteoform_composition.parquet``. It does not write ``pg`` or
``pepmap``: a top-down experiment has no digest.

mzIdentML cannot carry everything a top-down result states, and the gaps are
filled the way the specification defines them:

* **No neutral mass.** mzIdentML has m/z and charge, so ``precursor_mass`` and
  ``proteoform_mass`` are derived as ``(m/z - proton) * charge``. The producer's
  own adjusted mass (after a label or the N-terminal form) has no field and stays
  null, and so does ``mass_error_ppm``, which the specification defines from it.
* **Substitutions.** ``PeptideSequence`` holds the unsubstituted sequence; a
  ``SubstitutionModification`` at a location is applied to it, so ``sequence`` is
  the residues the proteoform has, and the change is named in ``cv_params``. One
  without a location cannot be applied and is part of the composition instead.
* **No range localisation.** ``Modification@location`` is one residue; a
  modification without ``location`` is reported with ``residues`` (the residue
  types it may sit on) and no position. It is kept in ``modifications`` (the
  composition) and named in ``cv_params``; it is not placed in ``peptidoform``
  or ``mass_shifts``, because neither can state an unknown internal position.
* **No proteoform-level q-value or quantification.** A match-level q-value the
  producer reports fills ``qvalue``; ``proteoform_qvalue`` and ``intensity``
  stay null.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from qpx._version import __version__
from qpx.converters.base import BaseConverter
from qpx.converters.mzidentml.document import MzidDocument, is_true, scan_start_seconds, stream_results
from qpx.converters.mzidentml.psm_adapter import modification_identity_param
from qpx.converters.mzidentml.psm_records import _parse_native_id
from qpx.converters.mzidentml.scores import _extract_scores
from qpx.converters.mzml_spectra import MzmlPeaks
from qpx.converters.orchestrator import BaseOrchestrator, build_provenance_step, newly_written_views, view_inodes
from qpx.converters.ptm import AA_MASS, PROTON_MASS, build_proforma, canonical_mod_tag, unimod_mass
from qpx.converters.utils import canonical_accession
from qpx.core.constants import PROTEOFORM_COMPOSITION, PRSM
from qpx.core.cv_terms import CV_PSM_QVALUE_ACCESSIONS
from qpx.core.data import ProteoformCompositionSchema
from qpx.core.data.identity import derive_composite_id, derive_id
from qpx.core.files import run_file_stem
from qpx.writers import ProteoformCompositionWriter, PrsmWriter, RunWriter

logger = logging.getLogger(__name__)

# The proteoform's identity, as the proteoform_composition schema declares it: composition
# only, so the spectra of one proteoform share the id whatever each localises.
PROTEOFORM_COMPOSITE = ProteoformCompositionSchema.identity_composite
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
    residues: str | None = None


@dataclass
class _Substitution:
    """One ``SubstitutionModification``: a residue change, at a 1-based location when the producer gives one."""

    location: int | None
    original: str
    replacement: str
    mass_delta: float | None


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
    signature: str


@dataclass
class _EvidenceContext:
    """The protein and termini of a proteoform, from its representative evidence."""

    protein_accession: str
    protein_start: int
    protein_end: int
    prev_amino_acid: str | None
    next_amino_acid: str | None
    is_decoy: bool


@dataclass
class _Summary:
    """What the PrSMs of one proteoform establish, for its ``proteoform_composition`` row."""

    annotation: _Annotation
    context: _EvidenceContext
    psm_count: int = 0
    runs: set[str] = field(default_factory=set)
    proteoform_mass: float | None = None

    def add(self, record: dict) -> None:
        """Add one PrSM, the run it was measured in and, from the first PrSM that has it, the theoretical mass."""
        self.psm_count += 1
        self.runs.add(record["run_file_name"])
        if self.proteoform_mass is None:
            self.proteoform_mass = record["proteoform_mass"]


def _flank(value: str | None) -> str | None:
    """A flanking residue; mzIdentML's ``-`` (terminus) and ``?`` (unknown) are null in QPX."""
    value = (value or "").strip()
    return None if value in ("", "-", "?") else value


def _parse_evidence(root, ns: str, decoys: set[str], accessions: dict[str, str]) -> dict[str, _Evidence]:
    """Map PeptideEvidence id → the protein, span and flanking residues it names.

    *accessions* is the document's DBSequence map, which keeps or adds a decoy
    prefix on a decoy, so a decoy never shares a target's accession.
    """
    evidence: dict[str, _Evidence] = {}
    for element in root.iter(f"{{{ns}}}PeptideEvidence"):
        db_ref = element.get("dBSequence_ref", "")
        start, end = element.get("start"), element.get("end")
        evidence[element.get("id", "")] = _Evidence(
            accession=accessions.get(db_ref, db_ref),
            start=int(start) if start is not None else None,
            end=int(end) if end is not None else None,
            pre=_flank(element.get("pre")),
            post=_flank(element.get("post")),
            is_decoy=db_ref in decoys or is_true(element.get("isDecoy", "false")),
        )
    return evidence


def _substituted(sequence: str, substitutions: list[_Substitution]) -> str:
    """*sequence* with the residue of each located substitution replaced."""
    residues = list(sequence)
    for substitution in substitutions:
        if substitution.location is not None:
            residues[substitution.location - 1] = substitution.replacement
    return "".join(residues)


def _parse_substitutions(peptide, ns: str) -> list[_Substitution]:
    """The ``SubstitutionModification`` entries of a peptide."""
    return [
        _Substitution(
            location=int(element.get("location")) if element.get("location") is not None else None,
            original=element.get("originalResidue", ""),
            replacement=element.get("replacementResidue", ""),
            mass_delta=float(element.get("monoisotopicMassDelta")) if element.get("monoisotopicMassDelta") is not None else None,
        )
        for element in peptide.findall(f"{{{ns}}}SubstitutionModification")
    ]


def _parse_peptides(root, ns: str) -> dict[str, tuple[str, list[_Modification], list[_Substitution]]]:
    """Map Peptide id → (sequence, modifications, substitutions), keeping the localisation when there is one.

    The sequence has the located substitutions applied, so a modification sits on the residue the proteoform has.
    """
    peptides: dict[str, tuple[str, list[_Modification], list[_Substitution]]] = {}
    for peptide in root.iter(f"{{{ns}}}Peptide"):
        element = peptide.find(f"{{{ns}}}PeptideSequence")
        substitutions = _parse_substitutions(peptide, ns)
        sequence = _substituted((element.text or "") if element is not None else "", substitutions)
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
            tag = canonical_mod_tag(accession, name, mass, residue, terminus).split("|", 1)[0]
            if mass is None and tag.startswith("UNIMOD:"):
                mass = unimod_mass(int(tag.removeprefix("UNIMOD:")))
            modifications.append(
                _Modification(
                    location=located,
                    tag=tag,
                    name=name,
                    accession=accession,
                    mass=mass,
                    residues=modification.get("residues") or None,
                )
            )
        peptides[peptide.get("id", "")] = (sequence, modifications, substitutions)
    return peptides


def _parse_spectra_data(root, ns: str) -> dict[str, tuple[str, str]]:
    """Map SpectraData id → (run file stem, location), so its peaks can be found later."""
    return {
        data.get("id", ""): (run_file_stem(data.get("location", "")), data.get("location", ""))
        for data in root.iter(f"{{{ns}}}SpectraData")
    }


def _n_terminal_form(acetylated: bool, start: int | None, pre: str | None) -> str | None:
    """The chemistry of the proteoform N-terminus, as the form annotation."""
    if acetylated:
        if start in (None, 1):
            return "M_ACETYLATION"
        return "NME_ACETYLATION" if start == 2 else "N_ACETYLATION"
    if start == 2 or (start is None and pre == "M"):
        return "NME"
    return None


def _single_residue_shift(modification: _Modification, sequence: str) -> dict:
    """The ``mass_shift`` entry of a modification the producer localised to one residue."""
    position = modification.location
    return {
        "left_bp_pos": position,
        "right_bp_pos": position,
        "shift": modification.mass,
        "alterations": [
            {
                "left_bp_pos": position,
                "right_bp_pos": position,
                "alteration_type": "modification",
                "mass": modification.mass,
                "original_amino_acid": None,
                "modified_amino_acid": sequence[position - 1],
                "modification_name": modification.name,
                "modification_accession": modification.accession,
            }
        ],
    }


def _substitution_notes(substitutions: list[_Substitution]) -> tuple[list[str], list[dict], list[str]]:
    """The signature entries, cv_params and unknown-position ProForma tags of a proteoform's substitutions.

    A located substitution is already in the sequence, so it is only named. One
    without a location is not in the sequence: it enters the composition by its
    residue change, and the ProForma by its mass at an unknown position.
    """
    signature: list[str] = []
    cv_params: list[dict] = []
    unlocated_tags: list[str] = []
    for substitution in substitutions:
        change = f"{substitution.original}->{substitution.replacement}"
        if substitution.location is None:
            signature.append(change)
            cv_params.append({"cv_name": "mzid_unlocated_substitution", "cv_value": change})
            delta = substitution.mass_delta
            if delta is None and substitution.original in AA_MASS and substitution.replacement in AA_MASS:
                delta = AA_MASS[substitution.replacement] - AA_MASS[substitution.original]
            # A change to or from a residue of no known mass (X, B, Z) states no mass.
            if delta is not None:
                unlocated_tags.append(f"{delta:+.4f}")
        else:
            located = f"{substitution.original}{substitution.location}{substitution.replacement}"
            cv_params.append({"cv_name": "mzid_substitution", "cv_value": located})
    return signature, cv_params, unlocated_tags


def _annotation(
    sequence: str,
    modifications: list[_Modification],
    substitutions: list[_Substitution],
    start: int | None,
    pre: str | None,
) -> _Annotation:
    """Build the ProForma, composition, mass shifts and N-terminal form of one proteoform.

    The N-terminal form is derived from the chemistry the evidence states: the
    initiator Met is excised when the proteoform starts at residue 2 (or the start
    is unknown and the previous residue is Met), and an N-terminal acetylation
    makes that form acetylated. It is an annotation, not part of the identity.

    A modification without a position keeps only its residue-type set: ProForma
    states an unknown position as a ``[tag]?`` prefix, so it is not placed on a
    guessed residue and ``mass_shifts`` carries no range for it.
    """
    length = len(sequence)
    acetylated = any(modification.tag == _ACETYL_TAG and modification.location == 0 for modification in modifications)
    n_terminal_form = _n_terminal_form(acetylated, start, pre)
    form_is_acetylation = n_terminal_form is not None and "ACETYLATION" in n_terminal_form

    composition: list[dict] = []
    mass_shifts: list[dict] = []
    proforma_tags: list[tuple[int, str]] = []
    signature, cv_params, unlocated_tags = _substitution_notes(substitutions)
    for modification in modifications:
        if form_is_acetylation and modification.tag == _ACETYL_TAG and modification.location == 0:
            continue  # the N-terminal form writes it, once, as the ProForma prefix
        composition.append({"name": modification.name, "accession": modification.accession, "positions": []})
        if modification.location is None:
            unlocated_tags.append(modification.tag)
            signature.append(modification.tag)
            cv_params.append({"cv_name": "mzid_unlocated_modification", "cv_value": modification.tag})
            if modification.residues:
                cv_params.append({"cv_name": "mzid_unlocated_residues", "cv_value": modification.residues})
            continue
        position = modification.location
        proforma_tags.append((position if position <= length else length + 1, modification.tag))
        if 0 < position <= length:
            signature.append(modification.tag)
            # A modification whose mass neither the file nor Unimod gives states no shift.
            if modification.mass is not None:
                mass_shifts.append(_single_residue_shift(modification, sequence))
        else:
            signature.append(("N:" if position == 0 else "C:") + modification.tag)

    if form_is_acetylation:
        signature.append(f"N:{_ACETYL_TAG}")
        if not any(position == 0 and tag == _ACETYL_TAG for position, tag in proforma_tags):
            proforma_tags.append((0, _ACETYL_TAG))
    composition.sort(key=lambda entry: (entry["accession"] or "", entry["name"] or ""))
    proforma_tags.sort(key=lambda entry: (entry[0], entry[1]))
    unlocated_tags.sort()
    signature.sort()
    prefix = "".join(f"[{tag}]" for tag in unlocated_tags)
    prefix = f"{prefix}?" if prefix else ""
    return _Annotation(
        sequence=sequence,
        peptidoform=prefix + build_proforma(sequence, proforma_tags) if sequence else "",
        modifications=composition,
        mass_shifts=mass_shifts,
        n_terminal_form=n_terminal_form,
        unlocated=cv_params,
        signature=";".join(signature),
    )


def _proteoform_composition_id(
    annotation: _Annotation, protein_accession: str, start: int, end: int, grouped_runs: list[str], label: str | None
) -> int:
    """The opaque id of a proteoform composition, derived from its composition and quantification unit."""
    return derive_composite_id(
        {
            "protein_accession": protein_accession,
            "sequence": annotation.sequence,
            "protein_start": start,
            "protein_end": end,
            "modification_signature": annotation.signature,
            "grouped_runs": grouped_runs,
            "label": label,
        },
        PROTEOFORM_COMPOSITE,
    )


def _parse_result(result, ns: str) -> dict:
    """Read one SpectrumIdentificationResult: its spectrum reference (and scheme) and its SIIs."""
    scan, scheme = _parse_native_id(result.get("spectrumID", ""))
    return {
        "spectrum_id": result.get("spectrumID", ""),
        "spectra_data_ref": result.get("spectraData_ref", ""),
        "scan": scan,
        "scan_scheme": scheme,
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
        "rt": scan_start_seconds(result, ns),
    }


def _match_qvalue(cv_params: list[dict]) -> float | None:
    """The match (PrSM/PSM)-level q-value of an SII, from its recognized CV terms.

    Peptide-, protein-, proteoform- and isoform-level q-values are different
    claims and are not used; a PEP is not a q-value.
    """
    for cv in cv_params:
        if cv["accession"] not in CV_PSM_QVALUE_ACCESSIONS:
            continue
        try:
            return float(cv["value"])
        except (TypeError, ValueError):
            continue
    return None


def _representative(peptide_evidence: list[_Evidence]) -> _Evidence:
    """The evidence the scalar protein and termini come from.

    The lexicographically smallest target accession, so evidence order cannot
    change the proteoform's identity; a decoy only when every protein is one, as
    target and decoy together make a target.
    """
    targets = [entry for entry in peptide_evidence if not entry.is_decoy] or peptide_evidence
    return min(targets, key=lambda entry: (entry.accession, entry.start or 0))


def _span(evidence: _Evidence, length: int) -> tuple[int | None, int | None]:
    """The 1-based span the evidence states, a missing end taken from the other one and the sequence length."""
    start, end = evidence.start, evidence.end
    if start is None and end is not None:
        start = end - length + 1
    if end is None and start is not None:
        end = start + length - 1
    return start, end


def _prsm_record(
    sii: dict, result: dict, sequences: dict, evidence: dict[str, _Evidence], runs: dict[str, tuple[str, str]]
) -> dict | None:
    """A ``prsm`` row for one SII, or None when it names no peptide.

    All ``PeptideEvidence`` entries are kept: ``protein_accessions`` lists every
    protein, and the scalar protein/termini fields come from the representative
    evidence (see :func:`_representative`). The record carries its annotation and
    protein for the proteoform summary, as transient keys the writer does not write.
    """
    sequence, modifications, substitutions = sequences.get(sii["peptide_ref"], ("", [], []))
    if not sequence:
        return None
    peptide_evidence = [evidence[ref] for ref in sii["peptide_evidence_refs"] if ref in evidence]
    if not peptide_evidence:
        return None
    representative = _representative(peptide_evidence)
    start, end = _span(representative, len(sequence))
    annotation = _annotation(sequence, modifications, substitutions, start, representative.pre)
    charge = sii["charge"] or None
    observed = sii["exp_mz"] or None
    calculated = sii["calc_mz"]
    run_file_name = runs.get(result["spectra_data_ref"], ("unknown", ""))[0]
    # Both termini must be known for a composition to exist; one unknown end is
    # derived from the other and the sequence length (see _span).
    termini_determined = start is not None and end is not None
    proteoform_composition_id = (
        _proteoform_composition_id(annotation, representative.accession, start, end, [run_file_name], None)
        if termini_determined
        else None
    )
    precursor_mass = (observed - PROTON_MASS) * charge if observed and charge else None
    proteoform_mass = (calculated - PROTON_MASS) * charge if calculated and charge else None
    additional_scores = _extract_scores(sii["cv_params"])
    additional_scores.append({"score_name": "rank", "score_value": float(sii["rank"]), "higher_better": False})
    return {
        # The SII id is unique per spectrum, so two charge hypotheses of one
        # proteoform get distinct PrSM ids (the bottom-up converter does the same).
        "prsm_id": derive_id([run_file_name, sii["id"]]) if sii["id"] else None,
        "proteoform_composition_id": proteoform_composition_id,
        "run_file_name": run_file_name,
        "scan": result["scan"],
        "spectrum_id": None,
        "spectrum_number": None,
        "sequence": sequence,
        "peptidoform": annotation.peptidoform,
        "modifications": annotation.modifications or None,
        "modification_candidates": None,
        "proteoform_level": None,
        "modification_signature": annotation.signature,
        "charge": charge,
        "observed_mz": observed,
        "calculated_mz": calculated,
        "precursor_mass": precursor_mass,
        "precursor_mass_qscore": None,
        "precursor_snr": None,
        "adjusted_precursor_mass": None,
        "proteoform_mass": proteoform_mass,
        "proteoform_mass_source": "precursor" if precursor_mass is not None else None,
        "mass_error_ppm": None,
        "protein_accessions": sorted({entry.accession for entry in peptide_evidence}),
        "protein_start": start,
        "protein_end": end,
        "termini_determined": termini_determined,
        "prev_amino_acid": representative.pre,
        "next_amino_acid": representative.post,
        "n_terminal_form": annotation.n_terminal_form,
        "mass_shifts": annotation.mass_shifts or None,
        "variable_ptm_num": len(annotation.modifications),
        "unexpected_ptm_num": None,
        "qvalue": _match_qvalue(sii["cv_params"]),
        "proteoform_qvalue": None,
        "protein_qvalue": None,
        "e_value": None,
        "p_value": None,
        "pass_threshold": sii["pass_threshold"],
        "is_decoy": all(entry.is_decoy for entry in peptide_evidence),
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
        "_annotation": annotation,
        "_protein_accession": representative.accession,
    }


def _td_record(summary: _Summary) -> dict:
    """The ``proteoform_composition`` row of one proteoform.

    ``proteoform_composition_id`` is left null: the writer derives it from the composite, so
    its footer records a derived identity and ``--check-identity`` can verify it.
    """
    annotation = summary.annotation
    context = summary.context
    return {
        "proteoform_composition_id": None,
        "sequence": annotation.sequence,
        "peptidoform": annotation.peptidoform,
        "modifications": annotation.modifications or None,
        "modification_signature": annotation.signature,
        "protein_accession": context.protein_accession,
        "protein_start": context.protein_start,
        "protein_end": context.protein_end,
        "prev_amino_acid": context.prev_amino_acid,
        "next_amino_acid": context.next_amino_acid,
        "n_terminal_form": annotation.n_terminal_form,
        "mass_shifts": annotation.mass_shifts or None,
        "proteoform_mass": summary.proteoform_mass,
        "proteoform_qvalue": None,
        "psm_count": summary.psm_count,
        "is_decoy": context.is_decoy,
        "grouped_runs": sorted(summary.runs),
        "label": None,
        "intensity": None,
        "proteo_cluster_id": None,
        "prot_id": None,
        "additional_intensities": [],
        "additional_scores": [],
        "cv_params": list(annotation.unlocated),
    }


def looks_top_down(document: MzidDocument) -> bool:
    """Whether most PeptideEvidence spans most of its protein, the mark of a top-down file.

    Read before :meth:`MzidDocument.release_sequences`. A bottom-up peptide spans
    a few residues of a long protein; an intact proteoform spans most of the
    protein (the whole protein, or a processed chain of at least half of it).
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
        span = int(end) - int(start) + 1
        if span >= max(50, 0.5 * length):
            intact += 1
    return bool(spans) and intact * 2 > spans


class MzIdentMLTopDownConverter(BaseConverter, BaseOrchestrator):
    """Convert a top-down mzIdentML file to the QPX ``prsm`` and ``proteoform_composition`` views."""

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
        """Write ``prsm.parquet`` and ``proteoform_composition.parquet`` from *mzid_path*.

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
        earlier = view_inodes(output_folder, output_prefix)
        summaries, sections = self._write_prsms(
            mzid_path,
            output_folder,
            output_prefix,
            rank1_only=rank1_only,
            include_spectra=include_spectra,
            mzml_dir=mzml_dir,
        )
        self._write_proteoforms(summaries, output_folder, output_prefix)
        self._write_runs(output_folder, output_prefix, sections)
        written = newly_written_views(output_folder, output_prefix, earlier)

        software_name, software_version = (sections or {}).get("software", (None, None))
        provenance = [
            build_provenance_step(
                step_category="identification",
                step_name="top-down proteoform identification",
                tool_name=software_name or "mzidentml",
                tool_version=software_version or __version__,
                parameters=[{"key": "mzidentml_file", "value": str(mzid_path)}],
                output_views=[view for view in (PRSM, PROTEOFORM_COMPOSITION) if view in written],
                step_order=1,
            )
        ]
        self._write_provenance(output_folder, output_prefix, provenance)
        self._write_dataset(
            output_folder,
            output_prefix,
            project_accession,
            software_name=software_name or "mzidentml",
            software_version=software_version or __version__,
            provenance_records=provenance,
        )
        return output_folder

    def _write_prsms(
        self,
        mzid_path: str | Path,
        output_folder: Path,
        output_prefix: str,
        *,
        rank1_only: bool,
        include_spectra: bool,
        mzml_dir: str | Path | None,
    ) -> tuple[dict[int, _Summary], dict | None]:
        """Write ``prsm.parquet``; return the proteoform summaries and the file's sections."""
        document = MzidDocument()
        summaries: dict[int, _Summary] = {}
        path = output_folder / f"{output_prefix}.prsm.parquet"
        total = 0
        sections: dict | None = None
        peaks: MzmlPeaks | None = None
        schemes: set[str | None] = set()
        with PrsmWriter(path, creator="mzidentml") as writer:
            batch: list[dict] = []
            for result in stream_results(mzid_path, document):
                if sections is None:
                    self._warn_if_not_top_down(mzid_path, document)
                    sections = self._sections(document)
                    document.release_sequences()
                    if include_spectra:
                        peaks = MzmlPeaks(mzml_dir, locations=dict(sections["runs"].values()))
                parsed = _parse_result(result, document.ns)
                schemes.add(parsed["scan_scheme"])
                for sii in parsed["siis"]:
                    record = self._record(sii, parsed, sections, rank1_only, peaks)
                    if record is None:
                        continue
                    self._add_summary(summaries, record)
                    batch.append(record)
                    total += 1
                    if len(batch) >= _BATCH:
                        writer.write_batch(batch)
                        batch = []
            if batch:
                writer.write_batch(batch)
            if len(schemes) == 1 and None not in schemes:
                writer.set_scan_format(next(iter(schemes)))
            if peaks is not None:
                if peaks.attached:
                    writer.add_footer_metadata({b"spectrum_content": b"all_peaks"})
                peaks.clear()
        logger.info("Wrote %d PrSMs of %d proteoform(s) to %s", total, len(summaries), path)
        return summaries, sections

    @staticmethod
    def _warn_if_not_top_down(mzid_path: str | Path, document: MzidDocument) -> None:
        """Warn when a file passed as top-down does not look like one."""
        if not looks_top_down(document):
            logger.warning(
                "%s does not look top-down (few peptides span the protein); converting it as "
                "top-down anyway. Omit --top-down to convert a bottom-up file.",
                mzid_path,
            )

    @staticmethod
    def _record(sii: dict, parsed: dict, sections: dict, rank1_only: bool, peaks: MzmlPeaks | None) -> dict | None:
        """The prsm record of one SII, with its peaks when they are attached."""
        if rank1_only and sii["rank"] > 1:
            return None
        record = _prsm_record(sii, parsed, sections["sequences"], sections["evidence"], sections["runs"])
        if record is None:
            return None
        if peaks is not None and record["scan"]:
            scheme = parsed["scan_scheme"]
            # A multi-part native ID is looked up by all its components, never by one of them.
            scan = tuple(record["scan"]) if scheme == "nativeId" else record["scan"][0]
            record["mz_array"], record["intensity_array"] = peaks.arrays(record["run_file_name"], scan, scheme)
        return record

    @staticmethod
    def _add_summary(summaries: dict[int, _Summary], record: dict) -> None:
        """Add the record to its proteoform's summary, creating the summary once from the record's own annotation.

        A record whose termini are undetermined has no composition, so it links
        to no ``proteoform_composition`` row and is left out of the summaries.
        """
        if record["proteoform_composition_id"] is None:
            return
        summary = summaries.get(record["proteoform_composition_id"])
        if summary is None:
            summary = summaries[record["proteoform_composition_id"]] = _Summary(
                annotation=record["_annotation"],
                context=_EvidenceContext(
                    protein_accession=record["_protein_accession"],
                    protein_start=record["protein_start"],
                    protein_end=record["protein_end"],
                    prev_amino_acid=record["prev_amino_acid"],
                    next_amino_acid=record["next_amino_acid"],
                    is_decoy=record["is_decoy"],
                ),
            )
        summary.add(record)

    @staticmethod
    def _write_proteoforms(summaries: dict[int, _Summary], output_folder: Path, output_prefix: str) -> None:
        """Write ``proteoform_composition.parquet`` from the PrSM summaries."""
        path = output_folder / f"{output_prefix}.proteoform_composition.parquet"
        records = [_td_record(summary) for summary in summaries.values()]
        with ProteoformCompositionWriter(path, creator="mzidentml") as writer:
            for start in range(0, len(records), _BATCH):
                writer.write_batch(records[start : start + _BATCH])
        logger.info("Wrote %d proteoforms to %s", len(records), path)

    @staticmethod
    def _write_runs(output_folder: Path, output_prefix: str, sections: dict | None) -> None:
        """Write a minimal run view: the runs the SpectraData sections name, without sample channels."""
        runs = sorted({stem for stem, _ in (sections or {}).get("runs", {}).values() if stem and stem != "unknown"})
        if not runs:
            return
        path = output_folder / f"{output_prefix}.run.parquet"
        with RunWriter(path, creator="mzidentml") as writer:
            writer.write_batch([{"run_accession": run, "run_file_name": run, "samples": []} for run in runs])
        logger.info("Wrote %d runs to %s", len(runs), path)

    @staticmethod
    def _sections(document: MzidDocument) -> dict:
        """The sections before the first result, which the results refer to."""
        root, ns = document.root, document.ns
        accessions = {ref: canonical_accession(accession) for ref, accession in document.db_accessions.items()}
        software = next(
            (
                (element.get("name"), element.get("version"))
                for element in root.iter(f"{{{ns}}}AnalysisSoftware")
                if element.get("name")
            ),
            (None, None),
        )
        return {
            "sequences": _parse_peptides(root, ns),
            "evidence": _parse_evidence(root, ns, document.decoy_sequences, accessions),
            "runs": _parse_spectra_data(root, ns),
            "software": software,
        }
