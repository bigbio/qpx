"""Parse TopPIC result XML into the values the QPX views need (TopMG is untested).

TopPIC writes two XML files with the same ``prsm_list``/``prsm`` layout: the
PrSM file (one ``prsm`` element per spectrum) and the proteoform file (one per
proteoform, the representative PrSM). Both are read here, so a PrSM and its
proteoform are described the same way.

The proteoform is annotated twice: structurally, in ``proteoform/mass_shift_list``
(a mass shift over a residue range, with the alterations that explain it), and
as a display string in ``proteoform/proteo_match_seq``. The string is the older
``previous.proteoform.next`` form (``M.PKRK...K.``): the first and last dot
delimit the flanking residues, which are absent (``-``) at a protein terminus.
Only the structural annotation is used for modifications and mass shifts; the
string supplies the sequence and the flanking residues.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from defusedxml.ElementTree import iterparse

from qpx.converters.ptm import AA_MASS, WATER_MASS, build_proforma, unimod_mass
from qpx.converters.utils import canonical_accession

# Frame shifts are written with four decimals and an explicit sign (``+79.9663``).
_MASS_SHIFT = re.compile(r"[+-]\d+(?:\.\d+)?")
# Annotations nest (a shift's parentheses enclose the modifications it spans), so
# strip the innermost tag until none is left. The residues inside the parentheses
# are part of the sequence: the parentheses only mark the localisation range.
_TAG_GROUP = re.compile(r"\[[^\[\]]*\]")
# TopPIC marks decoy proteins with a prefix; ``canonical_accession`` keeps it.
_DECOY_PREFIX = re.compile(r"^(?:DECOY_|XXX_|REV_|REV__|DEC_|SHUFFLED_|RANDOM_)", re.IGNORECASE)


def _text(element, path: str) -> str | None:
    """The text of the first *path* child, or None when absent or empty."""
    child = element.find(path)
    if child is None or child.text is None:
        return None
    value = child.text.strip()
    return value or None


def _float(element, path: str) -> float | None:
    value = _text(element, path)
    if value is None:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _int(element, path: str) -> int | None:
    value = _float(element, path)
    return None if value is None else int(value)


def _first_text(element, *paths: str) -> str | None:
    """The text of the first path that has one (an element renamed between versions)."""
    for path in paths:
        value = _text(element, path)
        if value is not None:
            return value
    return None


def _first_float(element, *paths: str) -> float | None:
    for path in paths:
        value = _float(element, path)
        if value is not None:
            return value
    return None


def _first_int(element, *paths: str) -> int | None:
    for path in paths:
        value = _int(element, path)
        if value is not None:
            return value
    return None


def strip_annotations(text: str) -> str:
    """Remove every ``[...]`` annotation and the range parentheses, and the N-terminal hyphen.

    The residues inside ``(...)`` stay: Toppic brackets the span a modification is
    localised to, and those residues are part of the proteoform sequence.
    """
    previous = None
    while previous != text:
        previous = text
        text = _TAG_GROUP.sub("", text)
    return text.replace("(", "").replace(")", "").strip("-")


@dataclass
class ProteoformAnnotation:  # pylint: disable=too-many-instance-attributes
    """A TopPIC proteoform: protein, termini, sequence, modifications and mass shifts."""

    protein_accession: str
    start: int  # 1-based, inclusive
    end: int  # 1-based, inclusive
    sequence: str
    prev_amino_acid: str | None
    next_amino_acid: str | None
    n_terminal_form: str | None
    modifications: list[dict] = field(default_factory=list)
    mass_shifts: list[dict] = field(default_factory=list)
    # Canonical modification composition (mass-bearing tags, termini prefixed), the
    # part of the identity that is not the protein, termini or sequence.
    signature: str = ""
    # ProForma tags at 1-based residue positions, 0 (N-term) and len+1 (C-term).
    proforma_tags: list[tuple[int, str]] = field(default_factory=list)
    # Tags localised only to a range: QPX's canonical ProForma states an unknown
    # position as a ``[tag]?`` prefix, so they are not placed on a residue.
    unlocated_tags: list[str] = field(default_factory=list)
    proteoform_mass: float | None = None
    proteo_cluster_id: int | None = None
    prot_id: int | None = None
    variable_ptm_num: int | None = None
    unexpected_ptm_num: int | None = None

    @property
    def is_decoy(self) -> bool:
        """Whether the protein accession carries a decoy marker."""
        return bool(_DECOY_PREFIX.match(self.protein_accession))

    @property
    def peptidoform(self) -> str:
        """ProForma 2.x of the proteoform, canonical to QPX.

        A modification the spectrum localises only to a range is written as an
        unknown-position tag (``[tag]?SEQ``); the range itself is in
        ``mass_shifts``. A single-residue modification stays on its residue.
        """
        prefix = "".join(f"[{tag}]" for tag in self.unlocated_tags)
        prefix = f"{prefix}?" if prefix else ""
        return prefix + build_proforma(self.sequence, self.proforma_tags)


def _flank(value: str | None) -> str | None:
    """A flanking residue; ``-`` (terminus) and ``?`` (unknown) are null in QPX."""
    value = (value or "").strip()
    return None if value in ("", "-", "?") else value


def _flanking(match_seq: str | None) -> tuple[str | None, str | None, str | None]:
    """The previous residue, the proteoform sequence and the next residue.

    The string is the older ``previous.proteoform.next`` form. The dots that
    separate them are at bracket depth zero; a dot inside a mass shift
    (``[-116.0905]``) is not a boundary.
    """
    if not match_seq:
        return None, None, None
    dots: list[int] = []
    depth = 0
    for index, character in enumerate(match_seq):
        if character in "([":
            depth += 1
        elif character in ")]":
            depth = max(0, depth - 1)
        elif character == "." and depth == 0:
            dots.append(index)
    if not dots:
        return None, strip_annotations(match_seq), None
    if len(dots) == 1:
        index = dots[0]
        return _flank(match_seq[:index]), strip_annotations(match_seq[index + 1 :]), None
    first, last = dots[0], dots[-1]
    return _flank(match_seq[:first]), strip_annotations(match_seq[first + 1 : last]), _flank(match_seq[last + 1 :])


def _modification_tags(alteration) -> tuple[dict, float | None]:
    """The QPX modification of one alteration, and its mass (None when the producer reports none)."""
    residue = alteration.find("mod/mod_residue")
    ptm = residue.find("ptm") if residue is not None else None
    name = _text(ptm, "abbreviation") if ptm is not None else None
    unimod = _int(ptm, "unimod") if ptm is not None else None
    mass = _float(alteration, "mass")
    accession = f"UNIMOD:{unimod}" if unimod is not None and unimod > 0 else None
    return {"name": name or (accession or "unknown"), "accession": accession}, mass


def _alteration_tag(alteration: dict) -> str:
    """The ProForma tag body of one parsed alteration (no brackets), from its accession, mass or name."""
    if alteration["modification_accession"]:
        return alteration["modification_accession"]
    if alteration["mass"]:
        return f"{alteration['mass']:+.4f}"
    return alteration["modification_name"]


def _tag_mass(tag: str) -> float | None:
    """The monoisotopic mass of a canonical tag (``UNIMOD:n`` or a signed mass), or None when unknown."""
    if tag.startswith("UNIMOD:"):
        try:
            return unimod_mass(int(tag.split(":", 1)[1]))
        except (ValueError, IndexError):
            return None
    if _MASS_SHIFT.fullmatch(tag):
        return float(tag)
    return None


def _theoretical_mass(sequence: str, tags: list[str]) -> float | None:
    """Monoisotopic mass of the proteoform, or None when a residue or tag has no known mass."""
    mass = WATER_MASS
    for residue in sequence:
        residue_mass = AA_MASS.get(residue)
        if residue_mass is None:
            return None
        mass += residue_mass
    for tag in tags:
        tag_mass = _tag_mass(tag)
        if tag_mass is None:
            return None
        mass += tag_mass
    return mass


def _parse_mass_shifts(
    proteoform, form: str | None, sequence: str
) -> tuple[list[dict], list[dict], str, list[tuple[int, str]], list[str], list[str]]:
    """The mass shifts, composition, signature, ProForma tags, unknown tags and mass tags.

    A modification at the protein N-terminus (TopPIC's ``Protein variable`` over
    positions 0-1) is the N-terminal form when the form already carries it; it is
    otherwise a terminal tag. A modification over a range is kept in ``mass_shifts``
    and written as an unknown-position ProForma tag, so two range-localised shifts
    never land on one residue and produce an impossible molecule.
    """
    mass_shifts: list[dict] = []
    composition: list[dict] = []
    signature: list[str] = []
    proforma_tags: list[tuple[int, str]] = []
    unlocated: list[str] = []
    mass_tags: list[str] = []
    length = len(sequence)
    form_is_acetylation = bool(form and "ACETYLATION" in form.upper())

    for shift in proteoform.findall("mass_shift_list/mass_shift"):
        alterations = []
        for alteration in shift.findall("alteration_list/alteration"):
            modification, mass = _modification_tags(alteration)
            left = _int(alteration, "left_bp_pos") or 0
            right = _int(alteration, "right_bp_pos") or 0
            raw_type = _text(alteration, "alter_type/name") or ""
            alteration_type = raw_type.strip().lower().replace(" ", "_")
            tag = _alteration_tag(
                {"modification_accession": modification["accession"], "mass": mass, "modification_name": modification["name"]}
            )
            is_n_terminal = left == 0 and right == 1 and alteration_type.startswith("protein")
            is_form_acetylation = is_n_terminal and tag == "UNIMOD:1" and form_is_acetylation
            if is_form_acetylation:
                continue  # the N-terminal form writes it, once, as the ProForma prefix
            alterations.append(
                {
                    "left_bp_pos": left + 1,
                    "right_bp_pos": right,
                    "alteration_type": alteration_type,
                    "mass": mass if mass is not None else 0.0,
                    "original_amino_acid": _text(alteration, "mod/ori_residue/amino_acid/name"),
                    "modified_amino_acid": _text(alteration, "mod/mod_residue/amino_acid/name"),
                    "modification_name": modification["name"],
                    "modification_accession": modification["accession"],
                }
            )
            composition.append({"name": modification["name"], "accession": modification["accession"], "positions": []})
            if is_n_terminal:
                signature.append(f"N:{tag}")
                proforma_tags.append((0, tag))
            elif left >= length:
                signature.append(f"C:{tag}")
                proforma_tags.append((length + 1, tag))
            else:
                signature.append(tag)
                if right - left == 1:
                    proforma_tags.append((left + 1, tag))
                else:
                    unlocated.append(tag)
            mass_tags.append(tag)
        if alterations:
            mass_shifts.append(
                {
                    "left_bp_pos": (_int(shift, "left_bp_pos") or 0) + 1,
                    "right_bp_pos": _int(shift, "right_bp_pos") or 0,
                    "shift": _float(shift, "shift") or 0.0,
                    "alterations": alterations,
                }
            )

    if form_is_acetylation:
        signature.append("N:UNIMOD:1")
        mass_tags.append("UNIMOD:1")
        if not any(position == 0 and tag == "UNIMOD:1" for position, tag in proforma_tags):
            proforma_tags.append((0, "UNIMOD:1"))

    composition.sort(key=lambda entry: (entry["accession"] or "", entry["name"] or ""))
    proforma_tags.sort(key=lambda entry: (entry[0], entry[1]))
    unlocated.sort()
    signature.sort()
    return mass_shifts, composition, ";".join(signature), proforma_tags, unlocated, mass_tags


def _accession(seq_name: str) -> str:
    """The bare accession of a TopPIC FASTA name, keeping a decoy marker.

    TopPIC prefixes decoys with ``XXX_``; ``canonical_accession`` does not know
    that marker, so it is stripped, the UniProt id inside is canonicalized and the
    marker is put back (``XXX_sp|P02313|...`` -> ``XXX_P02313``).
    """
    accession = canonical_accession(seq_name)
    if accession == seq_name and seq_name[:4].upper() in ("XXX_SP", "XXX_TR"):
        return "XXX_" + canonical_accession(seq_name[4:])
    return accession


def parse_proteoform(element) -> ProteoformAnnotation:
    """Read one ``proteoform`` element into an annotation."""
    seq_name = _text(element, "fasta_seq/seq_name") or ""
    start = _int(element, "start_pos")
    end = _int(element, "end_pos")
    if start is None or end is None:
        raise ValueError(f"TopPIC proteoform of {seq_name!r} has no start_pos/end_pos")
    previous, sequence, following = _flanking(_text(element, "proteo_match_seq"))
    # Newer TopPIC writes the proteoform sequence on its own; the match string is only for the flanks.
    sequence = _text(element, "proteo_db_seq") or sequence
    if sequence is None:
        raise ValueError(f"TopPIC proteoform of {seq_name!r} has no sequence")
    expected = end - start + 1
    if len(sequence) != expected:
        raise ValueError(f"TopPIC proteoform of {seq_name!r} spans {expected} residue(s) but its sequence has {len(sequence)}")
    n_terminal_form = _text(element, "prot_mod/name")
    form = None if n_terminal_form in (None, "NONE") else n_terminal_form
    mass_shifts, composition, signature, proforma_tags, unlocated, mass_tags = _parse_mass_shifts(element, form, sequence)
    return ProteoformAnnotation(
        protein_accession=_accession(seq_name),
        start=start + 1,
        end=end + 1,
        sequence=sequence,
        prev_amino_acid=previous,
        next_amino_acid=following,
        n_terminal_form=form,
        modifications=composition,
        mass_shifts=mass_shifts,
        signature=signature,
        proforma_tags=proforma_tags,
        unlocated_tags=unlocated,
        proteoform_mass=_float(element, "proteoform_mass") or _theoretical_mass(sequence, mass_tags),
        proteo_cluster_id=_int(element, "proteo_cluster_id"),
        prot_id=_int(element, "prot_id"),
        variable_ptm_num=_int(element, "variable_ptm_num"),
        unexpected_ptm_num=_int(element, "unexpected_ptm_num"),
    )


@dataclass
class ToppicPrsm:  # pylint: disable=too-many-instance-attributes
    """One ``prsm`` element: a spectrum matched to a proteoform."""

    prsm_id: int
    spectrum_id: int | None
    scan: int
    spectrum_number: int | None
    run_file_name: str
    precursor_mass: float | None
    adjusted_precursor_mass: float | None
    qvalue: float | None
    proteoform_qvalue: float | None
    protein_qvalue: float | None
    additional_scores: list[dict]
    rt: float | None
    sample_feature_id: int | None
    intensity: float | None
    e_value: float | None
    p_value: float | None
    proteoform: ProteoformAnnotation
    tool: str | None = None
    version: str | None = None


def _score(name: str, value: float | None, *, higher_better: bool | None = None) -> dict | None:
    if value is None:
        return None
    return {"score_name": name, "score_value": value, "higher_better": higher_better}


def _additional_scores(element) -> list[dict]:
    """The scores QPX has no column for, in a stable order."""
    candidates = [
        _score("frac_feature_score", _first_float(element, "frac_feature_score", "fraction_feature_score"), higher_better=True),
        _score("match_peak_num", _int(element, "match_peak_num"), higher_better=True),
        _score("match_fragment_num", _int(element, "match_fragment_num"), higher_better=True),
        _score("norm_match_fragment_num", _int(element, "norm_match_fragment_num"), higher_better=True),
        _score("match_exp_frag_num", _int(element, "match_exp_frag_num"), higher_better=True),
        _score("match_theo_frag_num", _int(element, "match_theo_frag_num"), higher_better=True),
        _score("norm_match_theo_frag_num", _int(element, "norm_match_theo_frag_num"), higher_better=True),
        _score("one_protein_probability", _float(element, "extreme_value/one_protein_probability"), higher_better=False),
        _score("test_number", _float(element, "extreme_value/test_number")),
        _score("adjust_factor", _float(element, "extreme_value/adjust_factor")),
        _score("rescore", _float(element, "rescore"), higher_better=True),
    ]
    return [score for score in candidates if score is not None]


def run_name(file_name: str | None, override: str | None = None) -> str:
    """The run a PrSM names: the override, else the spectrum file's stem without TopPIC's ``_ms2`` suffix.

    TopPIC names the file after the deconvoluted spectra (``sample_ms2.msalign``);
    the run an SDRF names is the acquisition file (``sample.raw``), so the suffix
    and extension are dropped.
    """
    if override:
        return override
    if not file_name:
        raise ValueError("TopPIC PrSM has no file_name and no --run-file-name was given")
    stem = Path(file_name.replace("\\", "/")).stem
    return stem.removesuffix("_ms2")


def parse_prsm(element) -> ToppicPrsm:
    """Read one ``prsm`` element."""
    proteoform = element.find("proteoform")
    if proteoform is None:
        raise ValueError(f"prsm {_text(element, 'prsm_id')} has no proteoform")
    scan = _int(element, "spectrum_scan")
    prsm_id = _int(element, "prsm_id")
    if scan is None or prsm_id is None:
        raise ValueError("TopPIC prsm has no prsm_id or spectrum_scan")
    return ToppicPrsm(
        prsm_id=prsm_id,
        spectrum_id=_int(element, "spectrum_id"),
        scan=scan,
        spectrum_number=_int(element, "spectrum_number"),
        run_file_name=run_name(_text(element, "file_name")),
        precursor_mass=_first_float(element, "ori_prec_mass", "precursor_mass"),
        adjusted_precursor_mass=_float(element, "adjusted_prec_mass"),
        qvalue=_float(element, "fdr"),
        proteoform_qvalue=_float(element, "proteoform_fdr"),
        protein_qvalue=_float(element, "protein_fdr"),
        additional_scores=_additional_scores(element),
        rt=_first_float(element, "fraction_feature_time_apex", "frac_feature_apex_time", "rt"),
        sample_feature_id=_first_int(element, "sample_feature_id", "frac_feature_id"),
        intensity=_first_float(element, "sample_feature_inte", "frac_feature_inte"),
        e_value=_float(element, "extreme_value/e_value"),
        p_value=_float(element, "extreme_value/p_value"),
        proteoform=parse_proteoform(proteoform),
        tool=_text(element, "tool"),
        version=_text(element, "version"),
    )


def iter_prsms(path: str | Path):
    """Yield each ``prsm`` element of a TopPIC result XML, in file order.

    The elements are cleared as the file is read, so memory follows one PrSM rather
    than the whole file.
    """
    for _event, element in iterparse(str(path), events=("end",)):
        if element.tag != "prsm":
            continue
        yield element
        element.clear()
