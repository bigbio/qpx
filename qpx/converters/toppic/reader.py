"""Parse TopPIC and TopMG result XML into the values the QPX views need.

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
class ProteoformAnnotation:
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
    proteoform_mass: float | None = None
    proteo_cluster_id: int | None = None
    prot_id: int | None = None
    variable_ptm_num: int | None = None
    unexpected_ptm_num: int | None = None

    @property
    def is_decoy(self) -> bool:
        return bool(_DECOY_PREFIX.match(self.protein_accession))

    @property
    def peptidoform(self) -> str:
        """ProForma 2.x of the proteoform, canonical to QPX: ``[UNIMOD:<id>]`` tags and mass shifts.

        A modification the spectrum localises to a range is placed on the first
        residue of the range: QPX's canonical ProForma is residue-tagged, and the
        range is in ``mass_shifts``.
        """
        tags: dict[int, list[str]] = {}
        for shift in self.mass_shifts:
            for alteration in shift["alterations"]:
                tags.setdefault(alteration["left_bp_pos"], []).append(_alteration_tag(alteration))
        residues = []
        for index, residue in enumerate(self.sequence, start=1):
            residues.append(residue)
            residues.extend(tags.get(index, ()))
        prefix = ""
        if self.n_terminal_form and ("ACETYLATION" in self.n_terminal_form.upper()):
            prefix = "[UNIMOD:1]-"
        return prefix + "".join(residues)


def _flanking(match_seq: str | None) -> tuple[str | None, str | None, str | None]:
    """The previous residue, the proteoform sequence and the next residue of a ``previous.proteoform.next`` string."""
    if not match_seq:
        return None, None, None
    if "." not in match_seq:
        return None, strip_annotations(match_seq), None
    head, rest = match_seq.split(".", 1)
    body, _, tail = rest.rpartition(".")
    return (head or None), strip_annotations(body), (tail or None)


def _modification_tags(alteration) -> tuple[dict, float | None]:
    """The QPX modification of one alteration, and its mass (None when the producer reports none)."""
    residue = alteration.find("mod/mod_residue")
    ptm = residue.find("ptm") if residue is not None else None
    name = _text(ptm, "abbreviation") if ptm is not None else None
    unimod = _int(ptm, "unimod") if ptm is not None else None
    mass = _float(alteration, "mass")
    accession = f"UNIMOD:{unimod}" if unimod is not None and unimod >= 0 else None
    return {"name": name or (accession or "unknown"), "accession": accession}, mass


def _alteration_tag(alteration: dict) -> str:
    """The ProForma tag of one parsed alteration, from its accession, mass or name."""
    if alteration["modification_accession"]:
        return f"[{alteration['modification_accession']}]"
    if alteration["mass"]:
        return f"[{alteration['mass']:+.4f}]"
    return f"[{alteration['modification_name']}]"


def _parse_mass_shifts(proteoform) -> tuple[list[dict], list[dict]]:
    """The ``mass_shifts`` and modification composition of a proteoform element."""
    mass_shifts: list[dict] = []
    composition: list[dict] = []
    for shift in proteoform.findall("mass_shift_list/mass_shift"):
        left = _int(shift, "left_bp_pos")
        right = _int(shift, "right_bp_pos")
        alterations = []
        for alteration in shift.findall("alteration_list/alteration"):
            modification, mass = _modification_tags(alteration)
            alterations.append(
                {
                    "left_bp_pos": (_int(alteration, "left_bp_pos") or 0) + 1,
                    "right_bp_pos": _int(alteration, "right_bp_pos") or 0,
                    "alteration_type": _text(alteration, "alter_type/name"),
                    "mass": mass if mass is not None else 0.0,
                    "original_amino_acid": _text(alteration, "mod/ori_residue/amino_acid/name"),
                    "modified_amino_acid": _text(alteration, "mod/mod_residue/amino_acid/name"),
                    "modification_name": modification["name"],
                    "modification_accession": modification["accession"],
                }
            )
            composition.append(
                {
                    "name": modification["name"],
                    "accession": modification["accession"],
                    "positions": [],
                }
            )
        mass_shifts.append(
            {
                "left_bp_pos": (left or 0) + 1,
                "right_bp_pos": right or 0,
                "shift": _float(shift, "shift") or 0.0,
                "alterations": alterations,
            }
        )
    composition.sort(key=lambda entry: (entry["accession"] or "", entry["name"] or ""))
    return mass_shifts, composition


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
    mass_shifts, composition = _parse_mass_shifts(element)
    n_terminal_form = _text(element, "prot_mod/name")
    return ProteoformAnnotation(
        protein_accession=canonical_accession(seq_name),
        start=start + 1,
        end=end + 1,
        sequence=sequence,
        prev_amino_acid=previous,
        next_amino_acid=following,
        n_terminal_form=None if n_terminal_form in (None, "NONE") else n_terminal_form,
        modifications=composition,
        mass_shifts=mass_shifts,
        proteoform_mass=_float(element, "proteoform_mass"),
        proteo_cluster_id=_int(element, "proteo_cluster_id"),
        prot_id=_int(element, "prot_id"),
        variable_ptm_num=_int(element, "variable_ptm_num"),
        unexpected_ptm_num=_int(element, "unexpected_ptm_num"),
    )


@dataclass
class ToppicPrsm:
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
    """The run a PrSM names: the override, else the base name of the spectrum file."""
    if override:
        return override
    if not file_name:
        raise ValueError("TopPIC PrSM has no file_name and no --run-file-name was given")
    return Path(file_name.replace("\\", "/")).name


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
