from __future__ import annotations

import re
from typing import Optional

import pyarrow as pa
import pyarrow.compute as pc


def safe_float(val) -> Optional[float]:
    """Convert a value to float, returning None for missing/invalid values.

    Handles None, empty strings, the literal ``"null"``, NaN, and
    anything that cannot be cast to float.
    """
    # Compare strings only: comparing a numpy scalar with a string costs a caught numpy exception.
    if val is None or (isinstance(val, str) and val in ("", "null")):
        return None
    try:
        f = float(val)
        return f if f == f else None  # NaN check
    except (ValueError, TypeError):
        return None


# ------------------------------------------------------------------
# UniProt accession helpers
# ------------------------------------------------------------------


def uniprot_entry_name(entry: str) -> Optional[str]:
    """The entry name of a ``db|ACCESSION|NAME`` id, or None when it has none.

    A bare accession does not double as its own name: ``pg_names`` should be null
    rather than repeat ``pg_accessions``.
    """
    parts = str(entry).split("|")
    return parts[2] if len(parts) >= 3 and parts[2] else None


def is_contaminant_accession(accession) -> bool:
    """Recognize known contaminant accession markers, ignoring case.

    Preserve the legacy ``CONTAM`` substring rule. The quantms ``Cont_`` marker
    must start a bare accession or follow a leading UniProt ``sp|``/``tr|`` prefix,
    as in ``sp|Cont_Q7SIH1|A2MG_BOVIN``; unrelated ``CONT`` text is not a marker.
    """
    accession = str(accession).upper()
    return "CONTAM" in accession or accession.startswith(("CONT_", "SP|CONT_", "TR|CONT_"))


# The decoy affixes OpenMS recognises (DecoyHelper): a prefix with any underscores after it, or a suffix after one.
DECOY_AFFIXES = "decoy|dec|reversed|reverse|rev|__id_decoy|xxx|shuffled|shuffle|pseudo|random"
DECOY_PREFIX = re.compile(rf"^(?:{DECOY_AFFIXES})_*", re.IGNORECASE)
DECOY_SUFFIX = re.compile(rf"_(?:{DECOY_AFFIXES})$", re.IGNORECASE)
# The marker a search engine puts before or after the accession of a decoy (XXX_P12345, P12345-DECOY).
DECOY_MARKER = re.compile(rf"^(?:{DECOY_AFFIXES})_|[-_](?:{DECOY_AFFIXES})$", re.IGNORECASE)

_UNIPROT_ID = re.compile(r"^(?P<marker>[A-Za-z]+_{1,2})?(?:sp|tr)\|(?P<accession>[^|]+)(?:\|.*)?$")
# The decoy, contaminant or entrapment marker of a database; quantms writes ``Cont_`` and FragPipe ``contam_``,
# read in any case as is_contaminant_accession reads them.
_MARKER = re.compile(r"(?:DECOY_|decoy_|REV__?|rev_|XXX_)?(?:ENTRAP_|(?i:CONTAM_|CONT_))?")
# A UniProtKB accession, optionally an isoform, behind the marker of its database.
_UNIPROT_ACCESSION = re.compile(
    rf"^{_MARKER.pattern}"
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)


def canonical_accession(accession: str) -> str:
    """Return the accession of a UniProt ``db|ACCESSION|NAME`` id, keeping a decoy or contaminant marker.

    ``sp|P55011|S12A2_HUMAN`` -> ``P55011``; ``REV__sp|Q00402|NUM1_YEAST`` ->
    ``REV__Q00402``; ``XXX_sp|P04066|FUCO_HUMAN`` (MS-GF+ and andes decoys) -> ``XXX_P04066``;
    ``CONTAM_sp|CONTAM_P02768|ALBU_HUMAN`` -> ``CONTAM_P02768``.
    Any other id, including a ``sp|``/``tr|`` header whose accession is not a
    UniProtKB accession and a decoy marked by a suffix, as ``tr|A9ET61|A9ET61_SORC5_rev``,
    is returned unchanged. The marker stays so that a decoy
    never shares an accession with its target; ``is_decoy`` and ``contaminant``
    state the status.
    """
    match = _UNIPROT_ID.match(accession) if accession else None
    if match is None or DECOY_SUFFIX.search(accession):
        return accession
    marker, bare = match.group("marker") or "", match.group("accession")
    canonical = bare if bare.startswith(marker) else marker + bare
    return canonical if _UNIPROT_ACCESSION.match(canonical) else accession


def accession_key(identifier: str) -> str:
    """The accession a protein *identifier* is looked up by besides itself.

    Its canonical accession, which keeps a decoy or contaminant marker (``CONTAM_sp|P05787|K2C8_HUMAN`` ->
    ``CONTAM_P05787``), else the second field of a ``db|ID|...`` id with such a marker of its own
    (``contam_sp|CUSTOM1|NAME`` -> ``contam_CUSTOM1``, as FragPipe writes it), else the identifier.
    """
    canonical = canonical_accession(identifier)
    if canonical != identifier:
        return canonical
    parts = identifier.split("|")
    if len(parts) < 2 or not parts[1]:
        return identifier
    marker = _MARKER.match(identifier).group()
    return parts[1] if parts[1].startswith(marker) else marker + parts[1]


def protein_groups_of(groups) -> dict[str, set[frozenset[str]]]:
    """Each protein of the protein *groups* with the memberships of the groups that hold it, for :func:`group_unique`."""
    memberships: dict[str, set[frozenset[str]]] = {}
    for group in groups:
        membership = frozenset(group)
        for protein in membership:
            memberships.setdefault(protein, set()).add(membership)
    return memberships


def group_unique(mapped, members, groups_of) -> Optional[bool]:
    """Whether a peptide mapping to the proteins *mapped* is specific to its group *members* (feature.is_group_unique).

    It is when none of those proteins belongs to another group; *groups_of* gives the memberships of the
    dataset's groups that hold each protein, as :func:`protein_groups_of` does, so that groups sharing a
    protein stay apart. None when the peptide's proteins, its group or the groups are unknown.
    """
    if not mapped or not members or not groups_of:
        return None
    group = frozenset(members)
    return not any(groups_of.get(protein, set()) - {group} for protein in mapped)


def peptide_specificity(mapped, members, groups_of, known=()) -> tuple[Optional[bool], Optional[bool]]:
    """``(unique, is_group_unique)`` of a peptide mapping to the proteins *mapped* in its group *members*.

    Without the proteins it maps to, some may still be *known*, as Proteome Discoverer's master proteins of
    the groups the peptide is in. Then a group of several proteins, one whose protein another group holds, or
    several known proteins still make the peptide not unique, and a known protein of another group makes it
    not specific to its group; otherwise either is unknown. Both are unknown without a group.
    """
    if not members:
        return None, None
    if not mapped:
        shared = len(members) > 1 or len(set(known)) > 1 or group_unique(members, members, groups_of) is False
        return (False if shared else None), (False if group_unique(known, members, groups_of) is False else None)
    specific = group_unique(mapped, members, groups_of)
    return len(members) == 1 and len(set(mapped)) == 1 and specific is not False, specific


def mq_flag_to_bool(val) -> bool:
    """Convert MaxQuant '+' flag to boolean."""
    return str(val).strip() == "+"


def pg_accessions_array(pg_groups: pa.ChunkedArray, pg_acc_type: pa.ListType) -> pa.ListArray:
    """Split ``;``-separated protein groups into the ``pg_accessions`` list column.

    Each accession becomes a struct with null positions; an empty group becomes a
    null list. Built with Arrow kernels instead of one Python dict per accession.
    """
    groups = pg_groups.combine_chunks()
    blank = pc.call_function("equal", [groups, pa.scalar("", groups.type)])
    nonblank = pc.call_function("if_else", [blank, pa.scalar(None, groups.type), groups])
    split = pc.call_function("split_pattern", [nonblank], pc.SplitPatternOptions(";"))
    accessions = split.values
    struct_type = pg_acc_type.value_type
    structs = pa.StructArray.from_arrays(
        [accessions if field.name == "accession" else pa.nulls(len(accessions), field.type) for field in struct_type],
        fields=list(struct_type),
    )
    return pa.ListArray.from_arrays(split.offsets, structs, type=pg_acc_type, mask=split.is_null())


def mass_error_ppm(calculated_mz, observed_mz) -> float | None:
    """Relative precursor mass error in ppm, or ``None`` when it is not measurable.

    Both m/z values must be positive: a producer that writes 0.0 for a missing
    m/z would otherwise report roughly -1e6 ppm instead of "not measured". An
    exact match returns ``0.0``, a genuine result.
    """
    if calculated_mz is None or observed_mz is None:
        return None
    if calculated_mz <= 0 or observed_mz <= 0:
        return None
    return float((observed_mz - calculated_mz) / calculated_mz * 1e6)
