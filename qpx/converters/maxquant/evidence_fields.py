"""The evidence.txt columns loaded, the fields recording how MaxQuant identified a feature, and msms.txt peak annotations."""

import re
from typing import Optional

from qpx.converters.mappings import get_field_mappings
from qpx.converters.maxquant.constants import MQ_LABEL_LETTERS

# The evidence.txt columns the features read, besides the reporter intensities and site probabilities; a column read
# must be listed here, as the others are not loaded. The ratio columns of every pair of SILAC labels are kept, as the
# labels come from the ratio columns present (ratio_letters).
_EVIDENCE_COLUMNS = frozenset(
    (
        *(column for columns in get_field_mappings("maxquant", "feature").values() for column in columns),
        "Type",
        "id",
        "Experiment",
        "Proteins",
        "Peptide ID",
        "Protein group IDs",
        "Labeling State",
        "PIF",
        "CCS",
        "Match score",
        "Match q-value",
        "Match time difference",
        "Match m/z difference",
        "LFQ intensity",
        "MS/MS count",
        *(f"Intensity {letter}" for letter in MQ_LABEL_LETTERS),
        *(
            f"Ratio {letter}/{denominator}{suffix}"
            for letter in MQ_LABEL_LETTERS
            for denominator in MQ_LABEL_LETTERS
            for suffix in ("", " normalized")
        ),
    )
)
# The evidence.txt columns loaded: those listed, in any letter case, as DuckDB binds a column name the SQL reads
# (identified_states' "Labeling State", say) in any case; every reporter intensity column, as their number sizes the
# plex; and every site probability column.
LOADED_EVIDENCE_COLUMN = (
    "lower(c) IN (" + ", ".join(f"'{name.lower()}'" for name in sorted(_EVIDENCE_COLUMNS)) + ") "
    "OR starts_with(c, 'Reporter intensity') OR ends_with(c, ' Probabilities')"
)

# MaxQuant's ``Type`` column. A MULTI-MATCH-MSMS row was fragmented too, but its
# identification still came from another run.
_IDENTIFICATION_TYPES = {
    "MSMS": "direct",
    "MULTI-MSMS": "direct",
    "ISO-MSMS": "direct",
    "MULTI-SECPEP": "secondary",
    "MULTI-MATCH": "transferred",
    "MULTI-MATCH-MSMS": "transferred",
}


def identification_type(evidence_type: str) -> Optional[str]:
    """How MaxQuant identified a row of *evidence_type*, its upper-case ``Type``."""
    return _IDENTIFICATION_TYPES.get(evidence_type)


_FRAGMENT_CHARGE = re.compile(r"\((\d+)\+\)")


def peak_annotations(matches, peak_count: int) -> tuple[list[str], list[int]] | tuple[None, None]:
    """Ion types and charges parallel to the peaks from a ``Matches`` cell: ``y3;b4(2+);y5-H2O``.

    Without one token per peak the two cannot be aligned, so there are none.
    """
    tokens = str(matches).split(";") if matches else []
    if not tokens or len(tokens) != peak_count:
        return None, None
    charges = [(found := _FRAGMENT_CHARGE.search(token)) and int(found.group(1)) or 1 for token in tokens]
    return [_FRAGMENT_CHARGE.sub("", token) for token in tokens], charges
