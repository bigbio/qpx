"""Row repairs of ``qpxc migrate`` that apply to the files of one producer."""

from __future__ import annotations

from collections.abc import Callable
from functools import partial

import numpy as np

from qpx.converters.ptm import _add_nterm_dash, from_proforma
from qpx.core.scan import scan_from_native_id
from qpx.core.scores import normalize_score_name
from qpx.version import parse_spec_version

# The cv_params entries in which DIA-NN and Spectronaut files kept the indexed retention time before its column.
_IRT_PARAMS = ("irt", "empirical_irt")
# The MSNet psm columns that scripts/convert_msnet.py renames, in files it did not convert.
_RAW_MSNET_COLUMNS = {
    "precursor_charge": "charge",
    "exp_mass_to_charge": "observed_mz",
    "cal_mass_to_charge": "calculated_mz",
    "retention_time": "rt",
    "reference_file_name": "run_file_name",
}
# DIA-NN feature intensity names before specification 1.3.
_DIANN_INTENSITY_NAMES = {"maxlfq": "pg_maxlfq", "precursor_normalised": "normalize_intensity"}
# DIA-NN reports 0 for these without ion mobility data; a conversion writes null, or leaves the cv entry out.
_DIANN_ION_MOBILITY_COLUMNS = ("ion_mobility", "ion_mobility_start", "ion_mobility_stop")
_DIANN_ION_MOBILITY_PARAMS = ("iim", "predicted_im", "predicted_iim")
# The names under which older writers repeated the DIA-NN pg_qvalue column as a pg score.
_DIANN_PG_QVALUE_SCORES = ("pg_qvalue", "qvalue")
# The first specification whose migration rescales the coverage of the quantms converter (removed in 1.1).
_PERCENT_QUANTMS_COVERAGE = (1, 3)
# How andes identified a feature (``evidence_type``, written with --mbr), as identification_type.
_ANDES_IDENTIFICATION_TYPES = {"identified": "direct", "transfer_ms1": "transferred", "transfer_ms2": "transferred"}
_ANDES_QUANT_PARAMS = ("quant_scan", "quant_ms_level")
_ANDES_PURITY = "precursor_purity"
# The other --mbr columns of andes, which have no field of their own: the q-value of a transferred feature's
# quantity and its standard error become scores, the ion whose isotope peak claims the feature's trace and
# whether its apex coincides become cv parameters.
_ANDES_MBR_SCORES = ("quant_q", "quantity_se")
_ANDES_MBR_PARAMS = ("claimed_by", "claim_co_apex")
Specificity = Callable[[dict], tuple[bool | None, bool | None]]
RowFix = Callable[[dict], dict]


def _msnet_row(row: dict) -> dict:
    """MSNet's consensus_support, is_decoy and cv_params as scripts/convert_msnet.py writes them.

    consensus_support becomes a score of additional_scores. MSNet holds targets only; writer 1.2.1.dev5
    left the is_decoy of some files null and kept cv_params without a value, which convert_msnet leaves out.
    """
    value = row.pop("consensus_support")
    if value is not None:
        score = {"score_name": "consensus_support", "score_value": float(value), "higher_better": None}
        row["additional_scores"] = [*(row.get("additional_scores") or []), score]
    if row.get("is_decoy") is None:
        row["is_decoy"] = False
    if row.get("cv_params"):
        row["cv_params"] = [entry for entry in row["cv_params"] if entry["cv_value"] is not None]
    return row


def _raw_msnet_row(record: dict) -> dict:
    """An MSNet psm row that scripts/convert_msnet.py did not convert, in the columns it writes.

    mass_error_ppm is computed from the float32 m/z values the row keeps. The global q-value
    becomes the first score; _msnet_row adds consensus_support after it.
    """
    row = {_RAW_MSNET_COLUMNS.get(key, key): value for key, value in record.items()}
    observed, calculated = float(np.float32(row["observed_mz"])), float(np.float32(row["calculated_mz"]))
    row["mass_error_ppm"] = 1e6 * (observed - calculated) / calculated
    qvalue = row.pop("global_qvalue")
    row["additional_scores"] = [{"score_name": "global_qvalue", "score_value": float(qvalue), "higher_better": None}]
    row["cv_params"] = [{"cv_name": key, "cv_value": str(value)} for key, value in row["cv_params"].items() if value is not None]
    row["scan"] = [row["scan"]]
    row["modifications"] = row["modifications"] and [
        {
            "name": entry["name"],
            "accession": None,
            "positions": [{"position": int(site["position"]), "amino_acid": None, "scores": None} for site in entry["positions"]],
        }
        for entry in row["modifications"]
    ]
    return row


def _diann_intensity_names(entries: list[dict]) -> list[dict]:
    return [
        {
            **entry,
            "intensities": [
                {**item, "intensity_name": _DIANN_INTENSITY_NAMES.get(item["intensity_name"], item["intensity_name"])}
                for item in entry["intensities"]
            ],
        }
        for entry in entries
    ]


def _diann_feature_row(record: dict, measured_mz: bool) -> dict:
    """Recover the library-decoy prefix separately from the report's is_decoy flag, and the current intensity names.

    Without *measured_mz*, observed_mz held the theoretical Precursor.Mz and mass_error_ppm a float32 rounding
    step; both become null, as a conversion writes them where DIA-NN measured no MS1 apex.
    """
    peptidoform = record["peptidoform"]
    library_prefix = peptidoform.startswith("^")
    row = {**record, "is_library_decoy": record.get("is_library_decoy") or library_prefix}
    if library_prefix:
        row["peptidoform"] = _add_nterm_dash(peptidoform.removeprefix("^"))
    if not measured_mz:
        row["observed_mz"] = row["mass_error_ppm"] = None
    if row.get("additional_intensities"):
        row["additional_intensities"] = _diann_intensity_names(row["additional_intensities"])
    for column in _DIANN_ION_MOBILITY_COLUMNS:
        if row.get(column) == 0:
            row[column] = None
    if row.get("cv_params"):
        row["cv_params"] = _diann_cv_params(row["cv_params"], row.get("additional_scores"))
    if row.get("additional_scores") and row.get("precursor_qvalue") is None:
        row = _diann_precursor_qvalue(row)
    return row


def _diann_precursor_qvalue(row: dict) -> dict:
    """Writer 1.0.2 kept DIA-NN's Q.Value as the score qvalue; a conversion writes it to precursor_qvalue only."""
    scores = row["additional_scores"]
    qvalue = next((score for score in scores if score["score_name"] == "qvalue"), None)
    if qvalue is None:
        return row
    kept = [score for score in scores if score is not qvalue]
    return {**row, "precursor_qvalue": qvalue["score_value"], "additional_scores": kept or None}


def _diann_cv_params(params: list[dict], scores: list[dict] | None) -> list[dict] | None:
    """The cv entries a conversion writes: none for a zero ion mobility, and Quantity.Quality only as its score.

    Writer 1.1 also kept Quantity.Quality as precursor_quantification_score, a float32 string of the score
    diann_quantity_quality; an entry with another value is kept.
    """
    quality = next((score["score_value"] for score in scores or [] if score["score_name"] == "diann_quantity_quality"), None)

    def repeated(entry: dict) -> bool:
        name, value = entry["cv_name"], entry["cv_value"]
        if value is None:
            return False
        if name in _DIANN_ION_MOBILITY_PARAMS:
            return float(value) == 0
        return name == "precursor_quantification_score" and quality is not None and np.float32(value) == np.float32(quality)

    return [entry for entry in params if not repeated(entry)] or None


def _diann_pg_row(row: dict) -> dict:
    """A DIA-NN pg row without the score that repeated its pg_qvalue column: pg_qvalue in writer 1.1, qvalue in 1.0.2."""
    scores = row.get("additional_scores")
    if not scores:
        return row
    kept = [
        score
        for score in scores
        if not (score["score_name"] in _DIANN_PG_QVALUE_SCORES and score["score_value"] == row.get("pg_qvalue"))
    ]
    return {**row, "additional_scores": kept or None}


def _quantms_pg_row(row: dict) -> dict:
    """A quantms pg row with sequence_coverage in percent and without the scores that repeated its columns.

    QPX 1.0 wrote the mzTab fraction, and 0 for none, as the float sequence_coverage and as the double score
    sequence_coverage_percent, and peptide_counts.unique_sequences as the score peptide_count. A coverage above 1
    is a percent already, as protein-properties fills in, and stays.
    """
    coverage = row.get("sequence_coverage")
    unique = (row.get("peptide_counts") or {}).get("unique_sequences")

    def repeated(score: dict) -> bool:
        if score["score_name"] == "sequence_coverage_percent":
            return coverage is not None and np.float32(score["score_value"]) == np.float32(coverage)
        return score["score_name"] == "peptide_count" and score["score_value"] == unique

    kept = [score for score in row.get("additional_scores") or [] if not repeated(score)]
    if not coverage:
        coverage = None
    elif coverage <= 1:
        coverage *= 100
    return {**row, "sequence_coverage": coverage, "additional_scores": kept or None}


def _andes_quant_fields(row: dict) -> dict:
    """The reporter scan and its MS level, which andes writes as cv_params, and its isolation purity score, in their fields.

    A label-free feature has none of them.
    """
    cv_params, scores = row.get("cv_params") or [], row.get("additional_scores") or []
    params = {entry["cv_name"]: entry["cv_value"] for entry in cv_params}
    return {
        "quant_scan": scan_from_native_id(params["quant_scan"]) if "quant_scan" in params else None,
        "quant_ms_level": int(params["quant_ms_level"]) if "quant_ms_level" in params else None,
        "parent_ion_fraction": next((score["score_value"] for score in scores if score["score_name"] == _ANDES_PURITY), None),
        "cv_params": [entry for entry in cv_params if entry["cv_name"] not in _ANDES_QUANT_PARAMS] or None,
        "additional_scores": [score for score in scores if score["score_name"] != _ANDES_PURITY] or None,
    }


def _andes_mbr_entries(row: dict) -> tuple[list[dict], list[dict]]:
    """The scores and cv parameters of the --mbr columns of *row* that hold a value, taken out of it."""
    values = {name: row.pop(name, None) for name in (*_ANDES_MBR_SCORES, *_ANDES_MBR_PARAMS)}
    scores = [
        {"score_name": name, "score_value": values[name], "higher_better": False}
        for name in _ANDES_MBR_SCORES
        if values[name] is not None
    ]
    params = [
        {"cv_name": name, "cv_value": str(values[name]).lower() if isinstance(values[name], bool) else values[name]}
        for name in _ANDES_MBR_PARAMS
        if values[name] is not None
    ]
    return scores, params


def _andes_specificity(row: dict, specificity: Specificity | None) -> None:
    """Keep andes' group flag separately and use the conversion's PSM evidence for grouped targets."""
    row["is_group_unique"] = None
    if row.get("pg_global_qvalue") is None:
        # Without a group, andes' unique already means the peptide maps to one protein.
        return
    if (original := row.get("unique")) is not None:
        row["cv_params"] = [*(row.get("cv_params") or []), {"cv_name": "andes_group_unique", "cv_value": str(original).lower()}]
    row["unique"], row["is_group_unique"] = specificity(row) if specificity is not None and not row["is_decoy"] else (None, None)


def _andes_feature_row(row: dict, specificity: Specificity | None) -> dict:
    """An andes feature row in the fields of the current specification.

    andes writes one modification entry per site, its own group specificity as ``unique`` and,
    with --mbr, how it identified the feature, the q-value of a transfer and the other columns of
    _andes_mbr_entries of its own.
    """
    fixed = dict(row)
    scores, params = _andes_mbr_entries(fixed)
    fixed.update(
        additional_scores=[*(row.get("additional_scores") or []), *scores],
        cv_params=[*(row.get("cv_params") or []), *params],
    )
    fixed.update(
        modifications=from_proforma(row["peptidoform"], row["sequence"])[1],
        identification_type=_ANDES_IDENTIFICATION_TYPES.get(fixed.pop("evidence_type", None)),
        match_qvalue=fixed.pop("transfer_q", None),
        **_andes_quant_fields(fixed),
    )
    _andes_specificity(fixed, specificity)
    return fixed


def _andes_pg_row(row: dict) -> dict:
    """An andes pg row whose scores take snake_case names: ``andes:best_peptide_score`` is ``andes_best_peptide_score``."""
    scores = row.get("additional_scores")
    if not scores:
        return row
    return {**row, "additional_scores": [{**score, "score_name": normalize_score_name(score["score_name"])} for score in scores]}


def _row_fix(view: str, footer: dict[bytes, bytes], specificity: Specificity | None) -> RowFix | None:
    """The producer fix of the *view* rows of a file, or None.

    The andes fixes apply to the files andes wrote; a file ``qpxc convert andes`` wrote, whose
    ``software_provider`` is qpx, holds the fields of the specification already.
    """
    creator = footer.get(b"creator")
    if creator == b"andes" and footer.get(b"software_provider") != b"qpx":
        return {"feature": partial(_andes_feature_row, specificity=specificity), "pg": _andes_pg_row}.get(view)
    if view != "pg":
        return None
    if creator == b"diann":
        return _diann_pg_row
    version = parse_spec_version(footer.get(b"qpx_version", b"").decode()) or (0, 0)
    if creator == b"quantms" and version < _PERCENT_QUANTMS_COVERAGE:
        return _quantms_pg_row
    return None


def _param_column(row: dict, column: str, names: tuple[str, ...]) -> dict:
    """The value a row kept among its cv_params under *names* in *column*, as a conversion writes it."""
    params = row.get("cv_params") or []
    values = [entry["cv_value"] for entry in params if entry["cv_name"] in names]
    if not values:
        return row
    value = row.get(column)
    if value is None and values[0] is not None:
        value = float(values[0])
    return {**row, column: value, "cv_params": [entry for entry in params if entry["cv_name"] not in names] or None}


def _irt_row(row: dict) -> dict:
    """The irt of a feature row in its column, and no longer among its cv_params."""
    return _param_column(row, "irt", _IRT_PARAMS)


def _compensation_voltage_row(row: dict) -> dict:
    """The FAIMS compensation voltage of a FragPipe psm row in its column, and no longer among its cv_params."""
    return _param_column(row, "compensation_voltage", ("compensation_voltage",))
