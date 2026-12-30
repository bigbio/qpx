"""Row repairs of ``qpxc migrate`` that apply to the files of one producer."""

from __future__ import annotations

import re
from collections.abc import Callable, Iterable, Iterator
from functools import partial
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

from qpx.converters.diann.pg_columns import _membership_fields
from qpx.converters.localization import LOCALIZATION_SCORE
from qpx.converters.ptm import _add_nterm_dash, compute_precursor_mz, from_proforma, normalize_peptidoform
from qpx.converters.utils import DECOY_MARKER, DECOY_PREFIX, DECOY_SUFFIX, is_contaminant_accession
from qpx.core.scan import scan_from_native_id
from qpx.core.scores import field_ontology_entries, is_higher_better, normalize_score_name
from qpx.transforms.accession_normalizer import with_accessions
from qpx.transforms.measured_mz import RowFix, measured_mz_fix, source_columns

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
# The old names of additional intensities, by footer ``creator`` and view.
_MAXQUANT_INTENSITY_NAMES = {"corrected_reporter_intensity": "reporter_intensity_corrected"}
_INTENSITY_NAMES = {
    (b"diann", "feature"): {"maxlfq": "pg_maxlfq", "precursor_normalised": "normalize_intensity"},
    (b"diann", "pg"): {"lfq": "maxlfq"},
    (b"maxquant", "feature"): _MAXQUANT_INTENSITY_NAMES,
    (b"maxquant", "pg"): _MAXQUANT_INTENSITY_NAMES,
}
# The additional intensities of which a 0 says that the label was not quantified; that of a count or a ratio is a value.
_ZERO_QUANTITIES = {"ibaq", "lfq", "maxlfq", "ms1_area", "normalize_intensity", "pg_maxlfq"}
# DIA-NN reports 0 for these without ion mobility data; a conversion writes null, or leaves the cv entry out.
_DIANN_ION_MOBILITY_COLUMNS = ("ion_mobility", "ion_mobility_start", "ion_mobility_stop")
_DIANN_ION_MOBILITY_PARAMS = ("iim", "predicted_im", "predicted_iim")
# The names under which older writers repeated the DIA-NN pg_qvalue column as a pg score.
_DIANN_PG_QVALUE_SCORES = ("pg_qvalue", "qvalue")
# The creators whose conversions tell a contaminant by the marker in its accession.
_MARKED_CONTAMINANTS = {b"diann", b"fragpipe", b"openms-consensus", b"quantms"}
# The creators whose reports can lack the column that tells the unique peptides of a group.
_UNCOUNTED_CREATORS = {b"fragpipe", b"spectronaut"}
# The marker that a conversion writes on the accession of a decoy, by footer ``creator``.
_DECOY_MARKERS = {b"cdap": "XXX_", b"diann": "DECOY_"}
# The columns that list the members of a protein group, with the struct field that names the protein.
_GROUP_MEMBERS = {"pg_accessions": "accession", "pg_names": None, "peptides": "protein_name"}
# The creators whose modification names may have parentheses, and the brackets that QPX before 1.3.0 made of them.
_NAMING_CREATORS = {b"maxquant", b"spectronaut"}
_NESTED_TAG = re.compile(r"\[([^\[\]]+) \[([^\[\]]*)\]\]")
# The modifications for which QPX before 1.3.0 had the mass of another: iTRAQ4plex, Cysteinyl, Ammonia-loss and iTRAQ8plex.
_REWEIGHED_TAGS = re.compile(r"\[UNIMOD:(?:214|312|385|730)\]")
# The modifications of the C-terminus, at the end of a peptidoform.
_C_TERMINAL_TAGS = re.compile(r"-(?:\[[^\[\]]*\])+$")
# The MaxQuant report column of rt_aligned.
_CALIBRATED_RT_COLUMN = "Calibrated retention time"
# How andes identified a feature (``evidence_type``, written with --mbr), as identification_type.
_ANDES_IDENTIFICATION_TYPES = {"identified": "direct", "transfer_ms1": "transferred", "transfer_ms2": "transferred"}
_ANDES_QUANT_PARAMS = ("quant_scan", "quant_ms_level")
_ANDES_PURITY = "precursor_purity"
# andes' score of the share of the reporter signal from co-isolated peptides, and its QPX name.
_ANDES_INTERFERENCE = "interference"
_REPORTER_INTERFERENCE = "reporter_interference"
# The other --mbr columns of andes, which have no field of their own: the q-value of a transferred feature's
# quantity and its standard error become scores, the ion whose isotope peak claims the feature's trace and
# whether its apex coincides become cv parameters.
_ANDES_MBR_SCORES = ("quant_q", "quantity_se")
_ANDES_MBR_PARAMS = ("claimed_by", "claim_co_apex")
Specificity = Callable[[dict], tuple[bool | None, bool | None]]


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


def _quantity_row(row: dict, names: dict[str, str]) -> dict:
    """A feature or pg row with its intensities under their current *names*, and none where a tool's 0 said "not quantified"."""
    row = dict(row)
    if row.get("intensity") == 0:
        # The entry names the source of a pg quantity.
        row = {**_taken_params(row, "quantification_method")[0], "intensity": None}
    if row.get("intensities"):
        row["intensities"] = [{**entry, "intensity": entry["intensity"] or None} for entry in row["intensities"]]
    entries = []
    for entry in row.get("additional_intensities") or []:
        named = [
            {**item, "intensity_name": names.get(item["intensity_name"], item["intensity_name"])} for item in entry["intensities"]
        ]
        kept = [item for item in named if item["intensity_value"] != 0 or item["intensity_name"] not in _ZERO_QUANTITIES]
        if kept:
            entries.append({**entry, "intensities": kept})
    row["additional_intensities"] = entries or None
    return row


def _taken_params(row: dict, *names: str) -> tuple[dict, dict[str, str | None]]:
    """The *row* without its cv_params under *names*, and their values."""
    params = row.get("cv_params") or []
    taken = {entry["cv_name"]: entry["cv_value"] for entry in params if entry["cv_name"] in names}
    if taken:
        row = {**row, "cv_params": [entry for entry in params if entry["cv_name"] not in names] or None}
    return row, taken


def _with_scores(row: dict, fix: Callable[[dict], dict]) -> dict:
    """The *row* with *fix* applied to each of its scores and of those of its modification sites."""
    row = dict(row)
    if row.get("additional_scores"):
        row["additional_scores"] = [fix(score) for score in row["additional_scores"]]
    if row.get("modifications"):
        row["modifications"] = [
            {
                **entry,
                "positions": entry["positions"]
                and [
                    {**site, "scores": site["scores"] and [fix(score) for score in site["scores"]]} for site in entry["positions"]
                ],
            }
            for entry in row["modifications"]
        ]
    return row


def _sites(modifications: list[dict]) -> Iterator[tuple[dict, dict]]:
    """Each modification with each of its sites."""
    return ((entry, site) for entry in modifications for site in entry["positions"])


def _unnested_row(row: dict) -> dict:
    """A feature or psm whose modification names keep the parentheses in them, such as GlyGly (K).

    QPX before 1.3.0 read that as the modification ``GlyGly [K`` and a residue, so the sites after it are one position
    off, with the scores of the residues there. The psm view has ``K[GlyGly [K]]`` in the peptidoform too.
    """
    entries = row.get("modifications") or []
    if not any(" [" in (entry["name"] or "") for entry in entries):
        return row
    peptidoform = normalize_peptidoform(_NESTED_TAG.sub(r"[\1 (\2)]", row["peptidoform"]))
    scores = {site["position"]: site["scores"] for _, site in _sites(entries)}
    modifications = from_proforma(peptidoform, row["sequence"], site_scores=scores)[1]
    placed = {(site["position"], entry["accession"]) for entry, site in _sites(modifications)}
    candidates = row.get("modification_candidates") and [
        {**entry, "assigned": (entry["position"], entry["accession"]) in placed} for entry in row["modification_candidates"]
    ]
    return {**row, "peptidoform": peptidoform, "modifications": modifications, "modification_candidates": candidates}


def _directed_row(row: dict) -> dict:
    """The *row* with the direction of its scores as their names tell it: QPX before 1.4.0 took any score it did not know for higher-is-better."""
    return _with_scores(row, lambda score: {**score, "higher_better": is_higher_better(score["score_name"])})


def _diann_feature_row(record: dict) -> dict:
    """Recover the library-decoy prefix separately from the report's is_decoy flag."""
    peptidoform = record["peptidoform"]
    library_prefix = peptidoform.startswith("^")
    row = {
        **record,
        "is_library_decoy": record.get("is_library_decoy") or library_prefix,
        # QPX before 1.1.2 wrote a blank where DIA-NN names no protein.
        "anchor_protein": record.get("anchor_protein") or None,
    }
    if library_prefix:
        row["peptidoform"] = _add_nterm_dash(peptidoform.removeprefix("^"))
    calculated = compute_precursor_mz(row["peptidoform"], row["charge"]) if row["is_library_decoy"] else None
    if library_prefix or (calculated and row.get("calculated_mz") is None):
        # Read as a residue, the prefix left the decoy without a mass and its modifications one position off. So did
        # the migrate of QPX 1.4.0, which removed the prefix only.
        row["modifications"] = from_proforma(row["peptidoform"], row["sequence"])[1]
        row["calculated_mz"] = calculated
    for column in _DIANN_ION_MOBILITY_COLUMNS:
        if row.get(column) == 0:
            row[column] = None
    if row.get("cv_params"):
        row["cv_params"] = _diann_cv_params(row["cv_params"], row.get("additional_scores"))
    return _precursor_qvalue_row(row)


def _reweighed_row(row: dict) -> dict:
    """A DIA-NN or Spectronaut feature with the m/z of its peptidoform, for which QPX before 1.3.0 had a wrong mass of some modifications."""
    if not _REWEIGHED_TAGS.search(row["peptidoform"]):
        return row
    # A conversion knows a mass that a DIA-NN log declares.
    return {**row, "calculated_mz": compute_precursor_mz(row["peptidoform"], row["charge"]) or row.get("calculated_mz")}


def _precursor_qvalue_row(row: dict) -> dict:
    """A row whose score qvalue moved to precursor_qvalue, where alone a conversion writes it.

    DIA-NN files of writer 1.0.2 and Spectronaut files before 1.4.0 have the score. A rewrite through a
    writer fills the column and keeps the score.
    """
    scores = row.get("additional_scores") or []
    qvalue = next((score for score in scores if score["score_name"] == "qvalue"), None)
    if qvalue is None or row.get("precursor_qvalue") not in (None, qvalue["score_value"]):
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
    """A DIA-NN pg row that is a decoy if its members are, and without the score that repeated its pg_qvalue column.

    Writer 1.0.2 called every group a target and named the score qvalue, writer 1.1 pg_qvalue.
    """
    kept = [
        score
        for score in row.get("additional_scores") or []
        if not (score["score_name"] in _DIANN_PG_QVALUE_SCORES and score["score_value"] == row.get("pg_qvalue"))
    ]
    _, is_decoy, _ = _membership_fields(";".join(row["pg_accessions"]))
    return {**row, "is_decoy": is_decoy, "additional_scores": kept or None}


def _contaminant_row(row: dict) -> dict:
    """A pg row that is a contaminant if one of its accessions is marked as one, which older conversions missed or left null."""
    return {**row, "contaminant": bool(row.get("contaminant")) or any(map(is_contaminant_accession, row["pg_accessions"]))}


def _marked_decoy_row(row: dict, marker: str) -> dict:
    """A decoy row with a decoy marker on each of its accessions, *marker* on those without one.

    Conversions of CDAP took it off up to QPX 1.4.0, off the protein names too. DIA-NN reports a decoy under the
    group of its target, which QPX before 1.1.6 wrote.
    """
    if not row["is_decoy"]:
        return row

    def mark(accession: str) -> str:
        return accession if DECOY_MARKER.search(accession) else marker + accession

    marked = with_accessions(row, mark)
    if row.get("pg_names") and marked["pg_accessions"] != row["pg_accessions"]:
        marked["pg_names"] = [mark(name) for name in row["pg_names"]]
    return marked


def _cdap_row(row: dict) -> dict:
    """A CDAP feature or psm with the accession of its TMTpro labels and the m/z of its peptidoform.

    QPX before 1.3.0 gave TMTpro the accession of iTRAQ8plex, which CDAP does not use, and the iTRAQ4plex label a wrong mass.
    """
    peptidoform = row["peptidoform"].replace("[UNIMOD:730]", "[UNIMOD:2016]")
    modifications = from_proforma(peptidoform, row["sequence"])[1]
    return {
        **row,
        "peptidoform": peptidoform,
        "modifications": modifications,
        "calculated_mz": compute_precursor_mz(peptidoform, row["charge"]),
    }


def _fragpipe_feature_row(row: dict) -> dict:
    """A FragPipe feature with its experiment as quantification_unit_id: QPX 1.0 wrote it only as run_file_name."""
    return {**row, "quantification_unit_id": row.get("quantification_unit_id") or row["run_file_name"]}


def _fragpipe_pg_row(row: dict) -> dict:
    """A FragPipe pg row with its spectral counts as additional intensities.

    QPX before 1.4.0 wrote them as feature_counts, which FragPipe does not report, and the total also as the score
    spectral_count, unless the report had none.
    """
    counts, scores = row.get("feature_counts"), row.get("additional_scores") or []
    total = next((score for score in scores if score["score_name"] == "spectral_count"), None)
    if counts is None:
        return row
    row = {**row, "feature_counts": None}
    if total is None:
        return row
    (entry,) = row.get("additional_intensities") or [{"label": row["label"], "intensities": []}]
    counted = {"spectral_count": total["score_value"], "unique_spectral_count": counts["unique_features"]}
    items = [{"intensity_name": name, "intensity_value": value} for name, value in counted.items()]
    return {
        **row,
        "additional_intensities": [{**entry, "intensities": [*entry["intensities"], *items]}],
        "additional_scores": [score for score in scores if score is not total] or None,
    }


def _probability_row(row: dict, complement: bool) -> dict:
    """A FragPipe pg row with the probability that older files have as pg_qvalue, or the *complement* of it, as the score that it is."""
    value, scores = row.get("pg_qvalue"), row.get("additional_scores") or []
    if value is None:
        return row
    if all(score["score_name"] != "protein_probability" for score in scores):
        probability = round(1 - value, 10) if complement else value
        scores = [{"score_name": "protein_probability", "score_value": probability, "higher_better": True}, *scores]
    return {**row, "pg_qvalue": None, "additional_scores": scores}


def _probability_fix(source: Path) -> RowFix | None:
    """The fix of a FragPipe pg file whose pg_qvalue is a ProteinProphet probability, which its ontology view tells, or None.

    QPX before 1.1.2 wrote the probability, and before 1.4.0 1 minus it. That of most proteins in a report is close to 1.
    """
    if source_columns(source, "pg", "pg_qvalue") != {"Protein Probability"}:
        return None
    values = pq.read_table(source, columns=["pg_qvalue"]).column(0).drop_null().to_pylist()
    return partial(_probability_row, complement=sum(values) <= len(values) / 2)


def _uncounted_row(row: dict) -> dict:
    """A pg row without peptide_counts, the total of which its ``peptides`` repeat."""
    return {**row, "peptide_counts": None}


def _uncounted_fix(source: Path) -> RowFix | None:
    """The fix of a pg file in which no group has a unique peptide, or None: older conversions wrote 0 where the report does not tell them."""
    counts = pq.read_table(source, columns=["peptide_counts"]).flatten().column("peptide_counts.unique_sequences")
    return None if any(counts.to_pylist()) else _uncounted_row


def _without_reversed(row: dict) -> dict:
    """A MaxQuant row of a target without the reversed proteins (``REV__``) of its group, unless it has no other.

    MaxQuant puts a reversed protein that holds the sequence of a target peptide there, and QPX up to 1.4.0 kept it.
    """
    if row["is_decoy"]:
        return row
    row = dict(row)
    for column, field in _GROUP_MEMBERS.items():
        members = row.get(column) or []
        targets = [member for member in members if not (member if isinstance(member, str) else member[field]).startswith("REV__")]
        if targets:
            row[column] = targets
    return row


def _maxquant_pg_row(row: dict) -> dict:
    """A MaxQuant pg row without feature_counts, which MaxQuant does not report: QPX before 1.4.0 repeated peptide_counts there."""
    return {**_without_reversed(row), "feature_counts": None}


def _maxquant_psm_row(row: dict) -> dict:
    """A MaxQuant psm with the current name of its site probabilities, and without the parent ion fraction 0 of a scan that has none."""
    row = _with_scores(
        row,
        lambda score: {**score, "score_name": LOCALIZATION_SCORE} if score["score_name"] == "phospho_sty_probability" else score,
    )
    scores = row.get("additional_scores") or []
    kept = [score for score in scores if (score["score_name"], score["score_value"]) != ("parent_ion_fraction", 0)]
    return {**row, "additional_scores": kept or None}


def _single_marker(accession: str) -> str:
    """An mzIdentML accession without the DECOY_ that QPX 1.4.0 put before the marker of the search engine."""
    marked = accession.removeprefix("DECOY_")
    return marked if DECOY_MARKER.search(marked) else accession


def _c_terminal_row(row: dict) -> dict:
    """An mzIdentML psm with the modification of its C-terminus in its peptidoform: QPX 1.0 had it in ``modifications`` only."""
    terminus = len(row["sequence"]) + 1
    sites = _sites(row.get("modifications") or [])
    tags = [f"[{entry['accession'] or entry['name']}]" for entry, site in sites if site["position"] == terminus]
    if not tags or _C_TERMINAL_TAGS.search(row["peptidoform"]):
        return row
    return {**row, "peptidoform": "".join([row["peptidoform"], "-", *tags])}


def _mzidentml_psm_row(row: dict) -> dict:
    """An mzIdentML psm that states its rank and whether it passed the threshold, and is a decoy only if all its proteins are.

    QPX before 1.4.0 wrote the two as cv_params, only a rank above 1 and a threshold that was not passed, and took a psm
    of a target and a decoy for a decoy. Decoys that share the accession of their target have no marker to tell by. It
    also took the PSM-level p-value, which stays a score, for a posterior error probability, and QPX 1.0 a Windows path
    for the name of a run.
    """
    row = with_accessions(_directed_row(_c_terminal_row(row)), _single_marker)
    if row.get("pass_threshold") is not None:
        return row
    row, params = _taken_params(row, "rank", "pass_threshold")
    additional_scores = row.get("additional_scores") or []
    scores = {score["score_name"]: score["score_value"] for score in additional_scores}
    rank = {"score_name": "rank", "score_value": float(params.get("rank", 1)), "higher_better": False}
    decoys = [bool(DECOY_MARKER.search(accession)) for accession in row.get("protein_accessions") or []]
    pep = row.get("posterior_error_probability")
    if pep is not None and pep == scores.get("psm_level_p_value"):
        pep = scores.get("percolator_pep")
    return {
        **row,
        "run_file_name": row["run_file_name"].rsplit("\\", 1)[-1],
        "is_decoy": all(decoys) if any(decoys) else row["is_decoy"],
        "pass_threshold": "pass_threshold" not in params,
        "posterior_error_probability": pep,
        "additional_scores": [*additional_scores, rank],
    }


def _mzidentml_pg_row(row: dict) -> dict:
    """An mzIdentML pg row that is a decoy if one of its accessions is marked as one: QPX before 1.4.0 knew three prefixes only."""
    row = with_accessions(row, _single_marker)
    return {**row, "is_decoy": row["is_decoy"] or any(map(DECOY_MARKER.search, row["pg_accessions"]))}


def _spectronaut_feature_row(row: dict) -> dict:
    """A Spectronaut feature with EG.IsImputed, a cv entry before 1.4.0, in the fields that a conversion fills with it.

    An imputed peak was not identified in its run.
    """
    row, params = _taken_params(_precursor_qvalue_row(_reweighed_row(row)), "is_imputed")
    if not params:
        return row
    if params["is_imputed"].lower() != "true":
        return {**row, "identification_type": "direct"}
    labels = [entry["label"] for entry in row["intensities"]]
    return {**row, "identification_type": "transferred", "id_run_file_name": None, "imputed_labels": labels}


def _maxquant_feature_row(row: dict) -> dict:
    """A MaxQuant feature with its calibrated retention time as rt_aligned, which QPX before 1.4.0 wrote as rt.

    Those rows have no rt_aligned beside the calibrated rt_start, and the raw time is not in the file.
    """
    row = _without_reversed(row)
    if row.get("rt_aligned") is not None or row.get("rt_start") is None:
        return row
    return {**row, "rt": None, "rt_aligned": row.get("rt")}


def follow_calibrated_rt(records: list[dict], creators: Iterable[bytes | None]) -> list[dict]:
    """The ontology *records* of files by *creators* with MaxQuant's calibrated time as the source of rt_aligned, not of rt."""
    if b"maxquant" not in creators:
        return records
    followed = []
    for record in records:
        names = (record["source_column_name"] or "").split(";")
        if (record["view"], record["field_name"]) == ("feature", "rt") and _CALIBRATED_RT_COLUMN in names:
            followed += field_ontology_entries("feature", {"rt_aligned": _CALIBRATED_RT_COLUMN}, record["source_tool"])
            names.remove(_CALIBRATED_RT_COLUMN)
            record = {**record, "source_column_name": ";".join(names) or None}
        followed.append(record)
    return followed


def _openms_row(row: dict) -> dict:
    """An openms-consensus feature or psm with the modifications of its peptidoform, that is no decoy where one of its proteins is a target.

    QPX 1.1.0 wrote no modifications. OpenMS counts a peptide of both, ``target+decoy``, as a target, which QPX before
    1.1.6 took for a decoy.
    """
    if not row.get("modifications"):
        row = {**row, "modifications": from_proforma(row["peptidoform"], row["sequence"])[1]}
    if not row["is_decoy"]:
        return row
    members = [("pg_accessions", "accession"), ("pg_positions", "protein_accession")]
    proteins = row.get("protein_accessions") or [entry[field] for column, field in members for entry in row.get(column) or []]
    has_target = any(not (DECOY_PREFIX.search(protein) or DECOY_SUFFIX.search(protein)) for protein in proteins)
    return {**row, "is_decoy": not has_target}


def _openms_psm_row(row: dict) -> dict:
    """An openms-consensus psm, under peptide-level FDR without a q-value of its own beside the score peptide_qvalue.

    There Percolator gives the best PSM of a peptide its q-value and the others 1, which QPX 1.1.6 to 1.3.0 wrote.
    """
    scores = row.get("additional_scores") or []
    if any(score["score_name"] == "peptide_qvalue" for score in scores):
        row = {**row, "qvalue": None, "additional_scores": [score for score in scores if score["score_name"] != "qvalue"]}
    return _openms_row(row)


def _quantms_pg_row(row: dict) -> dict:
    """A quantms pg row with sequence_coverage in percent and without the scores that repeated its columns.

    QPX 1.0 wrote the mzTab fraction, and 0 for none, as the float sequence_coverage and as the double score
    sequence_coverage_percent, and peptide_counts.unique_sequences as the score peptide_count. A coverage without
    an equal score is a percentage already, as a migration or protein-properties writes it.
    """
    coverage = row.get("sequence_coverage")
    unique = (row.get("peptide_counts") or {}).get("unique_sequences")
    percent, kept = coverage or None, []
    for score in row.get("additional_scores") or []:
        name, value = score["score_name"], score["score_value"]
        if name == "sequence_coverage_percent" and coverage is not None and np.float32(value) == np.float32(coverage):
            percent = coverage * 100 if 0 < coverage <= 1 else percent
        elif name != "peptide_count" or value != unique:
            kept.append(score)
    return {**row, "sequence_coverage": percent, "additional_scores": kept or None}


def _andes_quant_fields(row: dict) -> dict:
    """The reporter scan and its MS level, which andes writes as cv_params, and its isolation purity score, in their fields.

    Its interference score, the share of the reporter signal from co-isolated peptides, takes the QPX name
    ``reporter_interference``. A label-free feature has none of them.
    """
    cv_params, scores = row.get("cv_params") or [], row.get("additional_scores") or []
    params = {entry["cv_name"]: entry["cv_value"] for entry in cv_params}
    return {
        "quant_scan": scan_from_native_id(params["quant_scan"]) if "quant_scan" in params else None,
        "quant_ms_level": int(params["quant_ms_level"]) if "quant_ms_level" in params else None,
        "parent_ion_fraction": next((score["score_value"] for score in scores if score["score_name"] == _ANDES_PURITY), None),
        "cv_params": [entry for entry in cv_params if entry["cv_name"] not in _ANDES_QUANT_PARAMS] or None,
        "additional_scores": [
            {**score, "score_name": _REPORTER_INTERFERENCE} if score["score_name"] == _ANDES_INTERFERENCE else score
            for score in scores
            if score["score_name"] != _ANDES_PURITY
        ]
        or None,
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


def _written_by_andes(footer: dict[bytes, bytes]) -> bool:
    """Whether andes itself wrote the rows of a file.

    A file ``qpxc convert andes`` wrote, whose ``software_provider`` is qpx, holds the fields of the specification already.
    """
    return footer.get(b"creator") == b"andes" and footer.get(b"software_provider") != b"qpx"


def _producer_fix(view: str, footer: dict[bytes, bytes], specificity: Specificity | None) -> RowFix | None:
    """The fix of the *view* rows of one producer, or None."""
    if _written_by_andes(footer):
        return {"feature": partial(_andes_feature_row, specificity=specificity), "pg": _andes_pg_row}.get(view)
    fixes: dict[tuple[bytes, str], RowFix] = {
        (b"cdap", "feature"): _cdap_row,
        (b"cdap", "psm"): _cdap_row,
        (b"diann", "feature"): _reweighed_row,
        (b"diann", "pg"): _diann_pg_row,
        (b"fragpipe", "feature"): _fragpipe_feature_row,
        (b"fragpipe", "pg"): _fragpipe_pg_row,
        (b"maxquant", "feature"): _maxquant_feature_row,
        (b"maxquant", "pg"): _maxquant_pg_row,
        (b"maxquant", "psm"): _maxquant_psm_row,
        (b"mzidentml", "pepmap"): partial(with_accessions, change=_single_marker),
        (b"mzidentml", "pg"): _mzidentml_pg_row,
        (b"mzidentml", "psm"): _mzidentml_psm_row,
        (b"openms-consensus", "feature"): _openms_row,
        (b"openms-consensus", "psm"): _openms_psm_row,
        (b"quantms", "pg"): _quantms_pg_row,
        (b"quantms", "psm"): _directed_row,
        (b"spectronaut", "feature"): _spectronaut_feature_row,
    }
    return fixes.get((footer.get(b"creator", b""), view))


def row_fixes(source: Path, view: str, footer: dict[bytes, bytes], specificity: Specificity | None) -> list[RowFix]:
    """What gives the *view* rows of *source* the fields in which a conversion writes them now, in the order to apply it."""
    creator = footer.get(b"creator", b"")
    # The measured m/z of a Spectronaut row depends on a score that its producer fix moves.
    fixes = [measured_mz_fix(source, view, footer), _producer_fix(view, footer, specificity)]
    if view in ("feature", "psm") and creator in _NAMING_CREATORS:
        fixes.insert(0, _unnested_row)
    if view in ("feature", "pg", "psm") and creator in _DECOY_MARKERS:
        fixes.append(partial(_marked_decoy_row, marker=_DECOY_MARKERS[creator]))
    if (creator, view) == (b"fragpipe", "pg"):
        fixes.append(_probability_fix(source))
    if view == "pg" and creator in _UNCOUNTED_CREATORS:
        fixes.append(_uncounted_fix(source))
    if view == "pg" and creator in _MARKED_CONTAMINANTS:
        fixes.append(_contaminant_row)
    if view in ("feature", "pg"):
        fixes.append(partial(_quantity_row, names=_INTENSITY_NAMES.get((creator, view), {})))
    return [fix for fix in fixes if fix]


def _param_column(row: dict, column: str, names: tuple[str, ...]) -> dict:
    """The value a row kept among its cv_params under *names* in *column*, as a conversion writes it."""
    row, params = _taken_params(row, *names)
    if not params:
        return row
    kept, value = row.get(column), next(iter(params.values()))
    return {**row, column: float(value) if kept is None and value is not None else kept}


def _irt_row(row: dict) -> dict:
    """The irt of a feature row in its column, and no longer among its cv_params."""
    return _param_column(row, "irt", _IRT_PARAMS)


def _compensation_voltage_row(row: dict) -> dict:
    """The FAIMS compensation voltage of a FragPipe psm row in its column, and no longer among its cv_params."""
    return _param_column(row, "compensation_voltage", ("compensation_voltage",))
