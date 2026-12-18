"""The rows of andes' ``psms.parquet``, an OpenMS idparquet table, as QPX psm rows."""

from __future__ import annotations

import re
from collections import defaultdict

from qpx.converters.localization import localize_modifications
from qpx.converters.ptm import from_proforma, normalize_peptidoform
from qpx.converters.utils import canonical_accession
from qpx.core.files import run_file_stem
from qpx.core.scan import scan_format_from_native_id, scan_from_native_id
from qpx.core.scores import normalize_score_name

# andes writes the predicted retention time in minutes; QPX keeps seconds.
_SECONDS_PER_MINUTE = 60.0
_IPF_LABEL = "andes:ipf_site_probabilities"
# The IPF probability andes gives each placed site, kept as the shared localization_probability.
_IPF_SITE_SCORE = "ipf_site_probability"
# "3:0.985;4:0.015", or with the modification named where the sites hold several: "2[Phospho]:0.998;5[Oxidation]:1.000"
_SITE_PROBABILITY = re.compile(r"(\d+)(?:\[([^\]]+)\])?:([\d.eE+-]+)")
# The residues each andes enzyme cleaves after and before (crates/model/src/enzyme.rs): unlike
# the rules of other engines, no proline rule, and Glu-C cleaves after E only. A non-specific
# search has no missed cleavages to count.
_CLEAVAGE_RULES = {
    "Trypsin": ("KR", ""),
    "Chymotrypsin": ("FYWL", ""),
    "LysC": ("K", ""),
    "AspN": ("", "D"),
    "GluC": ("E", ""),
    "LysN": ("", "K"),
    "ArgC": ("R", ""),
    "aLP": ("TASV", ""),
    "NoCleavage": ("", ""),
}


def _mod_key(mod: dict) -> str:
    return mod["accession"] or mod["name"]


def _ipf_label(record: dict) -> str | None:
    return next((meta["value"] for meta in record["psm_metavalues"] if meta["name"] == _IPF_LABEL), None)


def _ipf_sites(label: str, modifications: list[dict]) -> dict[str, dict[int, float]]:
    """Modification -> one-based position -> IPF probability of a PSM.

    The label names the modification only where its sites hold several; an unnamed
    label belongs to the one modification whose placed sites andes scored. The label
    rounds to three decimals and leaves out sites below 0.01, so a placed site takes
    the full probability andes gives it on the position. andes sums the probabilities
    of the placements holding a site, which can pass 1 by a rounding error.
    """
    names = {mod["name"]: _mod_key(mod) for mod in modifications}
    scored: defaultdict[str, dict[int, float]] = defaultdict(dict)
    # andes writes one entry per placed site, so a modification placed twice has two entries.
    for mod in modifications:
        for pos in mod["positions"]:
            for score in pos["scores"] or []:
                if score["score_name"] == _IPF_SITE_SCORE:
                    scored[_mod_key(mod)][pos["position"]] = min(score["score_value"], 1.0)
    sites: dict[str, dict[int, float]] = {}
    for position, name, probability in _SITE_PROBABILITY.findall(label):
        if name:
            key = names[name]
        else:
            (key,) = scored
        sites.setdefault(key, {})[int(position)] = float(probability)
    for key, positions in scored.items():
        sites.setdefault(key, {}).update(positions)
    return sites


def _canonical_keys(modifications: list[dict], canonical: list[dict]) -> dict[str, str]:
    """The key of each modification andes names: that of the canonical modification placed where it is."""
    placed = {pos["position"]: _mod_key(mod) for mod in canonical for pos in mod["positions"]}
    return {_mod_key(mod): placed[mod["positions"][0]["position"]] for mod in modifications}


def localized_modifications(record: dict, peptidoform: str) -> tuple[list[dict] | None, list[dict] | None]:
    """The modifications of a PSM and, where andes localized it with IPF, its candidate sites.

    The IPF sites are keyed as andes names the modification. A modification of a mass
    named by the user has no accession, while the canonical peptidoform gives its mass
    the Unimod entry it matches.
    """
    modifications = from_proforma(peptidoform, record["sequence"])[1]
    label = _ipf_label(record)
    if not label or not modifications:
        return modifications, None
    canonical = _canonical_keys(record["modifications"], modifications)
    sites = {canonical[key]: positions for key, positions in _ipf_sites(label, record["modifications"]).items()}
    return localize_modifications(modifications, record["sequence"], sites)


def missed_cleavages(sequence: str, enzyme: str | None) -> int | None:
    """The internal sites of *sequence* andes' *enzyme* cleaves; None for a non-specific search."""
    rule = _CLEAVAGE_RULES.get(enzyme)
    if rule is None:
        return None
    after, before = rule
    return sum(previous in after or residue in before for previous, residue in zip(sequence, sequence[1:]))


def psm_scores(record: dict) -> list[dict]:
    """The additional scores under snake_case names, with the main score and the hit's rank."""
    scores = [{**score, "score_name": normalize_score_name(score["score_name"])} for score in record["additional_scores"]]
    scores.append(
        {
            "score_name": normalize_score_name(record["score_type"]),
            "score_value": record["score"],
            "higher_better": record["higher_score_better"],
        }
    )
    # hit_index is the hit's position among those andes emits for its spectrum; andes gives
    # hits of one rank_score the same rank but writes only that position, so ties take
    # consecutive ranks here.
    scores.append({"score_name": "rank", "score_value": float(record["hit_index"] + 1), "higher_better": False})
    return scores


def psm_row(record: dict, feature_id: int | None, enzyme: str | None) -> dict:
    """The QPX psm row of one andes hit, without its spectrum arrays."""
    peptidoform = normalize_peptidoform(record["peptidoform"])
    modifications, candidates = localized_modifications(record, peptidoform)
    predicted_rt = record["predicted_rt"]
    native_id = record["spectrum_reference"]
    return {
        "sequence": record["sequence"],
        "peptidoform": peptidoform,
        "modifications": modifications,
        "modification_candidates": candidates,
        "charge": record["precursor_charge"],
        "posterior_error_probability": record["posterior_error_probability"],
        "is_decoy": record["is_decoy"],
        "calculated_mz": record["calculated_mz"],
        "observed_mz": record["observed_mz"],
        "mass_error_ppm": 1e6 * (record["observed_mz"] - record["calculated_mz"]) / record["calculated_mz"],
        "additional_scores": psm_scores(record),
        "predicted_rt": None if predicted_rt is None else predicted_rt * _SECONDS_PER_MINUTE,
        "run_file_name": run_file_stem(record["reference_file_name"]),
        # andes keeps one number of a native id (``scan=`` of ``frame=120 scan=475``); a native id
        # keeps all, and an MGF title, which is none, leaves andes' number.
        "scan": scan_from_native_id(native_id) if scan_format_from_native_id(native_id) else [record["scan"]],
        "rt": record["rt"],
        "ion_mobility": record["ion_mobility"],
        "missed_cleavages": missed_cleavages(record["sequence"], enzyme),
        # andes writes a protein once per place it matches.
        "protein_accessions": list(
            dict.fromkeys(canonical_accession(protein["accession"]) for protein in record["protein_accessions"])
        ),
        "feature_id": feature_id,
    }
