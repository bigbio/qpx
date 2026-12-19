"""consensusXML -> QPX feature records (core extraction).

Uses pyopenms to read the ConsensusMap. Each consensus feature is a peptide
linked across the map columns; a map column is one *run* (label-free) or one
*channel of a run* (isobaric, ``experiment_type == labeled_MS2``). We emit one
feature record per ``(peptidoform, charge, run_file_name, rt)`` carrying the
per-channel intensities as ``intensities: list<{label, intensity}>`` — matching
the QPX feature schema. Protein-level quantity is not produced here.
"""

from __future__ import annotations

import logging
import math
import re
from collections import defaultdict
from itertools import chain
from typing import Optional

from qpx.converters.channel_labels import normalize_label
from qpx.converters.openms_consensus.channels import Ms1Channels, column_labels, evidence_ratios_by_run, label_state_params
from qpx.converters.openms_consensus.modifications import localization_scores, to_modifications
from qpx.converters.openms_consensus.protein_groups import ProteinGroupIndex, identification_identifier, is_decoy_accession
from qpx.converters.openms_consensus.quant_scan import quant_scan_fields
from qpx.converters.openms_consensus.runs import _run_resolver, _scan_of, column_runs
from qpx.converters.utils import DECOY_SUFFIX, canonical_accession, group_unique, mass_error_ppm, safe_float
from qpx.core.cleavage import count_missed_cleavages

_log = logging.getLogger(__name__)

# Meta values OpenMS uses for the posterior error probability, best first. "MS:1001493_score" is where
# ProteomicsLFQ's PSM FDR keeps the PEP after switching to the MS:1001493 meta value ProSE writes.
_PEP_META_KEYS = ("Posterior Error Probability_score", "PEP", "pep", "MS:1001493", "MS:1001493_score")

# Score types that mean the PeptideIdentification's primary score IS a q-value.
_QVALUE_SCORE_TYPES = ("q-value", "qvalue", "fdr")

# Hit meta values carrying the Percolator q-value when the primary score is a search score.
_QVALUE_META_KEYS = ("q-value", "MS:1001491")

# SearchParameters flag PercolatorAdapter records when its q-values are peptide-level.
_PEPTIDE_LEVEL_FDR_KEY = "Percolator:peptide_level_fdrs"


def sdrf_enzyme(sdrf_path) -> str | None:
    """First enzyme declared in the SDRF's ``comment[cleavage agent details]``.

    The SDRF is the experiment's declared ground truth and is what the DIA-NN and
    Spectronaut adapters already use, so preferring it here keeps missed-cleavage
    counts consistent across converters rather than depending on which producer
    wrote the file.
    """
    if not sdrf_path:
        return None
    from qpx.core.sdrf import SDRFHandler

    enzymes = SDRFHandler(str(sdrf_path)).get_enzymes()
    return str(enzymes[0]) if enzymes else None


def resolve_enzyme(cm, sdrf_path=None) -> str | None:
    """Enzyme to count missed cleavages against: SDRF first, consensusXML second.

    The SDRF wins because it is the declared experimental design and the other
    converters already key on it. The consensusXML ``SearchParameters`` is the
    fallback for a conversion run without an SDRF. A disagreement between the two
    is a metadata inconsistency worth surfacing — the same treatment
    :func:`check_channels_vs_sdrf` gives channel mismatches — but it is not fatal.
    """
    from_sdrf = sdrf_enzyme(sdrf_path)
    from_xml = consensus_enzyme(cm)
    if from_sdrf and from_xml and from_sdrf.strip().lower() != from_xml.strip().lower():
        _log.warning(
            "enzyme mismatch: SDRF declares %r, consensusXML SearchParameters says %r; using the SDRF for missed-cleavage counts",
            from_sdrf,
            from_xml,
        )
    return from_sdrf or from_xml


def consensus_enzyme(cm) -> str | None:
    """Digestion enzyme used for the search, or ``None`` when it is not recorded.

    Read from the consensusXML ``<SearchParameters enzyme="...">``. Needed to count
    missed cleavages, which the OpenMS path otherwise leaves null while the DIA-NN
    path populates it (bigbio/qpx#300).

    Works for both readers: the streaming map captures the attribute while parsing
    its header, and a pyopenms ConsensusMap exposes it through the protein
    identification's search parameters. ``unknown_enzyme`` counts as absent.
    """
    enzyme = getattr(cm, "_enzyme", None)
    if not enzyme:
        try:
            prots = cm.getProteinIdentifications()
            if prots:
                params = prots[0].getSearchParameters()
                digestion = getattr(params, "digestion_enzyme", None)
                if digestion is not None:
                    enzyme = digestion.getName()
        except (AttributeError, IndexError, RuntimeError):
            return None
    if not enzyme:
        return None
    enzyme = str(enzyme).strip()
    if not enzyme or enzyme.lower() in ("unknown_enzyme", "unknown", "no enzyme"):
        return None
    return enzyme


def pep_of(hit) -> float | None:
    """Posterior error probability for a PeptideHit, or ``None`` when absent."""
    for mv in _PEP_META_KEYS:
        if hit.metaValueExists(mv):
            return float(hit.getMetaValue(mv))
    return None


def qvalue_meta_of(hit) -> float | None:
    """The q-value a hit carries as a meta value (Percolator output), or ``None``."""
    for mv in _QVALUE_META_KEYS:
        if hit.metaValueExists(mv):
            return safe_float(hit.getMetaValue(mv))
    return None


def is_decoy_hit(hit) -> bool:
    """Whether a peptide/protein hit's ``target_decoy`` meta marks a decoy match.

    OpenMS writes ``target``, ``decoy`` or ``target+decoy``. Only ``decoy`` is a
    decoy: a peptide that also matches a target protein (``target+decoy``) counts
    as a target, as in OpenMS FDR estimation and filtering.
    """
    return hit.metaValueExists("target_decoy") and str(hit.getMetaValue("target_decoy")).lower() == "decoy"


def peptide_level_fdr_identifiers(cm) -> set[str]:
    """Identifiers of the identification runs whose Percolator q-values are peptide-level."""
    identifiers = set()
    for prot in cm.getProteinIdentifications():
        params = prot.getSearchParameters()
        if params.metaValueExists(_PEPTIDE_LEVEL_FDR_KEY) and str(params.getMetaValue(_PEPTIDE_LEVEL_FDR_KEY)) in (
            "1",
            "true",
            "True",
        ):
            identifiers.add(identification_identifier(prot) or "")
    return identifiers


def qvalue_of(hit, score_type: str) -> float | None:
    """Peptide-level q-value for a PeptideHit, or ``None`` when unavailable.

    quantms runs FDR before export, so the PeptideIdentification's primary score
    is usually the q-value itself — but only when ``score_type`` says so. A raw
    search-engine score must never be written to ``peptide_qvalue``: a consumer
    cannot tell the two apart once it is in the column, and a Percolator SVM
    score silently read as an FDR is worse than a null.
    """
    if str(score_type or "").lower() not in _QVALUE_SCORE_TYPES:
        return None
    return safe_float(hit.getScore())


class PeptideLevelConfidence:
    """Peptide-level Percolator confidence per identification source and peptidoform.

    With peptide-level FDR Percolator scores each peptide once: its best PSM carries the
    peptide's q-value and PEP, every other PSM of that peptide gets 1.0. Those 1.0 values
    are placeholders, not confidences: they are skipped, and a peptide whose best PSM is
    not in the map keeps a null q-value and PEP rather than 1.0.
    """

    def __init__(self, cm):
        self.identifiers = peptide_level_fdr_identifiers(cm)
        self._best: dict[tuple[str, str], tuple[float | None, float | None]] = {}

    def __bool__(self) -> bool:
        return bool(self.identifiers)

    def applies(self, pid) -> bool:
        """Whether ``pid`` comes from a peptide-level FDR run."""
        return (identification_identifier(pid) or "") in self.identifiers

    def add(self, pids) -> None:
        """Collect confidence within each source's FDR analysis, never across sources."""
        for pid in pids:
            if not self.applies(pid):
                continue
            score_type = str(pid.getScoreType() or "")
            for hit in pid.getHits():
                key = (identification_identifier(pid) or "", to_proforma(hit.getSequence()))
                hit_qvalue = qvalue_meta_of(hit)
                if hit_qvalue is None:
                    # Without a q-value meta value, a q-value score type makes the hit score the q-value.
                    hit_qvalue = qvalue_of(hit, score_type)
                pep, qvalue = self._best.get(key, (None, None))
                self._best[key] = (_min_or(pep, _scored(pep_of(hit))), _min_or(qvalue, _scored(hit_qvalue)))

    def of(self, pid, peptidoform: str) -> tuple[float | None, float | None]:
        """``(PEP, q-value)`` of the peptide's best PSM in ``pid``'s source."""
        return self._best.get((identification_identifier(pid) or "", peptidoform), (None, None))


def _scored(value: float | None) -> float | None:
    """Drop Percolator's peptide-level placeholder 1.0."""
    return None if value is None or value >= 1.0 else value


def _min_or(current: float | None, value: float | None) -> float | None:
    if value is None:
        return current
    return value if current is None else min(current, value)


def consensus_channels(cm) -> set[str]:
    """Canonical isobaric and MS1-label channels of the consensusXML maps (excludes LFQ)."""
    return set(column_labels(cm).values()) - {"LFQ"}


def check_channels_vs_sdrf(cm, sdrf_path) -> list[str]:
    """Return warnings where the consensusXML channels disagree with the SDRF.

    The consensusXML map labels are the channel identity the converter uses; the
    SDRF ``comment[label]`` set is the experiment's declared ground truth. A
    channel present in one but not the other is a metadata inconsistency worth
    surfacing (e.g. a mis-declared plex, or the wrong SDRF). Returns human-readable
    messages — empty when the two agree, or when the SDRF has no label column.
    """
    from qpx.converters.channel_labels import read_sdrf_labels

    sdrf_raw = read_sdrf_labels(sdrf_path)
    if not sdrf_raw:
        return []
    sdrf_channels = {normalize_label(v) for v in sdrf_raw} - {"LFQ"}
    cm_channels = consensus_channels(cm)
    messages: list[str] = []
    only_cm = sorted(cm_channels - sdrf_channels)
    only_sdrf = sorted(sdrf_channels - cm_channels)
    if only_cm:
        messages.append(f"channel(s) in the consensusXML but not the SDRF comment[label]: {only_cm}")
    if only_sdrf:
        messages.append(f"channel(s) in the SDRF comment[label] but not the consensusXML: {only_sdrf}")
    return messages


def to_proforma(aa_sequence) -> str:
    """Convert an OpenMS ``AASequence`` to a ProForma peptidoform string.

    OpenMS ``toUniModString()`` uses ``(UniMod:N)`` with a leading/trailing ``.``
    for terminal mods (e.g. ``.(UniMod:737)THSQEEM(UniMod:35)QHMQR``); ProForma
    uses ``[UNIMOD:N]`` and ``[..]-`` / ``-[..]`` for N-/C-terminal mods
    (``[UNIMOD:737]-THSQEEM[UNIMOD:35]QHMQR``).
    """
    s = aa_sequence.toUniModString().replace("UniMod:", "UNIMOD:")
    if "(" not in s:
        return s  # unmodified
    s = re.sub(r"^\.\(([^)]+)\)", r"[\1]-", s)  # N-terminal
    s = re.sub(r"\.\(([^)]+)\)$", r"-[\1]", s)  # C-terminal
    s = re.sub(r"\(([^)]+)\)", r"[\1]", s)  # internal residue mods
    return s


def load_consensus_map(consensusxml_path: str):
    """Parse a consensusXML into a ``ConsensusMap`` — the single parse point.

    The feature/psm/pg adapters each only *read* the map, so one loaded instance
    is shared across all three (see ``OpenMSConsensusConverter.convert``) instead
    of re-parsing the (possibly large) XML three times.
    """
    import pyopenms as oms

    cm = oms.ConsensusMap()
    oms.ConsensusXMLFile().load(str(consensusxml_path), cm)
    return cm


def _pid_scans(pid) -> list[int]:
    """Scan numbers parsed from one identification's spectrum reference.

    Uses the parser of :mod:`runs` that the psm view uses, so feature.scan and
    psm.scan are produced by the same logic, including all native ID components
    and the deterministic surrogate fallback.
    """
    ref = pid.getSpectrumReference() if hasattr(pid, "getSpectrumReference") else ""
    if not ref and pid.metaValueExists("spectrum_reference"):
        ref = pid.getMetaValue("spectrum_reference")
    return _scan_of(ref)


def _pid_run(pid, map_info: dict[int, tuple[str, str]], cf_runs: Optional[set[str]] = None, resolve_run=None) -> str | None:
    """Resolve one identification to the run that produced it."""
    if resolve_run is not None:
        return resolve_run(pid, cf_runs)
    pid_run = None
    if pid.metaValueExists("map_index"):
        pid_run = map_info.get(int(pid.getMetaValue("map_index")), (None, None))[0]
    if pid_run is None and cf_runs and len(cf_runs) == 1:
        pid_run = next(iter(cf_runs))
    if pid_run is None:
        runs_in_map = {info[0] for info in map_info.values()}
        if len(runs_in_map) == 1:
            pid_run = next(iter(runs_in_map))
    return pid_run


def _scan_by_run(
    pids, map_info: dict[int, tuple[str, str]], cf_runs: Optional[set[str]] = None, resolve_run=None
) -> dict[str, list[int]]:
    """Attribute each identification's scan(s) to its own run.

    The shared PSM resolver handles map indices, single-run features and merged
    run order from ``spectra_data``. Without it, only ``map_index`` or a sole
    feature/map run can establish the origin.
    """
    scan_by_run: dict[str, list[int]] = {}
    seen: dict[str, set[tuple[int, ...]]] = {}
    for pid in pids:
        scans = _pid_scans(pid)
        if not scans:
            continue
        pid_run = _pid_run(pid, map_info, cf_runs, resolve_run)
        if pid_run is not None and tuple(scans) not in seen.setdefault(pid_run, set()):
            seen[pid_run].add(tuple(scans))
            scan_by_run.setdefault(pid_run, []).extend(scans)
    return scan_by_run


def _confidence_by_run(
    pids,
    map_info: dict[int, tuple[str, str]],
    cf_runs: Optional[set[str]] = None,
    resolve_run=None,
    confidence: Optional[PeptideLevelConfidence] = None,
) -> dict[str, tuple[float | None, float | None]]:
    """Return the first identification's PEP and q-value for each run."""
    confidence_by_run: dict[str, tuple[float | None, float | None]] = {}
    for pid in pids:
        hits = pid.getHits()
        pid_run = _pid_run(pid, map_info, cf_runs, resolve_run)
        if not hits or pid_run is None or pid_run in confidence_by_run:
            continue
        hit = hits[0]
        score_type = str(pid.getScoreType() or "")
        if confidence is not None and confidence.applies(pid):
            confidence_by_run[pid_run] = confidence.of(pid, to_proforma(hit.getSequence()))
        else:
            confidence_by_run[pid_run] = (pep_of(hit), qvalue_of(hit, score_type))
    return confidence_by_run


def _group_subfeatures_by_run(cf, map_info: dict[int, tuple[str, str]]) -> dict[str, dict]:
    """Group a consensus feature's sub-feature intensities by run.

    For isobaric and MS1-labelled, one run carries several channel maps; for
    label-free, one map == one run. One entry per label — if a channel is linked
    twice, keep the max rather than emit it twice (which would double-count
    downstream). ``rt`` and ``mz`` come from the run's first element in map order,
    the lightest measured partner of an MS1-label multiplet; an isobaric element's
    m/z is its reporter ion's.
    """
    by_run: dict[str, dict] = {}
    for sub in cf.getFeatureList():
        intensity = float(sub.getIntensity())
        if intensity <= 0:
            continue
        run, label = map_info.get(sub.getMapIndex(), (None, None))
        if run is None:
            continue
        entry = by_run.setdefault(run, {"rt": float(sub.getRT()), "mz": float(sub.getMZ()), "labels": {}, "channels": {}})
        if intensity > entry["labels"].get(label, 0.0):
            entry["channels"][label] = {"label": label, "mz": float(sub.getMZ()), "rt": float(sub.getRT())}
        entry["labels"][label] = max(entry["labels"].get(label, 0.0), intensity)
    return by_run


def consensus_features_to_records(
    consensusxml_path: str | None = None, cm=None, group_map=None, sdrf_path=None, group_meta=None
) -> list[dict]:
    """Return QPX feature record dicts extracted from a consensusXML.

    Pass either ``consensusxml_path`` (loaded here) or an already-loaded ``cm``.
    ``sdrf_path`` is optional and only supplies the digestion enzyme for
    ``missed_cleavages``; without it the enzyme falls back to the consensusXML
    ``SearchParameters``.

    ``group_map`` accepts the index from ``pg_adapter.protein_group_maps`` or a
    legacy accession -> membership dict. Resolved groups carry the pg view's
    leader and full membership; unresolved groups and annotations stay null.
    Without a group, a sole protein evidence may still supply the anchor.
    """
    cm = cm if cm is not None else load_consensus_map(consensusxml_path)
    map_info = feature_map_info(cm)
    if isinstance(group_map, dict):
        group_map = ProteinGroupIndex.from_groups(group_map.values())
    # Resolve the enzyme once, as the converter does, so this public entry point
    # reports missed_cleavages too. Without it a caller of the library API got a
    # null column while the same data through the CLI got a value.
    enzyme = resolve_enzyme(cm, sdrf_path)
    resolve_run = _run_resolver(cm)
    removed, confidence = identification_context(cm)
    ms1 = Ms1Channels(cm, column_runs(cm))
    records: list[dict] = []
    for cf in cm:
        records.extend(
            feature_records_for_cf(
                cf,
                map_info,
                group_map,
                enzyme=enzyme,
                group_meta=group_meta,
                resolve_run=resolve_run,
                removed_pids=removed_same_peptide_ids(cf, removed),
                confidence=confidence,
                ms1=ms1,
            )
        )
    return records


def feature_map_info(cm) -> dict[int, tuple[str, str]]:
    """Map index -> (run_file_name, label) from the consensusXML column headers.

    Label comes from the map labels themselves (see :func:`column_labels`) —
    experiment_type is unreliable (quantms writes "label-free" for TMT).
    """
    runs = column_runs(cm)
    return {idx: (runs[idx], label) for idx, label in column_labels(cm).items()}


def _group_specificity(accessions, group, group_map) -> tuple[bool | None, bool | None]:
    """``unique`` and ``is_group_unique`` of evidence on *accessions* in its resolved *group*.

    It is specific to the group when none of its proteins is in another group of the whole consensusXML; a run's
    own inference resolves the group but may place an evidence protein in no group of its own. Proteins count
    as distinct accessions.
    """
    if not group:
        return None, None
    specific = group_unique(accessions, group, group_map.by_accession)
    one_protein = len(group) == 1 and len({canonical_accession(acc) for acc in accessions}) == 1
    return one_protein and specific is not False, specific


def _evidence_accessions(hit) -> set[str]:
    """The proteins of *hit*'s evidence; a target hit (``target+decoy`` included) does not come from its decoys."""
    accessions = {ev.getProteinAccession() for ev in hit.getPeptideEvidences()}
    accessions = {acc.decode() if isinstance(acc, bytes) else acc for acc in accessions if acc}
    if is_decoy_hit(hit):
        return accessions
    return {acc for acc in accessions if not is_decoy_accession(acc) and not DECOY_SUFFIX.search(acc)}


def _protein_group_fields(pid, group_map, group_meta) -> dict:
    """Attach metadata only after resolving the identification's protein group."""
    accessions = _evidence_accessions(pid.getHits()[0])
    group = group_map.resolve(accessions, identification_identifier(pid)) if group_map is not None else None
    qvalue, genes = (group_meta or {}).get(group, (None, None)) if group else (None, None)
    unique, specific = _group_specificity(accessions, group, group_map)
    return {
        "anchor_protein": canonical_accession(group[0] if group else (next(iter(accessions)) if len(accessions) == 1 else None)),
        "pg_accessions": [
            {"accession": canonical_accession(a), "start": None, "end": None, "pre": None, "post": None} for a in group
        ]
        if group
        else None,
        "unique": unique,
        "is_group_unique": specific,
        "pg_global_qvalue": qvalue,
        "gg_accessions": genes,
        "gg_names": genes,
    }


def _merge_protein_fields(previous: dict, current: dict) -> dict:
    """Keep a shared group and take the conservative value of each specificity flag."""
    if previous == current:
        return previous
    specificity = ("unique", "is_group_unique")
    if any(previous[name] != current[name] for name in previous if name not in specificity):
        return dict.fromkeys(previous)
    merged = previous.copy()
    for name in specificity:
        values = (previous[name], current[name])
        merged[name] = False if False in values else True if all(values) else None
    return merged


def _protein_groups_by_run(pids, map_info, cf_runs, group_map, group_meta, resolve_run=None) -> dict[str, dict]:
    """Use each run's own identification; conflicting assignments stay unknown."""
    by_run: dict[str, dict] = {}
    sequence = pids[0].getHits()[0].getSequence()
    for pid in pids:
        hits = pid.getHits()
        run = _pid_run(pid, map_info, cf_runs, resolve_run)
        if run is None or not hits:
            continue
        fields = _protein_group_fields(pid, group_map, group_meta)
        if hits[0].getSequence() != sequence:
            fields = dict.fromkeys(fields)
        by_run[run] = _merge_protein_fields(by_run[run], fields) if run in by_run else fields
    return by_run


def _peptide_positions(hit) -> set[tuple[str, int, int]]:
    """Preserve observed peptide-to-protein mappings in QPX's 1-based coordinates."""
    positions: set[tuple[str, int, int]] = set()
    for evidence in hit.getPeptideEvidences():
        accession = evidence.getProteinAccession()
        accession = canonical_accession(accession.decode() if isinstance(accession, bytes) else accession)
        start, end = evidence.getStart(), evidence.getEnd()
        if accession and 0 <= start <= end:
            positions.add((accession, start + 1, end + 1))
    return positions


def _feature_evidence_by_run(pids, map_info, cf_runs, resolve_run):
    """Collect evidence once per consensus feature; identifications of no known run are under ``None``."""
    sequence = pids[0].getHits()[0].getSequence()
    by_run: dict[str, dict] = {}
    all_positions: set[tuple[str, int, int]] = set()
    for pid in pids:
        hits = pid.getHits()
        if not hits:
            continue
        matches = hits[0].getSequence() == sequence
        positions = _peptide_positions(hits[0]) if matches else set()
        all_positions.update(positions)
        run = _pid_run(pid, map_info, cf_runs, resolve_run)
        evidence = by_run.setdefault(run, {"consistent": True, "has_spectrum": False, "positions": set()})
        evidence["consistent"] = evidence["consistent"] and matches
        evidence["has_spectrum"] = evidence["has_spectrum"] or bool(_pid_scans(pid))
        evidence["positions"].update(positions)
    return by_run, all_positions


def _feature_identification_fields(run, protein_fields, evidence_by_run, all_positions) -> dict:
    """Record direct identification origins and the peptide's protein positions.

    A resolved group keeps positions on its own members. A peptide whose evidence
    spans several inferred groups has no group (assigning one would be a guess),
    but its coordinates on each evidence protein are recorded facts, and every
    ``pg_positions`` entry names its own protein — so they are all kept rather
    than dropped with the group.
    """
    evidence = evidence_by_run.get(run, {"consistent": False, "has_spectrum": False, "positions": all_positions})
    if run in evidence_by_run and not evidence["consistent"]:
        return {"id_run_file_name": None, "identification_type": None, "pg_positions": None}
    members = {entry["accession"] for entry in protein_fields.get("pg_accessions") or []}
    positions = [
        {"protein_accession": acc, "start": start, "end": end}
        for acc, start, end in sorted(evidence["positions"])
        if not members or acc in members
    ]
    direct = evidence["consistent"] and evidence["has_spectrum"]
    # A run without identifications of its own was matched in, unless one has no known run.
    transferred = run not in evidence_by_run and None not in evidence_by_run
    return {
        "id_run_file_name": run if direct else None,
        "identification_type": "direct" if direct else "transferred" if transferred else None,
        "pg_positions": positions or None,
    }


# IDConflictResolver moves the identifications it drops from a consensus feature to
# the unassigned list and records the feature's unique id under this meta value.
_RESOLVED_FROM_KEY = "feature_id"


def _cf_unique_id(cf) -> str | None:
    uid = cf.getUniqueId()
    return str(uid) if uid else None


def removed_identifications_index(unassigned_pids) -> dict[str, list]:
    """Unassigned identifications IDConflictResolver removed, keyed by consensus feature unique id."""
    index: dict[str, list] = {}
    for pid in unassigned_pids:
        if not pid.metaValueExists(_RESOLVED_FROM_KEY):
            continue
        uid = str(pid.getMetaValue(_RESOLVED_FROM_KEY))
        if uid.isdigit():
            index.setdefault(uid, []).append(pid)
    return index


def identification_context(cm) -> tuple[dict[str, list], PeptideLevelConfidence]:
    """Collect recovered IDs and source-scoped confidence in one complete traversal.

    Unassigned IDs may precede or follow the features. Only IDs carrying a
    resolver feature reference are retained; ordinary unassigned PSMs are read
    again during output instead of keeping all of them in memory.
    """
    removed: dict[str, list] = {}
    confidence = PeptideLevelConfidence(cm)
    if hasattr(cm, "iter_identifications"):
        entries = cm.iter_identifications(include_assigned=bool(confidence))
    else:
        assigned = (pid for cf in cm for pid in cf.getPeptideIdentifications()) if confidence else ()
        entries = chain(
            (("assigned", pid) for pid in assigned),
            (("unassigned", pid) for pid in cm.getUnassignedPeptideIdentifications()),
        )
    for kind, pid in entries:
        if confidence:
            confidence.add([pid])
        if kind == "unassigned":
            for uid, recovered in removed_identifications_index([pid]).items():
                removed.setdefault(uid, []).extend(recovered)
    return removed, confidence


def _same_peptide(pid, sequence) -> bool:
    hits = pid.getHits()
    return bool(hits) and hits[0].getSequence() == sequence


def removed_same_peptide_ids(cf, removed_index) -> list:
    """Identifications removed from ``cf`` that name the peptide it kept; conflicting ones stay unassigned."""
    if not removed_index:
        return []
    pids = cf.getPeptideIdentifications()
    uid = _cf_unique_id(cf)
    if not pids or not pids[0].getHits() or uid is None:
        return []
    sequence = pids[0].getHits()[0].getSequence()
    return [pid for pid in removed_index.pop(uid, []) if _same_peptide(pid, sequence)]


def _best_first(pids) -> list:
    def key(pid):
        score = float(pid.getHits()[0].getScore())
        return -score if pid.isHigherScoreBetter() else score

    return sorted(pids, key=key)


def _best_removed_per_run(pids, removed, map_info, cf_runs, resolve_run) -> list:
    """Best removed identification of each run not already identified by a kept one."""
    covered = {_pid_run(pid, map_info, cf_runs, resolve_run) for pid in pids}
    best: list = []
    for pid in _best_first(removed):
        run = _pid_run(pid, map_info, cf_runs, resolve_run)
        if run is not None and run not in covered:
            covered.add(run)
            best.append(pid)
    return best


def _feature_peptide_fields(cf, hit, enzyme, seq_obj=None) -> dict:
    """Build peptide, precursor and localisation fields from the supplied sequence or the hit's."""
    seq_obj = hit.getSequence() if seq_obj is None else seq_obj
    peptidoform = to_proforma(seq_obj)
    sequence = seq_obj.toUnmodifiedString()
    additional_scores, site_scores = localization_scores(hit)
    modifications = to_modifications(seq_obj, site_scores)
    charge = int(cf.getCharge() or hit.getCharge() or 0)
    is_decoy = is_decoy_hit(hit)
    streamed_consensus_rt = getattr(cf, "consensus_rt", None)
    consensus_rt = float(cf.getRT() if streamed_consensus_rt is None else streamed_consensus_rt)
    calculated_mz = float(seq_obj.getMZ(charge)) if charge else None
    # Missed cleavages are a property of the peptide and the search enzyme, both
    # of which are in hand; the DIA-NN path already reports them (bigbio/qpx#300).
    missed = count_missed_cleavages(sequence, enzyme) if enzyme else None

    return {
        "sequence": sequence,
        "peptidoform": peptidoform,
        "modifications": modifications,
        "charge": charge,
        "is_decoy": is_decoy,
        "calculated_mz": calculated_mz,
        "missed_cleavages": missed,
        "consensus_rt": consensus_rt,
        "additional_scores": additional_scores,
    }


def _identified_labels_by_run(pids, map_info, cf_runs, resolve_run, ms1) -> dict[str, list[str]]:
    """Per run, the labels whose partner was identified by MS/MS, lightest first."""
    identified: dict[str, set[str]] = defaultdict(set)
    for pid in pids:
        run = _pid_run(pid, map_info, cf_runs, resolve_run)
        for hit in pid.getHits():
            label = ms1.identified_label(pid, hit, run)
            if label:
                identified[run].add(label)
    return {run: [label for label in ms1.run_labels(run) if label in labels] for run, labels in identified.items()}


def _run_mz_fields(calculated_mz: float | None, mz: float) -> dict:
    """A run's precursor m/z as ``observed_mz``, unless it is the theoretical m/z.

    A sub-feature that OpenMS placed at the peptide's theoretical m/z holds no
    measurement. The comparison is made in double precision, before ``observed_mz``
    is stored as float32.
    """
    if calculated_mz is not None and math.isclose(mz, calculated_mz, rel_tol=1e-12):
        return {"observed_mz": None, "mass_error_ppm": None}
    return {"observed_mz": mz, "mass_error_ppm": mass_error_ppm(calculated_mz, mz)}


def _multiplet_fields(record: dict, entry: dict, lightest: str | None) -> dict:
    """Position of an MS1-label multiplet row: its lightest measured partner.

    ``calculated_mz`` is the run's lightest partner's, including any label, so a
    mass error exists only when that channel is measured.
    """
    measured_lightest = next(iter(entry["labels"]), None) == lightest
    return {
        "observed_mz": entry["mz"],
        "mass_error_ppm": mass_error_ppm(record["calculated_mz"], entry["mz"]) if measured_lightest else None,
    }


def _precursor_mz(cf, entry: dict, ms1) -> float:
    """The m/z of a run's precursor: isobaric elements sit at their reporter ions, the consensus feature at the precursor."""
    return entry["mz"] if ms1 or "LFQ" in entry["labels"] else float(cf.getMZ())


def feature_records_for_cf(
    cf,
    map_info: dict[int, tuple[str, str]],
    group_map=None,
    enzyme=None,
    group_meta=None,
    resolve_run=None,
    removed_pids=None,
    confidence=None,
    ms1=None,
) -> list[dict]:
    """Feature records for one consensus feature (one per run, channels as intensities).

    ``pg_accessions`` carries the full protein-group membership; the feature->pg
    association is computed on read via the ``Dataset`` softlink (bigbio/qpx#269),
    so ``pg_ids`` is left unset here. ``removed_pids`` are same-peptide
    identifications IDConflictResolver dropped from this feature; the best one of
    each run without a kept identification supplies that run's scan and confidence.
    ``ms1`` (:class:`Ms1Channels`) adds the multiplet fields of MS1-labelled input.
    """
    pids = cf.getPeptideIdentifications()
    if not pids or not pids[0].getHits():
        return []
    by_run = _group_subfeatures_by_run(cf, map_info)
    cf_runs = set(by_run)
    if removed_pids:
        pids = list(pids) + _best_removed_per_run(pids, removed_pids, map_info, cf_runs, resolve_run)
    scan_by_run = _scan_by_run(pids, map_info, cf_runs=cf_runs, resolve_run=resolve_run)
    confidence_by_run = _confidence_by_run(pids, map_info, cf_runs=cf_runs, resolve_run=resolve_run, confidence=confidence)
    evidence_by_run, all_positions = _feature_evidence_by_run(pids, map_info, cf_runs, resolve_run)
    hit = pids[0].getHits()[0]
    peptide_fields = _feature_peptide_fields(cf, hit, enzyme)
    protein_fields = _protein_group_fields(pids[0], group_map, group_meta)
    protein_fields_by_run = _protein_groups_by_run(pids, map_info, cf_runs, group_map, group_meta, resolve_run=resolve_run)
    for fields in protein_fields_by_run.values():
        protein_fields = _merge_protein_fields(protein_fields, fields)
    identified = _identified_labels_by_run(pids, map_info, cf_runs, resolve_run, ms1) if ms1 else {}
    ratios = evidence_ratios_by_run(cf, ms1) if ms1 else {}
    scan_fields = quant_scan_fields(cf)
    records: list[dict] = []
    for run, entry in by_run.items():
        intensities = [{"label": label, "intensity": inten} for label, inten in entry["labels"].items()]
        posterior_error_probability, peptide_qvalue = confidence_by_run.get(run, (None, None))
        run_protein_fields = protein_fields_by_run.get(run, protein_fields)
        record = {
            **peptide_fields,
            "run_file_name": run,
            "scan": scan_by_run.get(run, []),
            "rt": entry["rt"],
            **_run_mz_fields(peptide_fields["calculated_mz"], _precursor_mz(cf, entry, ms1)),
            "intensities": intensities,
            "posterior_error_probability": posterior_error_probability,
            "peptide_qvalue": peptide_qvalue,
            **run_protein_fields,
            **_feature_identification_fields(run, run_protein_fields, evidence_by_run, all_positions),
            **scan_fields,
        }
        if ms1:
            lightest = next(iter(ms1.run_labels(run)), None)
            seq_obj = ms1.lightest_sequence(hit, run)
            if seq_obj is not None:
                record.update(_feature_peptide_fields(cf, hit, enzyme, seq_obj))
            record.update(_multiplet_fields(record, entry, lightest))
            record["identified_labels"] = identified.get(run)
            record["channel_details"] = [entry["channels"][label] for label in sorted(entry["channels"])]
            record["additional_intensities"] = ratios.get(run)
            record["cv_params"] = label_state_params(hit)
        records.append(record)
    return records
