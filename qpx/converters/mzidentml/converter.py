"""MzIdentML full-dataset converter.

Orchestrates production of a complete QPX dataset directory from an
mzIdentML file and optional MGF spectra file.  Composes the existing
:class:`MzIdentMLPsmAdapter` for PSM extraction and adds pepmap,
provenance, ontology, and dataset metadata structures.
"""

from __future__ import annotations

import logging
from itertools import chain
from pathlib import Path

from qpx._version import __version__
from qpx.converters.mzidentml.document import MzidDocument, is_true, stream_results
from qpx.converters.mzidentml.mgf_parser import MgfSpectraIndex
from qpx.converters.mzidentml.pg_adapter import MzIdentMLPgAdapter
from qpx.converters.mzidentml.psm_adapter import MzIdentMLPsmAdapter, modification_identity_param
from qpx.converters.mzidentml.psm_records import declare_scan_format, scan_schemes
from qpx.converters.orchestrator import BaseOrchestrator
from qpx.core.engine import set_command_resources
from qpx.core.files import decompressed_sizes, run_file_stem
from qpx.core.memory import DUCKDB_FLOOR, MemoryLimit, active_limit, megabytes
from qpx.core.scores import field_ontology_entries, score_ontology_entries
from qpx.core.threads import command_cpus
from qpx.writers.pepmap import PepMapWriter
from qpx.writers.psm import PsmWriter

logger = logging.getLogger(__name__)

# Memory an mzIdentML conversion holds beside DuckDB, from runs with 256MiB for DuckDB on two threads,
# 167MB at the start: a part per byte before the first spectrum identification result, where the sequences,
# modifications and peptide evidence it keeps whole are, and one per byte of the file, decompressed.
# PXD033330, PXD053176, PXD058253, PXD052929, PXD054797 (two files), PXD056910, PXD033333 and PXD058551,
# of 0.1 to 1.1 GB, peaked at 1.02, 0.93, 0.93, 1.01, 2.23, 2.85, 1.14, 1.67 and 4.78 GB, 1 to 22% below these.
# Thirteen files of 1 to 51MB peaked at 0.29 to 0.53GB, 17 to 54% below, and PXD021417, of 226MB, nine
# tenths of them spectrum identification results, at 0.61GB, 52% below.
_CONVERSION_BYTES_PER_HEADER_BYTE = 7.3
_CONVERSION_BYTES_PER_BYTE = 2.3

# Indexing an MGF file, per byte of it decompressed, and keeping its peaks, a fixed part and a part per
# byte. PXD054720 F001234 peaked at 0.44GB alone, at 0.45GB with its MGF file of 63MB indexed and 0.67GB with
# its peaks kept, and at 0.48GB and 1.25GB with an MGF file of 474MB of another dataset.
_MGF_BYTES_PER_BYTE = 0.4
_MGF_PEAKS_BYTES = 130_000_000
_MGF_PEAKS_BYTES_PER_BYTE = 1.5


def _fit_to_limit(mzid_path: Path, mgf_path: str | Path | None, include_spectra: bool) -> None:
    """Under a --max-memory, give DuckDB the memory that an estimate of the command's peak leaves of it, for the mzIdentML file and the MGF file.

    Raises MemoryLimitExceeded, with the limit the input needs, when the estimate with DuckDB at its
    floor passes the limit less its reserve; the connections the command opens after this get the same.
    """
    limit = active_limit()
    if limit is None:
        return
    with limit.deferred():
        _fit_mzid(mzid_path, mgf_path, include_spectra, limit)


def _fit_mzid(mzid_path: Path, mgf_path: str | Path | None, include_spectra: bool, limit: MemoryLimit) -> None:
    """:func:`_fit_to_limit` under *limit*."""
    header, size = decompressed_sizes(mzid_path, b"SpectrumIdentificationResult")
    conversion = _CONVERSION_BYTES_PER_HEADER_BYTE * header + _CONVERSION_BYTES_PER_BYTE * size
    if mgf_path is not None:
        mgf = decompressed_sizes(mgf_path)[1]
        conversion += _MGF_BYTES_PER_BYTE * mgf
        if include_spectra:
            conversion += _MGF_PEAKS_BYTES + _MGF_PEAKS_BYTES_PER_BYTE * mgf

    def peak(share: int) -> int:
        return share + int(conversion)

    limit.require(peak(DUCKDB_FLOOR))
    share = limit.share(peak)
    threads = limit.duckdb_threads(share, command_cpus())
    set_command_resources(f"{share}B", threads)
    logger.info(
        "Under --max-memory %s, DuckDB gets %s on %d threads for the mzIdentML file", limit.text, megabytes(share), threads
    )


class MzIdentMLConverter(BaseOrchestrator):
    """Convert mzIdentML (+ optional MGF) to a complete QPX dataset."""

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def convert(
        self,
        mzid_path: str | Path,
        output_folder: str | Path,
        output_prefix: str = "mzidentml",
        mgf_path: str | Path | None = None,
        include_spectra: bool = False,
        project_accession: str | None = None,
        rank1_only: bool = False,
    ) -> Path:
        """Convert mzIdentML to QPX dataset.

        Args:
            mzid_path: Path to ``.mzid`` or ``.mzid.gz`` file.
            output_folder: Directory for output files.
            output_prefix: File prefix (e.g. ``"PXD054720"``).
            mgf_path: Optional MGF file. ``index=N`` spectrum references become
                the scan numbers it records, so ``psm.scan`` holds scan numbers.
            include_spectra: If ``True`` and *mgf_path* given, attach
                spectra arrays to PSM records.
            project_accession: PRIDE / ProteomeXchange accession.
            rank1_only: Keep only the first-ranked hit of each spectrum.

        Returns:
            Path to *output_folder*.
        """
        mzid_path = Path(mzid_path)
        output_folder = Path(output_folder)
        output_folder.mkdir(parents=True, exist_ok=True)

        _fit_to_limit(mzid_path, mgf_path, include_spectra)

        # 1. Stream the file once: PSM records in batches, the other sections in one tree
        document = MzidDocument()
        adapter = MzIdentMLPsmAdapter()
        try:
            batches = (records for records in adapter.iter_psm_batches(mzid_path, document, rank1_only) if records)
            first = next(batches, None)
            if first is None:
                logger.warning("No PSM records produced from %s", mzid_path)
                return output_folder

            # 2. Resolve spectrum references through the MGF, optionally with its peaks
            mgf_index = None
            if mgf_path is not None:
                mgf_index = MgfSpectraIndex(mgf_path, keep_peaks=include_spectra)
            runs = len(adapter.parsed["spectra_data"])

            # 3. Write the PSMs, tracking scores for ontology generation
            pepforms = self._write_psms(chain([first], batches), adapter, mgf_index, runs, output_folder, output_prefix)
        finally:
            adapter.close()
        discovered_scores = adapter.get_discovered_scores()

        self._write_other_core_views(pepforms, adapter.parsed, document, mzid_path, output_folder, output_prefix)

        # 7. Write provenance parquet
        provenance_records = self._provenance_records(document.root, document.ns)
        self._write_provenance(output_folder, output_prefix, provenance_records)

        # 8. Write ontology parquet
        ontology_entries = score_ontology_entries(discovered_scores, view="psm")
        ontology_entries.extend(field_ontology_entries(view="psm"))
        self._write_ontology(output_folder, output_prefix, ontology_entries)

        # 9. Write dataset metadata parquet
        sw_name = None
        sw_version = None
        if provenance_records:
            sw_name = provenance_records[0].get("tool_name")
            sw_version = provenance_records[0].get("tool_version")
        self._write_dataset(
            output_folder,
            output_prefix,
            project_accession,
            software_name=sw_name or "qpx",
            software_version=sw_version or __version__,
            provenance_records=provenance_records,
        )

        return output_folder

    def _write_psms(self, batches, adapter, mgf_index, runs, output_folder, output_prefix) -> dict:
        """Write the PSM view; returns the peptidoforms seen, for the peptide map."""
        psm_path = output_folder / f"{output_prefix}.psm.parquet"
        pepforms: dict[str, dict] = {}
        formats: set = set()
        total = 0
        with PsmWriter(psm_path, creator="mzidentml") as writer:
            for records in batches:
                if mgf_index is not None:
                    self._attach_spectra(records, mgf_index, runs)
                adapter._track_scores(records)
                formats |= scan_schemes(records)
                self._collect_pepforms(records, pepforms)
                writer.write_batch(records)
                total += len(records)
            declare_scan_format(writer, formats)
            if mgf_index is not None and mgf_index.keep_peaks:
                writer.add_footer_metadata({b"spectrum_content": b"all_peaks"})
        logger.info("Wrote %d PSMs to %s", total, psm_path)
        return pepforms

    def _write_other_core_views(self, pepforms, parsed, document, mzid_path, output_folder, output_prefix) -> None:
        """Write the protein-group and peptide-map views."""
        # 5. Write pg (protein groups) parquet
        pg_path = output_folder / f"{output_prefix}.pg.parquet"
        with MzIdentMLPgAdapter() as pg_adapter:
            pg_adapter.convert(mzid_path=mzid_path, output_path=pg_path, creator="mzidentml", document=document)

        # 6. Write pepmap parquet
        pepmap_path = output_folder / f"{output_prefix}.pepmap.parquet"
        pepmap_records = self._build_pepmap(pepforms, parsed["peptide_evidence"], parsed["peptides"], parsed["db_sequences"])
        if pepmap_records:
            with PepMapWriter(pepmap_path, creator="mzidentml") as writer:
                writer.write_batch(pepmap_records)
            logger.info("Wrote %d pepmap entries to %s", len(pepmap_records), pepmap_path)

    # ------------------------------------------------------------------
    # Spectra attachment
    # ------------------------------------------------------------------

    @staticmethod
    def _attach_spectra(records: list[dict], mgf_index: MgfSpectraIndex, runs: int = 1) -> list[dict]:
        """Turn index references of matching PSM records into scan numbers and attach peaks and RT from MGF.

        An MGF holds one run: in a file that searched several, only that run's records match it.
        """
        mgf_run = run_file_stem(str(mgf_index.path))
        matched_by_scan = 0
        matched_by_index = 0
        for rec in records:
            scans = rec.get("scan") or []
            if not scans or (runs > 1 and rec.get("run_file_name") != mgf_run):
                continue
            scheme = rec.get("_spectrum_id_scheme")
            if scheme == "nativeId":
                # An MGF records one scan number, which does not tell apart the spectra a multi-part native ID names.
                continue
            value = scans[0]
            # Honour the nativeID scheme: an ``index=`` value is a 0-based file
            # position, NOT a scan number. Looking it up by scan number would
            # match an unrelated spectrum whose ``SCANS=`` equals the index and
            # attach the wrong peaks/RT. A ``scan=`` value must never be treated
            # as an index either — use the lookup that matches the scheme only.
            if scheme == "index":
                spectrum = mgf_index.get_spectrum_by_index(value)
                if spectrum is not None:
                    matched_by_index += 1
            else:
                # "scan" (or a legacy record without a recorded scheme)
                spectrum = mgf_index.get_spectrum(value)
                if spectrum is not None:
                    matched_by_scan += 1

            if spectrum is not None:
                if scheme == "index" and spectrum["scan"] is not None:
                    rec["scan"] = [spectrum["scan"]]
                    rec["_spectrum_id_scheme"] = "scan"
                rec["mz_array"] = spectrum["mz_array"]
                rec["intensity_array"] = spectrum["intensity_array"]
                # Fill RT from MGF only if not already set from mzIdentML
                if rec.get("rt") is None and spectrum.get("rt") is not None:
                    rec["rt"] = spectrum["rt"]

        total_matched = matched_by_scan + matched_by_index
        logger.debug(
            "Attached spectra to %d / %d PSMs from MGF index (%d spectra, %d by scan, %d by index)",
            total_matched,
            len(records),
            len(mgf_index),
            matched_by_scan,
            matched_by_index,
        )
        return records

    # ------------------------------------------------------------------
    # Pepmap construction
    # ------------------------------------------------------------------

    @staticmethod
    def _collect_pepforms(records: list[dict], pepforms: dict[str, dict]) -> None:
        """Group PSM records by peptidoform, adding to *pepforms*."""
        for psm in records:
            seq = psm.get("sequence", "")
            pf = psm.get("peptidoform", seq)
            if not seq:
                continue
            if pf not in pepforms:
                pepforms[pf] = {"sequence": seq, "proteins": set()}
            for prot in psm.get("protein_accessions") or []:
                pepforms[pf]["proteins"].add(prot)

    @staticmethod
    def _build_pepmap(
        pepform_data: dict[str, dict],
        pep_evidence: dict[str, dict],
        peptides: dict[str, dict],
        db_sequences: dict[str, str],
    ) -> list[dict]:
        """Build deduplicated peptide-to-protein map from the grouped peptidoforms.

        Per-protein positional info (start, end, pre, post) comes from PeptideEvidence.
        """
        # Step 1: Build (sequence, protein) -> position lookup from PeptideEvidence
        position_lookup = MzIdentMLConverter._peptide_positions(pep_evidence, peptides, db_sequences)

        # Step 3: Build pepmap records with pg_accessions structs
        pepmap_records: list[dict] = []
        for pf, data in pepform_data.items():
            seq = data["sequence"]
            proteins = data["proteins"]
            pg_accessions = []
            for prot in sorted(proteins):
                pos = position_lookup.get((seq, prot), {})
                pg_accessions.append(
                    {
                        "accession": prot,
                        "start": pos.get("start"),
                        "end": pos.get("end"),
                        "pre": pos.get("pre"),
                        "post": pos.get("post"),
                    }
                )
            pepmap_records.append(
                {
                    "sequence": seq,
                    "peptidoform": pf,
                    "pg_accessions": pg_accessions or None,
                    "is_unique": len(proteins) == 1,
                }
            )

        return pepmap_records

    @staticmethod
    def _peptide_positions(pep_evidence, peptides, db_sequences) -> dict:
        """Index the first observed position for each sequence and protein."""
        position_lookup: dict[tuple[str, str], dict] = {}
        for pe in pep_evidence.values():
            pep_data = peptides.get(pe.get("peptide_ref", ""), {})
            seq = pep_data.get("sequence", "")
            acc = db_sequences.get(pe.get("db_ref", ""), "")
            if seq and acc and (seq, acc) not in position_lookup:
                position_lookup[(seq, acc)] = {
                    "start": pe.get("start"),
                    "end": pe.get("end"),
                    "pre": pe.get("pre"),
                    "post": pe.get("post"),
                }

        return position_lookup

    # ------------------------------------------------------------------
    # Provenance extraction
    # ------------------------------------------------------------------

    @staticmethod
    def _protocol_parameters(sip, ns: str) -> list[dict]:
        """Collect search enzyme and fixed/variable modification parameters."""
        params: list[dict] = []

        # Enzyme(s)
        for enzyme in sip.iter(f"{{{ns}}}Enzyme"):
            enzyme_name_el = enzyme.find(f"{{{ns}}}EnzymeName")
            if enzyme_name_el is not None:
                cv = enzyme_name_el.find(f"{{{ns}}}cvParam")
                name = cv.get("name", "") if cv is not None else ""
            else:
                name = enzyme.get("name", "")
            if name:
                params.append({"key": "enzyme", "value": name})

        # Modifications (fixed and variable)
        for mod in sip.iter(f"{{{ns}}}SearchModification"):
            fixed = is_true(mod.get("fixedMod", "false"))
            residues = mod.get("residues", "").strip()
            cv = modification_identity_param(mod, ns)
            mod_name = cv.get("name", "") if cv is not None else ""
            if mod_name:
                label = "fixed_mod" if fixed else "variable_mod"
                value = f"{mod_name} ({residues})" if residues else mod_name
                params.append({"key": label, "value": value})

        return params

    @staticmethod
    def _build_provenance(mzid_path: str | Path) -> list[dict]:
        """Extract processing provenance from an mzIdentML file."""
        document = MzidDocument()
        for _ in stream_results(mzid_path, document):
            document.release_sequences()
        return MzIdentMLConverter._provenance_records(document.root, document.ns)

    @staticmethod
    def _provenance_records(root, ns: str) -> list[dict]:
        """Extract processing provenance from the AnalysisSoftware elements of an mzIdentML tree."""
        provenance_records: list[dict] = []
        step_order = 0

        # Collect parameters from AnalysisProtocolCollection (enzyme + modifications)
        params_by_sip: dict[str, list[dict]] = {}
        for sip in root.iter(f"{{{ns}}}SpectrumIdentificationProtocol"):
            sip_id = sip.get("id", "")
            params = MzIdentMLConverter._protocol_parameters(sip, ns)

            if params:
                params_by_sip[sip_id] = params

        # Build a mapping from AnalysisSoftware id → SIP parameters
        # (SpectrumIdentificationProtocol references analysisSoftware_ref)
        sw_params: dict[str, list[dict]] = {}
        for sip in root.iter(f"{{{ns}}}SpectrumIdentificationProtocol"):
            sw_ref = sip.get("analysisSoftware_ref", "")
            sip_id = sip.get("id", "")
            if sw_ref and sip_id in params_by_sip:
                sw_params[sw_ref] = params_by_sip[sip_id]

        for sw in root.iter(f"{{{ns}}}AnalysisSoftware"):
            step_order += 1

            name_attr = sw.get("name", "")
            version = sw.get("version")
            sw_id = sw.get("id", "")

            # Try to get the proper software name from SoftwareName/cvParam
            tool_name = name_attr
            software_name_el = sw.find(f"{{{ns}}}SoftwareName")
            if software_name_el is not None:
                cv = software_name_el.find(f"{{{ns}}}cvParam")
                if cv is not None:
                    tool_name = cv.get("name", name_attr)

            parameters = sw_params.get(sw_id) or None

            provenance_records.append(
                {
                    "step_order": step_order,
                    "step_category": "database_search",
                    "step_name": "spectrum_identification",
                    "tool_name": tool_name,
                    "tool_version": version,
                    "tool_uri": sw.get("uri"),
                    "parameters": parameters,
                    "config": None,
                    "output_views": ["psm"],
                }
            )

        return provenance_records
