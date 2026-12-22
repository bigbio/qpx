"""andes converter: the bundle ``andes --output-parquet`` writes, to the current QPX specification.

andes (https://github.com/bigbio/andes) writes ``psms.parquet`` in the OpenMS idparquet
layout - with ``--rescore`` the hit Percolator keeps for each spectrum, without it each
ranked hit - and, when it quantifies, ``quantms.feature.parquet``
and ``quantms.pg.parquet`` under QPX 1.1. Its features name their PSMs by row number in
``psms.parquet`` (``psm_ids``), while QPX links a PSM to its feature through
``psm.feature_id``. The converter writes:

* ``psm`` - one row per hit, keyed by run, scan, peptidoform and charge, with the
  ``feature_id`` of the feature naming its row, its position among the hits andes emits
  for the spectrum (``hit_index``) as the ``rank`` score, which with ``--rescore`` need
  not be 1, and the IPF site probabilities of ``andes --localize ipf`` as
  ``modification_candidates``;
* ``feature`` and ``pg`` - migrated as ``qpxc migrate`` does, with andes' fields moved to
  those of the current specification. Feature specificity uses the target PSM mappings
  and the reported target protein groups in the bundle;
* ``sample`` and ``run`` from an SDRF, ``ontology``, ``provenance`` and ``dataset``.
"""

from __future__ import annotations

import logging
import os
import stat
from collections import defaultdict
from collections.abc import Iterable, Iterator
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from qpx._version import __version__
from qpx.converters.andes.psm_records import psm_row
from qpx.converters.orchestrator import BaseOrchestrator, build_provenance_step
from qpx.converters.sdrf import convert_sdrf_views
from qpx.converters.utils import canonical_accession, group_unique, protein_groups_of
from qpx.core.constants import FEATURE, ONTOLOGY, PEPMAP, PG, PROTEIN, PSM, RUN, SAMPLE, SITE
from qpx.core.engine import create_connection
from qpx.core.scan import scan_format_from_native_id
from qpx.core.scores import field_ontology_entries, score_ontology_entries
from qpx.core.sql import escape_path
from qpx.transforms.migrate import _migrate_view
from qpx.transforms.producer_rows import Specificity
from qpx.writers import PsmWriter

logger = logging.getLogger(__name__)

PSMS_FILE = "psms.parquet"
FEATURE_FILE = "quantms.feature.parquet"
PG_FILE = "quantms.pg.parquet"
SEARCH_PARAMS_FILE = "search_params.parquet"
TOOL_NAME = "andes"
TOOL_URI = "https://github.com/bigbio/andes"
# The views andes' own results give; sample and run come from the SDRF.
_ANALYSIS_VIEWS = (FEATURE, PG, PSM)
# Views qpxc derives from an earlier conversion, or another converter writes, that this one does not replace.
_DERIVED_VIEWS = (PROTEIN, SITE, PEPMAP)

# Each hit carries its spectrum, about 600 peaks of two float arrays: the rows are read and written 20,000 at a time.
_BATCH_ROWS = 20_000
_ARRAY_COLUMNS = ("mz_array", "intensity_array", "charge_array", "ion_type_array")
# QPX psm field -> the psms.parquet column it is read from.
_PSM_SOURCE_COLUMNS = {
    "sequence": "sequence",
    "peptidoform": "peptidoform",
    "modifications": "modifications",
    "charge": "precursor_charge",
    "posterior_error_probability": "posterior_error_probability",
    "is_decoy": "is_decoy",
    "calculated_mz": "calculated_mz",
    "observed_mz": "observed_mz",
    "predicted_rt": "predicted_rt",
    "run_file_name": "reference_file_name",
    "rt": "rt",
    "ion_mobility": "ion_mobility",
    "protein_accessions": "protein_accessions",
    "mz_array": "mz_array",
    "intensity_array": "intensity_array",
}
_SEARCH_PARAMETERS = (
    "search_engine_version",
    "precursor_mass_tolerance",
    "precursor_mass_tolerance_ppm",
    "fragment_mass_tolerance",
    "fragment_mass_tolerance_ppm",
    "digestion_enzyme",
    "enzyme_term_specificity",
    "missed_cleavages",
    "fixed_modifications",
    "variable_modifications",
)


def _score_names(path: Path) -> set[str]:
    sql = f"SELECT DISTINCT s.score_name FROM (SELECT unnest(additional_scores) AS s FROM read_parquet('{escape_path(path)}'))"
    with create_connection() as con:
        return {name for (name,) in con.sql(sql).fetchall()}


def _entries(path: Path) -> Iterator[os.stat_result]:
    """The directory entries *path* is reached through: its own, those of the links it follows, and its file's."""
    while True:
        entry = os.lstat(path)
        yield entry
        if not stat.S_ISLNK(entry.st_mode):
            return
        path = os.path.join(os.path.dirname(path), os.readlink(path))


def _psm_features(feature_file: Path, feature_ids: dict[int, int]) -> dict[int, int]:
    """Row number in ``psms.parquet`` -> ``feature_id`` of the migrated feature naming it."""
    table = pq.read_table(feature_file, columns=["feature_id", "psm_ids"])
    rows: dict[int, int] = {}
    for old, psm_rows in zip(table.column(0).to_pylist(), table.column(1).to_pylist()):
        new = feature_ids.get(old)
        # A feature andes transferred from another run (--mbr) names no PSM.
        if new is not None and psm_rows is not None:
            rows.update((row, new) for row in psm_rows)
    return rows


def _peptide_key(sequence: str) -> str:
    """andes' inference key for an unmodified sequence, folding isoleucine to leucine."""
    return sequence.replace("I", "L")


def _target_accessions(accessions: Iterable[str]) -> set[str]:
    return {key for accession in accessions if (key := canonical_accession(accession)) and not key.startswith("XXX_")}


def _psm_proteins(psms: pq.ParquetFile) -> dict[str, set[str]]:
    """Index target mappings by peptide, including hits no feature links to."""
    mapped: defaultdict[str, set[str]] = defaultdict(set)
    for batch in psms.iter_batches(columns=["sequence", "is_decoy", "protein_accessions"]):
        for row in batch.filter(pc.call_function("invert", [batch["is_decoy"]])).to_pylist():
            mapped[_peptide_key(row["sequence"])].update(_target_accessions(p["accession"] for p in row["protein_accessions"]))
    return mapped


def _reported_groups(pg_file: Path) -> dict[str, set[frozenset[str]]]:
    if not pg_file.is_file():
        return {}
    # andes repeats each inferred group over its runs and labels.
    groups = set()
    with pq.ParquetFile(pg_file) as pg:
        for batch in pg.iter_batches(columns=["pg_accessions", "is_decoy"]):
            targets = pc.call_function("invert", [batch["is_decoy"]])
            groups.update(map(tuple, batch["pg_accessions"].filter(targets).to_pylist()))
    return protein_groups_of(_target_accessions(group) for group in groups)


def _feature_specificity(psms: pq.ParquetFile, pg_file: Path) -> Specificity:
    mapped_by_peptide = _psm_proteins(psms)
    groups_of = _reported_groups(pg_file)

    def specificity(row: dict) -> tuple[bool | None, bool | None]:
        mapped = mapped_by_peptide.get(_peptide_key(row["sequence"]))
        if not mapped:
            return None, None
        members = _target_accessions(member["accession"] for member in row["pg_accessions"])
        specific = group_unique(mapped, members, groups_of)
        return len(members) == 1 and mapped == members and specific, specific

    return specificity


def _search_parameters(params: dict) -> list[dict]:
    """The search settings of ``search_params.parquet`` as provenance parameters."""
    parameters = []
    for key in _SEARCH_PARAMETERS:
        value = params.get(key)
        if value is not None:
            parameters.append({"key": key, "value": ";".join(value) if isinstance(value, list) else str(value)})
    return parameters


def _psm_rows(batch: pa.RecordBatch, first: int, row_features: dict[int, int], enzyme: str | None) -> list[dict]:
    """The psm rows of a batch of ``psms.parquet`` whose first row is row *first* of the file."""
    spectra = {name: batch.column(name).to_numpy(zero_copy_only=False) for name in _ARRAY_COLUMNS}
    columns = [name for name in batch.schema.names if name not in _ARRAY_COLUMNS]
    rows = []
    for index, record in enumerate(batch.select(columns).to_pylist()):
        row = psm_row(record, row_features.get(first + index), enzyme)
        for name, values in spectra.items():
            peaks = values[index]
            row[name] = peaks if peaks is not None and len(peaks) else None
        rows.append(row)
    return rows


def _refuse_derived_views(output_folder: Path, output_prefix: str) -> None:
    """Stop before a view of an earlier conversion that andes' output does not replace is read as part of this one."""
    found = [path for view in _DERIVED_VIEWS if (path := output_folder / f"{output_prefix}.{view}.parquet").is_file()]
    if found:
        raise ValueError(
            f"{', '.join(map(str, found))} would be read with the converted views: "
            "choose another output folder or prefix, or delete the earlier files"
        )


class AndesConverter(BaseOrchestrator):
    """Convert the bundle of ``andes --output-parquet`` to QPX views."""

    def convert(
        self,
        andes_dir: str | Path,
        output_folder: str | Path,
        output_prefix: str = "andes",
        sdrf_path: str | Path | None = None,
        project_accession: str | None = None,
    ) -> Path:
        """Write the QPX views of *andes_dir* to *output_folder*.

        Args:
            andes_dir: The directory ``andes --output-parquet`` wrote.
            output_folder: Destination directory for the QPX files.
            output_prefix: Prefix of the output file names.
            sdrf_path: SDRF giving the sample and run views.
            project_accession: ProteomeXchange accession written into the dataset view.
        """
        andes_dir, output_folder = Path(andes_dir), Path(output_folder)
        _refuse_derived_views(output_folder, output_prefix)
        output_folder.mkdir(parents=True, exist_ok=True)
        params = pq.read_table(andes_dir / SEARCH_PARAMS_FILE).to_pylist()[0]
        with pq.ParquetFile(andes_dir / PSMS_FILE) as psms:
            views, ontology_entries, row_features = self._migrate_quantification(andes_dir, output_folder, output_prefix, psms)
            scores, scan_source = self._write_psms(psms, output_folder / f"{output_prefix}.psm.parquet", row_features, params)
        if scores:
            views.append(PSM)
            ontology_entries += score_ontology_entries(scores, view=PSM)
            sources = {**_PSM_SOURCE_COLUMNS, "scan": scan_source}
            ontology_entries += field_ontology_entries(view=PSM, resolved_mappings=sources, tool_name=TOOL_NAME)
        if sdrf_path is None:
            logger.warning("No SDRF given: no sample or run view is written")
        else:
            views += convert_sdrf_views(str(sdrf_path), output_folder, output_prefix, ontology_entries)
        # A view of an earlier conversion into this folder that this one did not write would be read with it.
        for view in {FEATURE, PG, PSM, SAMPLE, RUN}.difference(views):
            (output_folder / f"{output_prefix}.{view}.parquet").unlink(missing_ok=True)
        if self._write_ontology(output_folder, output_prefix, ontology_entries) is not None:
            views.append(ONTOLOGY)
        provenance = self.provenance_records(params, views)
        self._write_provenance(output_folder, output_prefix, provenance)
        version = params.get("search_engine_version")
        self._write_dataset(
            output_folder,
            output_prefix,
            project_accession,
            software_name=TOOL_NAME,
            software_version=version,
            provenance_records=provenance,
        )
        return output_folder

    @staticmethod
    def provenance_records(params: dict, views: list[str]) -> list[dict]:
        """The andes search and the QPX conversion, from andes' search parameters *params* and the *views* written."""
        return [
            build_provenance_step(
                step_category="identification",
                step_name="andes database search and quantification",
                tool_name=TOOL_NAME,
                tool_version=params.get("search_engine_version"),
                tool_uri=TOOL_URI,
                parameters=_search_parameters(params),
                output_views=[view for view in views if view in _ANALYSIS_VIEWS],
                step_order=1,
            ),
            build_provenance_step(
                step_category="format_conversion",
                step_name="andes_to_qpx",
                tool_name="qpx",
                tool_version=__version__,
                output_views=views,
                step_order=2,
            ),
        ]

    @staticmethod
    def _migrate_quantification(
        andes_dir: Path, output_folder: Path, output_prefix: str, psms: pq.ParquetFile
    ) -> tuple[list[str], list[dict], dict[int, int]]:
        """Migrate the feature and pg files andes writes when it quantifies.

        Returns the views written, their score ontology entries and the ``feature_id`` of each ``psms.parquet`` row
        a feature names.
        """
        ids: dict[str, dict[int, int]] = {}
        views, ontology_entries = [], []
        files = [
            (view, andes_dir / name, output_folder / f"{output_prefix}.{view}.parquet", track)
            for view, name, track in ((FEATURE, FEATURE_FILE, True), (PG, PG_FILE, False))
            if (andes_dir / name).is_file()
        ]
        # andes names these files as the views of prefix "quantms", and a view replaces the directory entry of its
        # name, which must be none of the entries andes' file is reached through; the PSM links are read from the
        # source afterwards.
        for view, source, target, _ in files:
            if os.path.lexists(target) and any(os.path.samestat(os.lstat(target), entry) for entry in _entries(source)):
                raise ValueError(f"The {view} view would replace andes' {source}: choose another output folder or prefix")
        for view, source, target, track in files:
            rows = _migrate_view(
                view,
                source,
                target,
                ids,
                track=track,
                specificity=_feature_specificity(psms, andes_dir / PG_FILE) if view == FEATURE else None,
            )
            logger.info("Wrote %d %s rows from %s", rows, view, source.name)
            # andes writes the file of a quantification that kept no row, and no rows give no file.
            if rows:
                views.append(view)
                ontology_entries += score_ontology_entries(_score_names(target), view=view)
        row_features = _psm_features(andes_dir / FEATURE_FILE, ids[FEATURE]) if FEATURE in ids else {}
        return views, ontology_entries, row_features

    @staticmethod
    def _write_psms(
        psms: pq.ParquetFile, target: Path, row_features: dict[int, int], params: dict
    ) -> tuple[set[str], str | None]:
        """Write the psm view; return its score names, none when ``psms.parquet`` has no rows, and the column its scans
        come from: ``spectrum_reference`` when every hit has a native id, ``scan`` when none has, else None."""
        enzyme = params.get("digestion_enzyme")
        formats: set[str | None] = set()
        scores: set[str] = set()
        written = linked = 0
        with PsmWriter(target, creator=TOOL_NAME, batch_size=_BATCH_ROWS) as writer:
            for batch in psms.iter_batches(_BATCH_ROWS):
                rows = _psm_rows(batch, written, row_features, enzyme)
                writer.write_batch(rows)
                formats.update(scan_format_from_native_id(ref) for ref in batch.column("spectrum_reference").to_pylist())
                scores.update(score["score_name"] for row in rows for score in row["additional_scores"])
                linked += sum(row["feature_id"] is not None for row in rows)
                written += len(rows)
            # A format is declared only when every native id confirms the same one.
            if len(formats) == 1 and (scan_format := next(iter(formats))) is not None:
                writer.set_scan_format(scan_format)
        logger.info("Wrote %d PSMs to %s, %d of them linked to features", written, target, linked)
        scan_source = "scan" if formats == {None} else None if None in formats else "spectrum_reference"
        return scores, scan_source
