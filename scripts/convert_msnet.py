"""Convert MSNet parquet data into a unified QPX dataset.

Reads MSNet projects, transforms PSM data to QPX schema, extracts
Sample/Run metadata from SDRF, and writes a partitioned QPX dataset
(by organism + run_file_name).

Usage:
    python scripts/convert_msnet.py --input /path/to/msnet --output /path/to/output --projects PXD014877-Sulfolobus_solfataricus
    python scripts/convert_msnet.py --input /path/to/msnet --output /path/to/output --all
"""

from __future__ import annotations

import argparse
import csv
import datetime
import logging
import re
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
from pathlib import Path
from shutil import rmtree
from tempfile import TemporaryDirectory
from threading import Lock

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from qpx._version import __version__
from qpx.converters.channel_labels import normalize_label
from qpx.core.files import run_file_stem
from qpx.core.scores import field_ontology_entries
from qpx.core.sdrf import SDRFHandler, validate_sdrf_data_files
from qpx.core.sql import escape_path, sql_build
from qpx.writers.dataset import DatasetWriter
from qpx.writers.ontology import OntologyWriter
from qpx.writers.provenance import ProvenanceWriter
from qpx.writers.psm import PsmWriter
from qpx.writers.run import RunWriter
from qpx.writers.sample import SampleWriter

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s [%(threadName)s] %(message)s",
    datefmt="%H:%M:%S",
)
_log = logging.getLogger(__name__)
_psm_write_lock = Lock()

DEFAULT_MSNET_DIR = "msnet"
DEFAULT_OUTPUT_DIR = "msnet_qpx"


# ---------------------------------------------------------------------------
# SDRF parsing
# ---------------------------------------------------------------------------


def parse_sdrf(sdrf_path: Path) -> list[dict]:
    """Read SDRF rows with normalized column names and validated data files.

    A repeated header, ``name.1`` to pandas or the same name in another case,
    keeps its last value; a repeated characteristics header joins the row's
    distinct values with ``; `` in SDRF order, as ``qpxc convert sdrf`` joins plain values.
    """
    table = SDRFHandler(sdrf_path).sdrf_table
    validate_sdrf_data_files(table)
    names = [re.sub(r"\.\d+$", "", column) for column in table.columns]
    rows = []
    for values in table.fillna("").itertuples(index=False, name=None):
        row, repeated = {}, {}
        for name, value in zip(names, values):
            row[name] = value
            if name.startswith("characteristics[") and value.strip():
                repeated.setdefault(name, {})[value.strip()] = None
        row.update({name: "; ".join(kept) for name, kept in repeated.items()})
        rows.append(row)
    return rows


def _parse_mod_kv(raw: str) -> dict | None:
    """Parse a single ``comment[modification parameters]`` cell.

    Example: ``NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed``
    Returns ``{accession, name, fixed, position, target_amino_acid}``
    matching the QPX ``modification_param`` struct, or *None* if empty.
    """
    if not raw or not raw.strip():
        return None
    parts = {}
    for token in raw.split(";"):
        token = token.strip()
        if "=" in token:
            k, v = token.split("=", 1)
            parts[k.strip()] = v.strip()
    accession = parts.get("AC")
    if not accession:
        return None
    return {
        "accession": accession,
        "name": parts.get("NT"),
        "fixed": parts.get("MT", "").lower() == "fixed" if "MT" in parts else None,
        "position": parts.get("PP"),
        "target_amino_acid": parts.get("TA"),
    }


def extract_modification_params(sdrf_path: Path) -> list[dict]:
    """Extract unique modification parameters from all ``comment[modification parameters]`` columns.

    Uses raw TSV parsing (not DictReader) because the column name is
    repeated once per modification.
    """
    mods_seen: dict[str, dict] = {}  # keyed by accession to deduplicate
    with open(sdrf_path, encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        mod_indices = [i for i, h in enumerate(header) if h.strip().lower() == "comment[modification parameters]"]
        if not mod_indices:
            return []
        for row in reader:
            for idx in mod_indices:
                if idx < len(row):
                    mod = _parse_mod_kv(row[idx])
                    if mod and mod["accession"] not in mods_seen:
                        mods_seen[mod["accession"]] = mod
            break  # modifications are the same for all rows in a project
    return list(mods_seen.values())


def extract_organism(sdrf_rows: list[dict]) -> str:
    """Extract organism from SDRF rows (lowercase, underscored)."""
    for row in sdrf_rows:
        org = row.get("characteristics[organism]", "").strip()
        if org and org.lower() not in ("not available", "not applicable"):
            return org.lower().replace(" ", "_")
    return "unknown"


def extract_precursor_tolerance_da(sdrf_rows: list[dict]) -> float:
    """Extract precursor mass tolerance from SDRF and convert to Da.

    Parses ``comment[precursor mass tolerance]`` which looks like
    "10 ppm", "20 ppm", or "0.6 Da".  When the unit is ppm the value
    is converted to Da using a reference m/z of 1000 (mid-range peptide).

    Returns the tolerance in Da, or *DEFAULT_QC_TOLERANCE_DA* when the
    column is missing or cannot be parsed.
    """
    for row in sdrf_rows:
        raw = row.get("comment[precursor mass tolerance]", "").strip()
        if not raw:
            continue
        m = re.match(r"([\d.]+)\s*(ppm|da)", raw, re.IGNORECASE)
        if not m:
            continue
        value = float(m.group(1))
        unit = m.group(2).lower()
        if unit == "ppm":
            # Convert ppm to Da at reference m/z 1000
            return value * 1000.0 / 1e6
        return value
    return DEFAULT_QC_TOLERANCE_DA


def build_run_file_map(sdrf_rows: list[dict]) -> dict[str, dict]:
    """Map run_file_name (no ext) → {sample_accession, organism, instrument, ...}."""
    mapping = {}
    for row in sdrf_rows:
        data_file = row["comment[data file]"].strip()
        run_file_name = run_file_stem(data_file)
        source_name = row.get("source name", "").strip()
        organism = row.get("characteristics[organism]", "").strip()
        instrument_raw = row.get("comment[instrument]", "")
        # Parse instrument: "NT=Q Exactive HF-X;AC=MS:1002877"
        instrument = ""
        for part in instrument_raw.split(";"):
            if part.strip().startswith("NT="):
                instrument = part.strip()[3:]
        # Parse enzyme
        enzyme_raw = row.get("comment[cleavage agent details]", "")
        enzyme = ""
        for part in enzyme_raw.split(";"):
            if part.strip().startswith("NT="):
                enzyme = part.strip()[3:]
        # Parse dissociation
        dissoc_raw = row.get("comment[dissociation method]", "")
        dissoc = ""
        for part in dissoc_raw.split(";"):
            if part.strip().startswith("NT="):
                dissoc = part.strip()[3:]
        # Parse fraction
        fraction = row.get("comment[fraction identifier]", "").strip()
        # Parse bio/tech replicate
        bio_rep = row.get("characteristics[biological replicate]", "").strip()
        tech_rep = row.get("comment[technical replicate]", "").strip()

        mapping[run_file_name] = {
            "sample_accession": source_name,
            "organism": organism,
            "instrument": instrument,
            "enzyme": enzyme,
            "dissociation_method": dissoc,
            "fraction": fraction,
            "data_file": data_file,
            "bio_replicate": int(bio_rep) if bio_rep.isdigit() else None,
            "tech_replicate": int(tech_rep) if tech_rep.isdigit() else None,
            "organism_part": row.get("characteristics[organism part]", "").strip(),
            "disease": row.get("characteristics[disease]", "").strip(),
            "cell_line": row.get("characteristics[cell line]", "").strip(),
            "cell_type": row.get("characteristics[cell type]", "").strip(),
            "sex": row.get("characteristics[sex]", "").strip(),
            "age": row.get("characteristics[age]", "").strip(),
            "developmental_stage": row.get("characteristics[developmental stage]", "").strip(),
            "ancestry": row.get("characteristics[ancestry category]", "").strip(),
        }
    return mapping


def _require_label_free(sdrf_rows: list[dict], path: Path) -> None:
    for row in sdrf_rows:
        label = (row.get("comment[label]") or "").strip()
        if label and normalize_label(label) != "LFQ":
            raise ValueError(f"MSNet only supports label-free SDRF: {path} contains label {label!r}")


# ---------------------------------------------------------------------------
# Modification transform
# ---------------------------------------------------------------------------


def _transform_modifications(mod_col: pa.ChunkedArray) -> pa.Array:
    """Transform MSNet modifications to QPX modification format.

    MSNet: list<struct<name: string, positions: list<struct<position: string>>>>
    QPX:   list<struct<name: string, accession: string?, positions: list<struct<position: int32, amino_acid: string?, scores: list<score>?>>>>
    """
    py_mods = mod_col.to_pylist()
    transformed = []
    for row_mods in py_mods:
        if row_mods is None:
            transformed.append(None)
            continue
        new_mods = []
        for mod in row_mods:
            if mod is None:
                continue
            name = mod.get("name", "")
            positions = mod.get("positions", [])
            new_positions = []
            if positions:
                for pos in positions:
                    pos_str = pos.get("position", "0") if pos else "0"
                    try:
                        pos_int = int(pos_str)
                    except (ValueError, TypeError):
                        pos_int = 0
                    new_positions.append(
                        {
                            "position": pos_int,
                            "amino_acid": None,
                            "scores": None,
                        }
                    )
            new_mods.append(
                {
                    "name": name,
                    "accession": None,
                    "positions": new_positions,
                }
            )
        transformed.append(new_mods)

    # Build QPX modification Arrow type
    score_type = pa.struct(
        [
            pa.field("score_name", pa.string()),
            pa.field("score_value", pa.float64()),
            pa.field("higher_better", pa.bool_(), nullable=True),
        ]
    )
    pos_type = pa.struct(
        [
            pa.field("position", pa.int32()),
            pa.field("amino_acid", pa.string(), nullable=True),
            pa.field("scores", pa.list_(score_type), nullable=True),
        ]
    )
    mod_type = pa.struct(
        [
            pa.field("name", pa.string()),
            pa.field("accession", pa.string(), nullable=True),
            pa.field("positions", pa.list_(pos_type)),
        ]
    )
    return pa.array(transformed, type=pa.list_(mod_type))


# ---------------------------------------------------------------------------
# CV params transform
# ---------------------------------------------------------------------------


def _transform_cv_params(cv_col: pa.ChunkedArray) -> pa.Array:
    """Transform MSNet cv_params struct to QPX list<cv_param>.

    MSNet: struct<Instrument, Fragmentation Method, Collision Energy, Mass Analyzer>
    QPX:   list<struct<cv_name: string, cv_value: string>>
    """
    py_cv = cv_col.to_pylist()
    transformed = []
    for row in py_cv:
        if row is None:
            transformed.append(None)
            continue
        pairs = []
        for k, v in row.items():
            if v is not None:
                pairs.append({"cv_name": k, "cv_value": str(v)})
        transformed.append(pairs)

    cv_param_type = pa.struct(
        [
            pa.field("cv_name", pa.string()),
            pa.field("cv_value", pa.string()),
        ]
    )
    return pa.array(transformed, type=pa.list_(cv_param_type))


# ---------------------------------------------------------------------------
# Additional scores
# ---------------------------------------------------------------------------


def _build_additional_scores(table: pa.Table) -> pa.Array:
    """Pack global_qvalue and consensus_support into list<score>."""
    gq = table.column("global_qvalue").to_pylist()
    cs = table.column("consensus_support").to_pylist()

    scores_list = []
    for g, c in zip(gq, cs, strict=True):
        row_scores = []
        if g is not None:
            row_scores.append(
                {
                    "score_name": "global_qvalue",
                    "score_value": float(g),
                    "higher_better": None,
                }
            )
        if c is not None:
            row_scores.append(
                {
                    "score_name": "consensus_support",
                    "score_value": float(c),
                    "higher_better": None,
                }
            )
        scores_list.append(row_scores if row_scores else None)

    score_type = pa.struct(
        [
            pa.field("score_name", pa.string()),
            pa.field("score_value", pa.float64()),
            pa.field("higher_better", pa.bool_(), nullable=True),
        ]
    )
    return pa.array(scores_list, type=pa.list_(score_type))


# ---------------------------------------------------------------------------
# PSM conversion
# ---------------------------------------------------------------------------


def _col(table: pa.Table, *names: str) -> pa.ChunkedArray | None:
    """Get column by first matching name, or None if absent."""
    for name in names:
        if name in table.schema.names:
            return table.column(name)
    return None


# Columns required by convert_psm_table
_NEEDED_COLUMNS = {
    "sequence",
    "peptidoform",
    "precursor_charge",
    "posterior_error_probability",
    "retention_time",
    "reference_file_name",
    "scan",
    "modifications",
    "cv_params",
    "global_qvalue",
    "consensus_support",
    "mz_array",
    "intensity_array",
    "ion_type_array",
    "charge_array",
    # Schema 4 alternatives
    "observed_mz",
    "exp_mass_to_charge",
    "calculated_mz",
    "cal_mass_to_charge",
    # Optional
    "ion_mobility",
    "Luciphor_global_flr",
    "Luciphor_local_flr",
}


def _needed_column_names(schema: pa.Schema) -> list[str]:
    """Return column names (unique) that convert_psm_table needs."""
    return sorted({f.name for f in schema} & _NEEDED_COLUMNS)


def _scan_column_occurrence(schema: pa.Schema, path: Path) -> int:
    """Select the occurrence of scan to read, preferring an integer column when duplicated.

    PXD000561 has two scan columns (string + int32).
    PXD014877-Dorea has scan as string type.
    """
    scan_types = [field.type for field in schema if field.name == "scan"]
    if not scan_types:
        raise ValueError(f"{path}: Missing required scan column")
    for occurrence, scan_type in enumerate(scan_types):
        if pa.types.is_integer(scan_type):
            return occurrence
    scan_type = scan_types[0]
    if not (pa.types.is_string(scan_type) or pa.types.is_large_string(scan_type)):
        raise ValueError(f"{path}: scan column must contain integers or digit strings, got {scan_type}")
    return 0


def _scan_array(scan_column: pa.Array, row_offset: int) -> tuple[pa.Array, list[int]]:
    """The scans as list<int32>, and the source row numbers (from 1) of those that are not a scan number."""
    scans = []
    invalid_rows = []
    for row, scan in enumerate(scan_column.to_pylist(), start=row_offset + 1):
        if isinstance(scan, str):
            digits = scan.strip()
            scan = int(digits) if digits.isdecimal() else None
        scans.append(None if scan is None else [scan])
        if scan is None:
            invalid_rows.append(row)
    return pa.array(scans, type=pa.list_(pa.int32())), invalid_rows


def _with_luciphor_scores(msnet_table: pa.Table, additional_scores: pa.Array) -> pa.Array:
    """*additional_scores* with the Luciphor FLRs of schema 3 (PXD000612) appended to the rows that have them."""
    col_names = set(msnet_table.schema.names)
    if "Luciphor_global_flr" in col_names or "Luciphor_local_flr" in col_names:
        n = msnet_table.num_rows
        extra = additional_scores.to_pylist()
        gflr = _col(msnet_table, "Luciphor_global_flr")
        lflr = _col(msnet_table, "Luciphor_local_flr")
        gflr_list = gflr.to_pylist() if gflr is not None else [None] * n
        lflr_list = lflr.to_pylist() if lflr is not None else [None] * n
        for i in range(n):
            row = extra[i] or []
            if gflr_list[i] is not None:
                row.append(
                    {
                        "score_name": "Luciphor_global_flr",
                        "score_value": float(gflr_list[i]),
                        "higher_better": None,
                    }
                )
            if lflr_list[i] is not None:
                row.append(
                    {
                        "score_name": "Luciphor_local_flr",
                        "score_value": float(lflr_list[i]),
                        "higher_better": None,
                    }
                )
            extra[i] = row if row else None
        score_type = pa.struct(
            [
                pa.field("score_name", pa.string()),
                pa.field("score_value", pa.float64()),
                pa.field("higher_better", pa.bool_(), nullable=True),
            ]
        )
        additional_scores = pa.array(extra, type=pa.list_(score_type))
    return additional_scores


def convert_psm_table(msnet_table: pa.Table, scan: pa.Array) -> pa.Table:
    """Convert an MSNet parquet table to QPX PSM schema.

    Handles 4 known MSNet schema variants:
      1. Standard (40 projects): exp_mass_to_charge / cal_mass_to_charge
      2. PXD000561: duplicate 'scan' column
      3. PXD000612: extra Luciphor columns
      4. PXD040266: observed_mz / calculated_mz + ion_mobility
    """
    n = msnet_table.num_rows

    # Direct columns
    sequence = msnet_table.column("sequence")
    peptidoform = msnet_table.column("peptidoform")
    charge = pa.compute.cast(msnet_table.column("precursor_charge"), pa.int16())
    pep = msnet_table.column("posterior_error_probability")
    rt = pa.compute.cast(msnet_table.column("retention_time"), pa.float32())
    run_file_name = msnet_table.column("reference_file_name")

    # Schema 4 uses observed_mz/calculated_mz; others use exp_/cal_mass_to_charge
    obs_raw = _col(msnet_table, "observed_mz", "exp_mass_to_charge")
    calc_raw = _col(msnet_table, "calculated_mz", "cal_mass_to_charge")
    if obs_raw is None or calc_raw is None:
        raise ValueError("Missing required m/z columns: need observed_mz/exp_mass_to_charge and calculated_mz/cal_mass_to_charge")
    observed_mz = pa.compute.cast(obs_raw, pa.float32())
    calculated_mz = pa.compute.cast(calc_raw, pa.float32())

    # Compute mass_error_ppm = 1e6 * (obs - calc) / calc
    obs_f64 = pa.compute.cast(observed_mz, pa.float64())
    calc_f64 = pa.compute.cast(calculated_mz, pa.float64())
    diff = pa.compute.subtract(obs_f64, calc_f64)
    ratio = pa.compute.divide(diff, calc_f64)
    mass_error_ppm = pa.compute.cast(
        pa.compute.multiply(ratio, pa.scalar(1e6, pa.float64())),
        pa.float32(),
    )

    # is_decoy = False for all (MSNet has targets only)
    is_decoy = pa.nulls(n, type=pa.bool_()).fill_null(False)

    # Structured transforms
    modifications = _transform_modifications(msnet_table.column("modifications"))
    cv_params = _transform_cv_params(msnet_table.column("cv_params"))
    additional_scores = _build_additional_scores(msnet_table)

    additional_scores = _with_luciphor_scores(msnet_table, additional_scores)

    # Spectral arrays
    mz_array = msnet_table.column("mz_array")
    intensity_array = msnet_table.column("intensity_array")
    ion_type_array = msnet_table.column("ion_type_array")
    charge_array = msnet_table.column("charge_array")

    # ion_mobility: Schema 4 (PXD040266) has it natively
    ion_mob_col = _col(msnet_table, "ion_mobility")
    ion_mobility = pa.compute.cast(ion_mob_col, pa.float32()) if ion_mob_col is not None else pa.nulls(n, type=pa.float32())

    # Nullable columns not present in MSNet — fill with nulls
    null_f32 = pa.nulls(n, type=pa.float32())
    null_i16 = pa.nulls(n, type=pa.int16())
    null_str_list = pa.nulls(n, type=pa.list_(pa.string()))
    null_f32_list = pa.nulls(n, type=pa.list_(pa.float32()))

    cross_link_type = pa.struct(
        [
            pa.field("xl_type", pa.string()),
            pa.field("partner_sequence", pa.string(), nullable=True),
            pa.field("partner_peptidoform", pa.string(), nullable=True),
            pa.field("donor_position", pa.int32()),
            pa.field("acceptor_position", pa.int32(), nullable=True),
            pa.field("linker_name", pa.string()),
            pa.field("linker_accession", pa.string(), nullable=True),
            pa.field("linker_mass", pa.float64()),
        ]
    )
    null_cross_links = pa.nulls(n, type=pa.list_(cross_link_type))

    # Build QPX PSM table (column order follows psm.yaml)
    qpx_table = pa.table(
        {
            "sequence": sequence,
            "peptidoform": peptidoform,
            "modifications": modifications,
            "charge": charge,
            "posterior_error_probability": pep,
            "is_decoy": is_decoy,
            "calculated_mz": calculated_mz,
            "observed_mz": observed_mz,
            "mass_error_ppm": mass_error_ppm,
            "additional_scores": additional_scores,
            "predicted_rt": null_f32,
            "run_file_name": run_file_name,
            "cv_params": cv_params,
            "scan": scan,
            "rt": rt,
            "ion_mobility": ion_mobility,
            "missed_cleavages": null_i16,
            "protein_accessions": null_str_list,
            "cross_links": null_cross_links,
            "mz_array": mz_array,
            "intensity_array": intensity_array,
            "charge_array": charge_array,
            "ion_type_array": ion_type_array,
            "ion_mobility_array": null_f32_list,
        }
    )

    return qpx_table


# ---------------------------------------------------------------------------
# Sample table from SDRF
# ---------------------------------------------------------------------------


def build_sample_table(run_file_map: dict[str, dict]) -> pa.Table:
    """Build QPX sample.parquet from SDRF run_file_map."""
    seen = {}
    for info in run_file_map.values():
        sa = info["sample_accession"]
        if sa and sa not in seen:
            seen[sa] = info

    rows = []
    for sa, info in seen.items():
        row = {
            "sample_accession": sa,
            "organism": info["organism"] or "unknown",
            "organism_part": info["organism_part"] or "not available",
        }
        # Optional fields
        for field, key in [
            ("disease", "disease"),
            ("cell_line", "cell_line"),
            ("cell_type", "cell_type"),
            ("sex", "sex"),
            ("age", "age"),
            ("developmental_stage", "developmental_stage"),
            ("ancestry", "ancestry"),
        ]:
            val = info.get(key, "")
            if val and val.lower() not in ("not applicable", "not available", ""):
                row[field] = val
        rows.append(row)

    if not rows:
        return None

    from qpx.core.data import SampleSchema

    return pa.Table.from_pylist(rows, schema=SampleSchema.get_arrow_schema())


# ---------------------------------------------------------------------------
# Run table from SDRF
# ---------------------------------------------------------------------------


def build_run_table(run_file_map: dict[str, dict]) -> pa.Table:
    """Build QPX run.parquet from SDRF run_file_map."""
    rows = []
    for rfn, info in run_file_map.items():
        sample_channels = [
            {
                "sample_accession": info["sample_accession"],
                "label": "LFQ",
                "biological_replicate": info["bio_replicate"],
                "technical_replicate": info["tech_replicate"],
            }
        ]
        row = {
            "run_accession": rfn,
            "run_file_name": rfn,
            "file_name": info["data_file"],
            "samples": sample_channels,
            "fraction": info["fraction"] or None,
            "instrument": info["instrument"] or None,
            "enzymes": [info["enzyme"]] if info["enzyme"] else None,
            "dissociation_method": info["dissociation_method"] or None,
            "modification_parameters": info.get("modification_parameters"),
        }
        rows.append(row)

    if not rows:
        return None

    from qpx.core.data import RunSchema

    return pa.Table.from_pylist(rows, schema=RunSchema.get_arrow_schema())


# ---------------------------------------------------------------------------
# Main conversion
# ---------------------------------------------------------------------------


def find_parquet_files(proj_dir: Path) -> list[Path]:
    """Find all parquet files in psm/ or root."""
    psm_dir = proj_dir / "psm"
    if psm_dir.is_dir():
        files = list(psm_dir.glob("*.parquet"))
        if files:
            return files
    return list(proj_dir.glob("*.parquet"))


def find_sdrf(proj_dir: Path) -> Path | None:
    """Find SDRF file."""
    sdrf_dir = proj_dir / "sdrf"
    if sdrf_dir.is_dir():
        files = list(sdrf_dir.glob("*.sdrf.tsv"))
        if files:
            return files[0]
    return None


# ---------------------------------------------------------------------------
# QC: mass error check
# ---------------------------------------------------------------------------

DEFAULT_QC_TOLERANCE_DA = 0.5  # fallback when SDRF lacks precursor tolerance
QC_TOLERANCE_MULTIPLIER = 10  # flag PSMs exceeding 10x the search tolerance
MAX_OUTLIER_FRACTION = 0.20  # skip project if >20% of evaluated PSMs exceed threshold


def _check_mass_error_qc(
    output_dir: Path,
    tolerance_da: float = DEFAULT_QC_TOLERANCE_DA,
) -> dict:
    """Check the staged project's PSMs against its precursor mass tolerance."""
    psm_dir = escape_path(str(output_dir / "psm"))
    try:
        with duckdb.connect() as conn:
            sql = sql_build(
                "SELECT count(*), count(mass_error), count(*) FILTER (WHERE mass_error > ?) "
                "FROM (SELECT CASE WHEN isfinite(error) THEN error END AS mass_error "
                "FROM (SELECT abs(observed_mz - calculated_mz) AS error "
                "FROM parquet_scan('$path/**/*.parquet', hive_partitioning=false)))",
                path=psm_dir,
            )
            total, evaluated, outliers = conn.execute(sql, [tolerance_da * QC_TOLERANCE_MULTIPLIER]).fetchone()
    except duckdb.Error as exc:
        _log.error("QC check failed for %s: %s", output_dir, exc)
        return {"tolerance_da": tolerance_da, "status": "qc_error"}

    metrics = {
        "total_psms": total,
        "evaluated_psms": evaluated,
        "outlier_count": outliers,
        "tolerance_da": tolerance_da,
    }
    if not evaluated:
        _log.error("No PSMs have a calculable mass error in %s", output_dir)
        return {**metrics, "status": "qc_error"}
    fraction = outliers / evaluated
    return {
        **metrics,
        "outlier_pct": round(fraction * 100, 2),
        "status": "passed" if fraction <= MAX_OUTLIER_FRACTION else "qc_failed",
    }


def _normalize_psm_runs(table: pa.Table) -> pa.Table:
    """Use the same run names for the PSMs and SDRF, normalizing once per distinct value."""
    index = table.schema.get_field_index("run_file_name")
    runs = table.column(index).combine_chunks().dictionary_encode()
    names = pa.array([run_file_stem(value) for value in runs.dictionary.to_pylist()], type=pa.string())
    return table.set_column(index, "run_file_name", names.take(runs.indices))


def _write_psm_file(path: Path, psm_dir: Path, organism: str) -> set[str]:
    """Convert one MSNet file in batches, rejecting any missing scan identities."""
    size_mb = path.stat().st_size / (1024 * 1024)
    batch_size = 100_000 if size_mb > 2000 else 1_048_576
    offset = 0
    invalid_count = 0
    runs: set[str] = set()
    writer = PsmWriter(psm_dir)
    with pq.ParquetFile(path) as reader:
        _log.info("  %s (%.0f MB, %d row groups)", path.name, size_mb, reader.num_row_groups)
        scan_occurrence = _scan_column_occurrence(reader.schema_arrow, path)
        columns = _needed_column_names(reader.schema_arrow)
        for index, batch in enumerate(reader.iter_batches(batch_size=batch_size, columns=columns), start=1):
            scan_index = batch.schema.get_all_field_indices("scan")[scan_occurrence]
            scans, invalid_rows = _scan_array(batch.column(scan_index), offset)
            offset += batch.num_rows
            if invalid_rows:
                invalid_count += len(invalid_rows)
                _log.error("%s: %d rows without a scan number, from row %d", path, len(invalid_rows), invalid_rows[0])
            if not invalid_count:
                table = pa.Table.from_batches([batch])
                table = writer.align_table_to_schema(_normalize_psm_runs(convert_psm_table(table, scans)))
                runs.update(table.column("run_file_name").unique().to_pylist())
                # Organism is a Hive partition key, outside the PSM schema.
                table = table.append_column("organism", pa.repeat(organism, len(table)))
                with _psm_write_lock:
                    PsmWriter.write_partitioned(
                        table,
                        psm_dir,
                        partition_cols=["organism", "run_file_name"],
                        mode="append",
                    )
            if index % 5 == 0 or size_mb > 2000:
                _log.info("    batch %d: %d rows (total %d)", index, batch.num_rows, offset)
    if invalid_count:
        raise ValueError(f"{path}: {invalid_count} invalid scan values")
    return runs


def convert_project(
    proj_dir: Path,
    staged: Path,
) -> tuple[dict[str, dict], dict]:
    """Convert a project into its staging directory and run its QC."""
    if not proj_dir.is_dir():
        raise FileNotFoundError(f"Project directory not found: {proj_dir}")
    sdrf_path = find_sdrf(proj_dir)
    if not sdrf_path:
        raise FileNotFoundError(f"No SDRF found for {proj_dir.name}")

    sdrf_rows = parse_sdrf(sdrf_path)
    _require_label_free(sdrf_rows, sdrf_path)
    organism = extract_organism(sdrf_rows)
    precursor_tol_da = extract_precursor_tolerance_da(sdrf_rows)
    mod_params = extract_modification_params(sdrf_path)
    run_file_map = build_run_file_map(sdrf_rows)
    for info in run_file_map.values():
        info["modification_parameters"] = mod_params or None
    _log.info(
        "  Organism: %s, SDRF runs: %d, precursor tol: %.4f Da, mods: %d",
        organism,
        len(run_file_map),
        precursor_tol_da,
        len(mod_params),
    )

    pq_files = find_parquet_files(proj_dir)
    if not pq_files:
        raise FileNotFoundError(f"No parquet files found for {proj_dir.name}")
    runs: set[str] = set()
    for path in pq_files:
        runs.update(_write_psm_file(path, staged / "psm", organism))
    missing_runs = runs - run_file_map.keys()
    if missing_runs:
        raise ValueError(f"PSM run_file_name values absent from SDRF: {', '.join(sorted(missing_runs))}")

    qc = _check_mass_error_qc(staged, tolerance_da=precursor_tol_da)
    qc.update(project=proj_dir.name, organism=organism)
    return run_file_map, qc


def _write_metadata(
    output_dir: Path,
    all_run_file_maps: dict[str, dict],
    project_accessions: list[str],
):
    """Write sample, run, and dataset parquet files."""
    if all_run_file_maps:
        sample_table = build_sample_table(all_run_file_maps)
        if sample_table is not None:
            with SampleWriter(output_dir / "msnet.sample.parquet", creator="msnet") as writer:
                writer.write_table(sample_table)
            _log.info("Wrote sample.parquet: %d rows", sample_table.num_rows)

        run_table = build_run_table(all_run_file_maps)
        if run_table is not None:
            with RunWriter(output_dir / "msnet.run.parquet", creator="msnet") as writer:
                writer.write_table(run_table)
            _log.info("Wrote run.parquet: %d rows", run_table.num_rows)

    if project_accessions:
        accessions = list(dict.fromkeys(project_accessions))
        with DatasetWriter(output_dir / "msnet.dataset.parquet", creator="msnet") as writer:
            writer.write_batch(
                [
                    {
                        "project_accession": ";".join(accessions),
                        "software_name": "quantms/MSNet",
                        "creation_date": datetime.datetime.now().isoformat(),
                    }
                ]
            )
        _log.info("Wrote dataset.parquet: %d projects", len(accessions))


def _write_provenance(output_dir: Path):
    """Write provenance.parquet with pipeline steps."""
    provenance_rows = [
        {
            "step_order": 1,
            "step_category": "database_search",
            "step_name": "sequence_search",
            "tool_name": "Multiple (project-dependent)",
            "tool_version": None,
            "tool_uri": None,
            "parameters": None,
            "config": None,
            "output_views": ["psm"],
        },
        {
            "step_order": 2,
            "step_category": "psm_rescoring",
            "step_name": "msnet_rescoring",
            "tool_name": "MSNet",
            "tool_version": None,
            "tool_uri": "https://github.com/bigbio/MSNet",
            "parameters": None,
            "config": None,
            "output_views": ["psm"],
        },
        {
            "step_order": 3,
            "step_category": "conversion",
            "step_name": "msnet_to_qpx",
            "tool_name": "QPX convert_msnet.py",
            "tool_version": __version__,
            "tool_uri": None,
            "parameters": [
                {"key": "partition_by", "value": "organism, run_file_name"},
                {"key": "compression", "value": "zstd"},
            ],
            "config": None,
            "output_views": ["psm"],
        },
    ]
    with ProvenanceWriter(output_dir / "msnet.provenance.parquet", creator="qpx", compression="zstd") as writer:
        writer.write_batch(provenance_rows)
    _log.info("Wrote provenance.parquet: %d steps", len(provenance_rows))


def _write_ontology(output_dir: Path):
    """Write ontology.parquet with field mappings."""
    entries = field_ontology_entries(
        view="psm",
        resolved_mappings={
            "sequence": "sequence",
            "peptidoform": "peptidoform",
            "charge": "precursor_charge",
            "posterior_error_probability": "posterior_error_probability",
            "observed_mz": "exp_mass_to_charge",
            "calculated_mz": "cal_mass_to_charge",
            "rt": "retention_time",
            "is_decoy": "is_decoy",
            "predicted_rt": "predicted_rt",
        },
        tool_name="MSNet",
    )
    with OntologyWriter(output_dir / "msnet.ontology.parquet", creator="qpx", compression="zstd") as writer:
        writer.write_batch(entries)
    _log.info("Wrote ontology.parquet: %d entries", len(entries))


def _write_qc_report(output_dir: Path, all_qc_metrics: list[dict]):
    """Write QC report TSV summarising mass-error checks per project."""
    if not all_qc_metrics:
        return
    qc_path = output_dir / "msnet.qc_report.tsv"
    with open(qc_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "project",
                "organism",
                "tolerance_da",
                "total_psms",
                "evaluated_psms",
                "outlier_count",
                "outlier_pct",
                "status",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        for qc in sorted(all_qc_metrics, key=lambda x: x.get("project", "")):
            writer.writerow({k: qc.get(k) for k in writer.fieldnames})
    _log.info("Wrote QC report: %s (%d entries)", qc_path, len(all_qc_metrics))


# ---------------------------------------------------------------------------
# Parallel conversion orchestration
# ---------------------------------------------------------------------------


def _run_conversions(
    projects: list[str],
    msnet_dir: Path,
    output_dir: Path,
    proj_sizes: dict[str, int],
) -> tuple[int, int, int, list[str], dict[str, dict], list[dict]]:
    """Run project conversions (small in parallel, large sequentially).

    Returns (ok, qc_skipped, fail, project_accessions,
             all_run_file_maps, all_qc_metrics).
    """
    size_threshold = 500 * 1024 * 1024
    small = [p for p in projects if proj_sizes[p] < size_threshold]
    large = [p for p in projects if proj_sizes[p] >= size_threshold]
    _log.info("Converting %d projects (%d small, %d large) to %s", len(projects), len(small), len(large), output_dir)

    ok = 0
    fail = 0
    qc_skipped = 0
    project_accessions: list[str] = []
    all_run_file_maps: dict[str, dict] = {}
    all_qc_metrics: list[dict] = []
    run_projects: dict[str, str] = {}
    sample_projects: dict[str, str] = {}

    def _worker(task: tuple[str, Path]):
        proj, staged = task
        staged.mkdir()
        _log.info("Converting %s (%.0f MB)", proj, proj_sizes[proj] / (1024 * 1024))
        try:
            return convert_project(msnet_dir / proj, staged)
        except (OSError, ValueError, pa.ArrowException) as exc:
            _log.error("FAILED %s: %s", proj, exc)
            return None

    def _collect(task: tuple[str, Path], result):
        nonlocal ok, fail, qc_skipped
        proj, staged = task
        if result is None:
            fail += 1
            return
        rfm, qc = result
        all_qc_metrics.append(qc)
        if qc["status"] == "qc_error":
            _log.error("QC execution failed for %s", proj)
            fail += 1
            return
        if qc["status"] == "qc_failed":
            _log.error("QC FAILED %s: %.1f%% outliers (maximum %.1f%%)", proj, qc["outlier_pct"], MAX_OUTLIER_FRACTION * 100)
            qc_skipped += 1
            return

        samples = {info["sample_accession"] for info in rfm.values()} - {""}
        for kind, keys, seen in (("run_file_name", rfm.keys(), run_projects), ("sample_accession", samples, sample_projects)):
            if conflicts := sorted(keys & seen.keys()):
                detail = ", ".join(f"{key} (also in {seen[key]})" for key in conflicts)
                _log.error("FAILED %s: %s collision: %s", proj, kind, detail)
                fail += 1
                return

        for file in staged.rglob("*.parquet"):
            target = output_dir / file.relative_to(staged)
            target.parent.mkdir(parents=True, exist_ok=True)
            file.rename(target)
        run_projects.update(dict.fromkeys(rfm, proj))
        sample_projects.update(dict.fromkeys(samples, proj))
        all_run_file_maps.update(rfm)
        project_accessions.append(proj.split("-", 1)[0])
        ok += 1
        _log.info("QC passed %s: %.1f%% outliers (%d/%d)", proj, qc["outlier_pct"], qc["outlier_count"], qc["evaluated_psms"])

    with (
        TemporaryDirectory(prefix=".msnet-", dir=output_dir) as staging,
        ThreadPoolExecutor(max_workers=min(8, max(1, len(small))), thread_name_prefix="conv") as pool,
    ):
        tasks = [(proj, Path(staging) / str(index)) for index, proj in enumerate([*small, *large])]
        results = chain(pool.map(_worker, tasks[: len(small)]), map(_worker, tasks[len(small) :]))
        for task, result in zip(tasks, results, strict=True):
            _collect(task, result)
            rmtree(task[1])

    return ok, qc_skipped, fail, project_accessions, all_run_file_maps, all_qc_metrics


def main() -> int:
    """Convert the selected MSNet projects and return the process status."""
    parser = argparse.ArgumentParser(description="Convert MSNet projects to QPX dataset")
    parser.add_argument("--projects", nargs="+", help="Project names to convert")
    parser.add_argument("--all", action="store_true", help="Convert all local projects")
    parser.add_argument("--input", type=str, default=DEFAULT_MSNET_DIR, help="MSNet data directory")
    parser.add_argument("--output", type=str, default=DEFAULT_OUTPUT_DIR, help="Output directory")
    args = parser.parse_args()

    msnet_dir = Path(args.input)
    output_dir = Path(args.output)
    if any(path.is_file() for path in chain(output_dir.glob("msnet.*.parquet"), (output_dir / "psm").rglob("*.parquet"))):
        parser.error(f"Output directory already contains MSNet output: {output_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)

    projects = args.projects
    if args.all:
        projects = sorted([d.name for d in msnet_dir.iterdir() if d.is_dir() and find_sdrf(d) is not None])
    elif not projects:
        parser.error("Specify --projects or --all")

    proj_sizes = {}
    for proj in projects:
        proj_dir = msnet_dir / proj
        proj_sizes[proj] = sum(f.stat().st_size for f in proj_dir.rglob("*.parquet"))

    ok, qc_skipped, fail, project_accessions, all_run_file_maps, all_qc_metrics = _run_conversions(
        projects, msnet_dir, output_dir, proj_sizes
    )

    if ok:
        _log.info("Writing unified metadata files...")
        _write_metadata(output_dir, all_run_file_maps, project_accessions)
        _write_provenance(output_dir)
        _write_ontology(output_dir)
    _write_qc_report(output_dir, all_qc_metrics)

    _log.info("\nDone: %d converted, %d QC-skipped, %d failed", ok, qc_skipped, fail)
    return int(fail > 0)


if __name__ == "__main__":
    raise SystemExit(main())
