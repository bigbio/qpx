"""DIA-NN converter integration tests using small example dataset.

Runs the full DIA-NN conversion pipeline once (module scope) and validates
that feature.parquet, pg.parquet, and ontology.parquet are written with
correct schemas and plausible values.
"""

import re
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from tests.conftest import assert_pg_table_wellformed, read_view_table
from tests.converters.pg_ids_roundtrip import assert_softlink_valid, open_converted, pg_ids_by_sequence

EXAMPLES_DIR = Path(__file__).resolve().parent.parent / "examples" / "diann" / "small"

_REPORT = EXAMPLES_DIR / "diann_report.tsv"
_SDRF = EXAMPLES_DIR / "PXD019909-DIA.sdrf.tsv"
_PG_MATRIX = EXAMPLES_DIR / "diann_report.pg_matrix.tsv"
_MZML_TSV_DIR = EXAMPLES_DIR / "mzml"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _parse_scan_number(spectrum_id: str) -> int:
    """Extract numeric scan number from a SpectrumID string like
    'controllerType=0 controllerNumber=1 scan=42'.
    """
    m = re.search(r"scan=(\d+)", str(spectrum_id))
    return int(m.group(1)) if m else 0


def _prepare_ms_info_parquet(source_dir: Path, dest_dir: Path) -> None:
    """Convert *_mzml_info.tsv files into *_ms_info.parquet files.

    The feature adapter expects ``*_ms_info.parquet`` files with columns
    ``rt``, ``scan``, and ``precursor_mz``.  The test data ships as TSV
    with different column names, so this helper bridges the gap.
    """
    for tsv_path in source_dir.glob("*_mzml_info.tsv"):
        df = pd.read_csv(tsv_path, sep="\t")
        out = pd.DataFrame(
            {
                "rt": df["Retention_Time"].astype(float),
                "scan": df["SpectrumID"].apply(_parse_scan_number).astype(int),
                "precursor_mz": pd.to_numeric(df["Exp_Mass_To_Charge"], errors="coerce"),
            }
        )
        stem = tsv_path.stem.replace("_mzml_info", "")
        parquet_name = f"{stem}_ms_info.parquet"
        pq.write_table(pa.Table.from_pandas(out), str(dest_dir / parquet_name))


def _write_plexdia_inputs(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Write a two-channel DIA-NN report, PG matrix, and matching SDRF."""
    shared = {
        "Run": "run_A.RAW",
        "Protein.Group": "P1",
        "Protein.Names": "Protein 1",
        "Genes": "G1",
        "Modified.Sequence": "PEPTIDEK",
        "Stripped.Sequence": "PEPTIDEK",
        "Precursor.Id": "PEPTIDEK2",
        "Precursor.Charge": 2,
        "PEP": 0.001,
        "Global.Q.Value": 0.001,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
        "Proteotypic": 1,
        "RT": 10.0,
    }
    rows = [
        {
            **shared,
            "Channel": "L",
            "Q.Value": 0.002,
            "Precursor.Quantity": 100.0,
            "PG.Quantity": 1000.0,
            "PG.MaxLFQ": 900.0,
        },
        {
            **shared,
            "Channel": "H",
            "Q.Value": 0.003,
            "Precursor.Quantity": 200.0,
            "PG.Quantity": 2000.0,
            "PG.MaxLFQ": 1800.0,
        },
    ]
    report_path = tmp_path / "plexdia_report.tsv"
    pd.DataFrame(rows).to_csv(report_path, sep="\t", index=False)

    matrix_path = tmp_path / "plexdia_pg_matrix.tsv"
    pd.DataFrame(
        [
            {
                "Protein.Group": "P1",
                "Protein.Names": "Protein 1",
                "Genes": "G1",
                "run_A": 900.0,
            }
        ]
    ).to_csv(matrix_path, sep="\t", index=False)

    sdrf_path = tmp_path / "plexdia.sdrf.tsv"
    pd.DataFrame(
        [
            {
                "source name": "SAMPLE_L",
                "comment[data file]": "run_A.RAW",
                "comment[label]": "L",
            },
            {
                "source name": "SAMPLE_H",
                "comment[data file]": "run_A.RAW",
                "comment[label]": "H",
            },
        ]
    ).to_csv(sdrf_path, sep="\t", index=False)
    return report_path, matrix_path, sdrf_path


# ---------------------------------------------------------------------------
# Module-scoped fixture: run conversion once, share outputs across tests
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module", name="converted_output")
def _converted_output(tmp_path_factory):
    """Run DIA-NN conversion once for all tests in this module.

    Returns the output directory containing the generated Parquet files.
    If the test data is missing, all tests in this module are skipped.
    """
    from qpx.converters.diann.converter import DiaNNConverter

    if not _REPORT.exists():
        pytest.skip(f"Test data not found: {_REPORT}")

    output = tmp_path_factory.mktemp("diann_output")

    # Prepare ms_info parquet files from the shipped TSVs.
    mzml_parquet_dir = tmp_path_factory.mktemp("mzml_info")
    _prepare_ms_info_parquet(_MZML_TSV_DIR, mzml_parquet_dir)

    converter = DiaNNConverter(
        report_path=str(_REPORT),
        sdrf_path=str(_SDRF),
    )
    converter.convert_features(
        mzml_info_folder=str(mzml_parquet_dir),
        qvalue_threshold=0.05,
        output_folder=str(output),
        output_prefix="diann_test",
    )
    converter.convert_pg(
        pg_matrix_path=str(_PG_MATRIX),
        output_folder=str(output),
        output_prefix="diann_test",
    )
    converter.write_ontology(
        output_folder=output,
        prefix="diann_test",
    )

    return output


@pytest.fixture(scope="module", name="feature_table")
def _feature_table(converted_output):
    """Read the feature.parquet produced by the converter."""
    path = converted_output / "diann_test.feature.parquet"
    assert path.exists(), "feature.parquet was not produced"
    return read_view_table(str(path))


@pytest.fixture(scope="module")
def pg_table(converted_output):
    """Read the pg.parquet produced by the converter."""
    path = converted_output / "diann_test.pg.parquet"
    assert path.exists(), "pg.parquet was not produced"
    return read_view_table(str(path))


# ---------------------------------------------------------------------------
# Feature conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestDiaNNFeatureConversion:
    """Validate feature.parquet output from DIA-NN conversion."""

    def test_file_exists(self, converted_output):
        path = converted_output / "diann_test.feature.parquet"
        assert path.exists(), "feature.parquet was not created"

    def test_has_rows(self, feature_table):
        assert feature_table.num_rows > 0, "feature.parquet is empty"

    def test_rows_sort_by_protein_within_a_batch_of_runs(self, feature_table):
        """The fixture's runs make one batch, so its rows sort by protein first."""
        proteins = feature_table.column("anchor_protein").to_pylist()
        assert proteins == sorted(proteins, key=lambda protein: (protein is None, protein or ""))

    def test_sequence_values_are_nonempty(self, feature_table):
        sequences = feature_table.column("sequence").to_pylist()
        for seq in sequences:
            assert isinstance(seq, str) and len(seq) > 0, f"Expected non-empty string, got {seq!r}"

    def test_charge_values_are_valid(self, feature_table):
        charges = feature_table.column("charge").to_pylist()
        for charge in charges:
            assert 1 <= charge <= 10, f"Charge out of range: {charge}"

    def test_intensities_are_nonnegative(self, feature_table):
        rows = feature_table.column("intensities").to_pylist()
        for row_intensities in rows:
            assert row_intensities is not None and len(row_intensities) > 0
            for entry in row_intensities:
                assert entry["intensity"] >= 0, f"Negative intensity: {entry['intensity']}"

    def test_run_file_names_are_nonempty(self, feature_table):
        run_names = feature_table.column("run_file_name").to_pylist()
        for name in run_names:
            assert isinstance(name, str) and len(name) > 0

    def test_schema_validation(self, feature_table):
        """Verify that the output conforms to the FeatureSchema."""
        from qpx.core.data import FeatureSchema

        errors = FeatureSchema.validate(feature_table)
        assert not errors, f"Schema validation errors: {errors}"

    def test_ion_mobility_is_null_for_data_without_ion_mobility(self, feature_table):
        """The PXD019909 report has no ion mobility: IM, iIM, Predicted.IM and Predicted.iIM are 0 on every row."""
        assert feature_table.column("ion_mobility").null_count == feature_table.num_rows
        cv_names = {entry["cv_name"] for row in feature_table.column("cv_params").to_pylist() for entry in row or []}
        assert cv_names.isdisjoint({"iim", "predicted_im", "predicted_iim"})

    def test_quantity_quality_is_written_once_as_a_score(self, feature_table):
        """Quantity.Quality is the score diann_quantity_quality, not also a cv_params string."""
        scores = {entry["score_name"] for row in feature_table.column("additional_scores").to_pylist() for entry in row or []}
        cv_names = {entry["cv_name"] for row in feature_table.column("cv_params").to_pylist() for entry in row or []}
        assert "diann_quantity_quality" in scores
        assert "precursor_quantification_score" not in cv_names

    def test_mass_error_ppm_is_null_without_a_measured_mz(self, feature_table):
        """Null only when there is nothing to measure (bigbio/qpx#298).

        DIA-NN emits no mass-error column, so the value must be derived from the
        two m/z. This fixture carries no Precursor.Mz, so observed_mz is null and
        the ppm must be null too - never a fabricated 0.0.
        """
        assert "mass_error_ppm" in feature_table.schema.names
        observed = feature_table.column("observed_mz").to_pylist()
        errors = feature_table.column("mass_error_ppm").to_pylist()
        for obs, err in zip(observed, errors):
            if obs is None:
                assert err is None, "mass error reported without a measured m/z"

    def test_mass_error_ppm_matches_the_spec_formula(self, feature_table):
        """Whenever both m/z are positive the value is 1e6*(obs-calc)/calc."""
        calc = feature_table.column("calculated_mz").to_pylist()
        obs = feature_table.column("observed_mz").to_pylist()
        err = feature_table.column("mass_error_ppm").to_pylist()
        for c, o, e in zip(calc, obs, err):
            if c and o and c > 0 and o > 0:
                assert e is not None, "both m/z present but no mass error emitted"
                assert abs(e - (o - c) / c * 1e6) < 0.5, f"{e} does not match the spec formula"

    def test_precursor_qvalue_moves_to_typed_column(self, feature_table):
        """DIA-NN Q.Value is not mislabeled as a peptide-level q-value."""
        assert all(value is None for value in feature_table.column("peptide_qvalue").to_pylist())

        for value, scores in zip(
            feature_table.column("precursor_qvalue").to_pylist(), feature_table.column("additional_scores").to_pylist()
        ):
            by_name = {score["score_name"]: score["score_value"] for score in scores}
            assert "qvalue" not in by_name
            assert "precursor_qvalue" not in by_name
            assert 0.0 <= value <= 1.0, f"q-value out of range: {value}"


def test_plexdia_channel_details_prefer_the_channel_q_value(tmp_path):
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path, _, sdrf_path = _write_plexdia_inputs(tmp_path)
    report = pd.read_csv(report_path, sep="\t")
    report["Channel.Q.Value"] = [0.2, 0.3]
    report["Channel.Evidence"] = [1.5, 2.5]
    report.to_csv(report_path, sep="\t", index=False)
    output_path = tmp_path / "plexdia.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(diann_report=str(report_path), output_path=str(output_path), sdrf_path=str(sdrf_path))

    [row] = pq.read_table(output_path).to_pylist()
    assert [(e["label"], e["qvalue"], e["evidence"]) for e in row["channel_details"]] == [("H", 0.3, 2.5), ("L", 0.2, 1.5)]


def test_plexdia_feature_collapses_channels_into_one_row(tmp_path):
    """Channel rows for one precursor become one feature with two intensities."""
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path, _, sdrf_path = _write_plexdia_inputs(tmp_path)
    output_path = tmp_path / "plexdia.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            output_path=str(output_path),
            sdrf_path=str(sdrf_path),
            qvalue_threshold=0.01,
        )

    rows = read_view_table(output_path).to_pylist()
    assert len(rows) == 1
    assert rows[0]["run_file_name"] == "run_A"
    assert {entry["label"]: entry["intensity"] for entry in rows[0]["intensities"]} == {"L": 100.0, "H": 200.0}
    assert rows[0]["peptide_qvalue"] is None
    scores = {entry["score_name"]: entry["score_value"] for entry in rows[0]["additional_scores"]}
    assert rows[0]["precursor_qvalue"] == pytest.approx(0.002)
    assert "precursor_qvalue" not in scores
    assert rows[0]["representative_label"] == "L"
    assert [(entry["label"], entry["qvalue"]) for entry in rows[0]["channel_details"]] == [("H", 0.003), ("L", 0.002)]
    assert rows[0]["channel_details"][0]["rt"] == rows[0]["rt"]


# ---------------------------------------------------------------------------
# Protein group conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestDiaNNPgConversion:
    """Validate pg.parquet output from DIA-NN conversion."""

    def test_file_exists(self, converted_output):
        path = converted_output / "diann_test.pg.parquet"
        assert path.exists(), "pg.parquet was not created"

    def test_has_rows(self, pg_table):
        assert pg_table.num_rows > 0, "pg.parquet is empty"

    def test_pg_table_wellformed(self, pg_table):
        """grouped_runs, pg_accessions, anchor_protein, intensities are all well-formed."""
        assert_pg_table_wellformed(pg_table)

    def test_schema_validation(self, pg_table):
        """Verify that the output conforms to the PgSchema."""
        from qpx.core.data import PgSchema

        errors = PgSchema.validate(pg_table)
        assert not errors, f"Schema validation errors: {errors}"

    def test_rows_sort_by_protein_within_a_batch_of_runs(self, pg_table):
        """The fixture's runs make one batch, so its rows sort by protein, then run, label and id."""
        rows = pg_table.select(["anchor_protein", "anchor_run", "grouped_runs", "label", "pg_id"]).to_pylist()
        assert [row["anchor_run"] for row in rows] == [row["grouped_runs"][0] for row in rows]
        keys = [(row["anchor_protein"], row["anchor_run"], row["label"], row["pg_id"]) for row in rows]
        assert keys == sorted(keys)


def test_plexdia_pg_preserves_each_channel_quantity(tmp_path):
    """Protein-group aggregation must not discard all but the first channel."""
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    report_path, matrix_path, sdrf_path = _write_plexdia_inputs(tmp_path)
    output_path = tmp_path / "plexdia.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
            sdrf_path=str(sdrf_path),
        )

    # pg is flattened since 1.1: each channel is its own row (one row per label).
    rows = pq.read_table(output_path).to_pylist()
    assert len(rows) == 2
    assert all(row["grouped_runs"] == ["run_A"] for row in rows)
    assert {row["label"]: row["intensity"] for row in rows} == {"L": 1000.0, "H": 2000.0}
    assert {row["label"]: row["additional_intensities"][0]["intensities"][0]["intensity_value"] for row in rows} == {
        "L": 900.0,
        "H": 1800.0,
    }


@pytest.mark.parametrize("fallback_channel", ["L", "H"])
def test_plexdia_pg_quantification_method_matches_each_channel(tmp_path, fallback_channel):
    """A channel using MaxLFQ must not change another channel's quantity source."""
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    report_path, matrix_path, sdrf_path = _write_plexdia_inputs(tmp_path)
    report = pd.read_csv(report_path, sep="\t")
    report.loc[report["Channel"] == fallback_channel, "PG.Quantity"] = float("nan")
    report.to_csv(report_path, sep="\t", index=False)
    output_path = tmp_path / "mixed.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
            sdrf_path=str(sdrf_path),
        )

    rows = read_view_table(output_path).to_pylist()
    expected_intensities = {"L": 1000.0, "H": 2000.0}
    expected_intensities[fallback_channel] = {"L": 900.0, "H": 1800.0}[fallback_channel]
    assert len(rows) == 2
    assert {row["label"]: row["intensity"] for row in rows} == expected_intensities
    for row in rows:
        method = "PG.MaxLFQ" if row["label"] == fallback_channel else "PG.Quantity"
        assert row["cv_params"] == [{"cv_name": "quantification_method", "cv_value": method}]


def test_diann_pg_inconsistent_annotations_do_not_split_group(tmp_path):
    """One protein group with inconsistent per-precursor name/gene annotations
    must produce a single unique pg record, not duplicate-identity rows.

    Regression for bigbio/qpx#240: grouping on pg_names/gg_accessions split a
    group whose precursor rows carried different Genes/Protein.Names into records
    that shared the same (pg_accessions, grouped_runs, label) identity, colliding
    on pg_id and tripping the close-time uniqueness validator.
    """
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    shared = {
        "Run": "run_A",
        "Protein.Group": "P1;P2",
        "Protein.Names": "N1;N2",
        "PG.Quantity": 1000.0,
        "PG.MaxLFQ": 900.0,
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
    }
    report_path = tmp_path / "inconsistent_report.tsv"
    pd.DataFrame(
        [
            {**shared, "Genes": "G1;G2", "Stripped.Sequence": "PEPTIDEK", "Precursor.Id": "PEPTIDEK2"},
            {**shared, "Genes": "G1", "Stripped.Sequence": "PEPTIDER", "Precursor.Id": "PEPTIDER2"},
        ]
    ).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "inconsistent_pg_matrix.tsv"
    pd.DataFrame([{"Protein.Group": "P1;P2", "Protein.Names": "N1;N2", "Genes": "G1;G2", "run_A": 900.0}]).to_csv(
        matrix_path, sep="\t", index=False
    )

    output_path = tmp_path / "inconsistent.pg.parquet"
    # Without the fix, adapter.convert would raise at close time:
    # "Primary key (pg_id) has 1 duplicate row(s)".
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
        )

    table = pq.read_table(output_path)
    pg_ids = table.column("pg_id").to_pylist()
    assert table.num_rows == 1, "the single protein group must yield exactly one record"
    assert len(set(pg_ids)) == len(pg_ids), "pg_id must be unique"
    row = table.to_pylist()[0]
    assert row["pg_accessions"] == ["P1", "P2"]
    assert row["anchor_protein"] == "P1"


def test_diann_pg_distinct_groups_sharing_leader_get_distinct_ids(tmp_path):
    """Two DIFFERENT protein groups that share a leading protein must get
    DISTINCT pg_ids.

    The pg identity keys on the full pg_accessions membership, not on the leader
    alone, so ``P1;P2`` and ``P1;P3`` (same anchor ``P1``, same run, same label)
    are distinct groups and must not collide on pg_id.
    """
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    common = {
        "Run": "run_A",
        "PG.Quantity": 1000.0,
        "PG.MaxLFQ": 900.0,
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
    }
    report_path = tmp_path / "shared_leader_report.tsv"
    pd.DataFrame(
        [
            {
                **common,
                "Protein.Group": "P1;P2",
                "Protein.Names": "N1;N2",
                "Genes": "G1;G2",
                "Stripped.Sequence": "PEPTIDEK",
                "Precursor.Id": "PEPTIDEK2",
            },
            {
                **common,
                "Protein.Group": "P1;P3",
                "Protein.Names": "N1;N3",
                "Genes": "G1;G3",
                "Stripped.Sequence": "PEPTIDER",
                "Precursor.Id": "PEPTIDER2",
            },
        ]
    ).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "shared_leader_pg_matrix.tsv"
    pd.DataFrame(
        [
            {"Protein.Group": "P1;P2", "Protein.Names": "N1;N2", "Genes": "G1;G2", "run_A": 900.0},
            {"Protein.Group": "P1;P3", "Protein.Names": "N1;N3", "Genes": "G1;G3", "run_A": 800.0},
        ]
    ).to_csv(matrix_path, sep="\t", index=False)

    output_path = tmp_path / "shared_leader.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
        )

    table = pq.read_table(output_path)
    rows = table.to_pylist()
    assert table.num_rows == 2, "two distinct protein groups must yield two records"
    assert all(row["anchor_protein"] == "P1" for row in rows)
    pg_ids = table.column("pg_id").to_pylist()
    assert len(set(pg_ids)) == 2, "distinct membership must derive distinct pg_ids"


def test_diann_pg_membership_is_canonical_across_report_and_matrix(tmp_path):
    """Equivalent accession order/duplicates must collapse to one PG and use
    the same canonical key for the matrix lookup."""
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    shared = {
        "Run": "run_A",
        "Protein.Names": "N1;N2",
        "Genes": "G1;G2",
        "PG.Quantity": 1000.0,
        "PG.MaxLFQ": 900.0,
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
    }
    report_path = tmp_path / "canonical_report.tsv"
    pd.DataFrame(
        [
            {
                **shared,
                "Protein.Group": "P1;P2;P1",
                "Stripped.Sequence": "PEPTIDEK",
                "Precursor.Id": "PEPTIDEK2",
            },
            {
                **shared,
                "Protein.Group": "P2;P1",
                "Stripped.Sequence": "PEPTIDER",
                "Precursor.Id": "PEPTIDER2",
            },
        ]
    ).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "canonical_pg_matrix.tsv"
    pd.DataFrame([{"Protein.Group": "P2;P1", "Protein.Names": "N2;N1", "Genes": "G2;G1", "run_A": 900.0}]).to_csv(
        matrix_path, sep="\t", index=False
    )

    output_path = tmp_path / "canonical.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
        )

    rows = pq.read_table(output_path).to_pylist()
    assert len(rows) == 1
    assert rows[0]["pg_accessions"] == ["P1", "P2"]
    assert rows[0]["anchor_protein"] == "P1"


def test_diann_maxlfq_fallback_keeps_experimental_label(tmp_path):
    """MaxLFQ-only PG output remains joinable to an LFQ run sample."""
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    report_path = tmp_path / "maxlfq_report.tsv"
    pd.DataFrame(
        [
            {
                "Run": "run_A",
                "Protein.Group": "P1",
                "Protein.Names": "Protein 1",
                "Genes": "G1",
                "PG.MaxLFQ": 700.0,
                "Modified.Sequence": "PEPTIDEK",
                "Stripped.Sequence": "PEPTIDEK",
                "Precursor.Id": "PEPTIDEK2",
                "Precursor.Charge": 2,
                "Q.Value": 0.002,
                "PG.Q.Value": 0.002,
                "Global.PG.Q.Value": 0.003,
                "GG.Q.Value": 0.004,
                "Proteotypic": 1,
                "Precursor.Quantity": 100.0,
            }
        ]
    ).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "maxlfq_pg_matrix.tsv"
    pd.DataFrame(
        [
            {
                "Protein.Group": "P1",
                "Protein.Names": "Protein 1",
                "Genes": "G1",
                "run_A": 700.0,
            }
        ]
    ).to_csv(matrix_path, sep="\t", index=False)

    output_path = tmp_path / "maxlfq.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
        )

    row = pq.read_table(output_path).to_pylist()[0]
    assert row["label"] == "LFQ"
    assert row["intensity"] == 700.0
    assert row["additional_intensities"] is None


def _pg_rows_single_run(
    tmp_path: Path,
    report_rows: list[dict],
    *,
    matrix_rows: list[dict] | None = None,
    qvalue_threshold: float = 0.01,
) -> list[dict]:
    """Convert a synthetic single-run DIA-NN report+matrix and return pg rows."""
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    report_path = tmp_path / "report.tsv"
    pd.DataFrame(report_rows).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "pg_matrix.tsv"
    pd.DataFrame(matrix_rows or [{"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": 900.0}]).to_csv(
        matrix_path, sep="\t", index=False
    )
    output_path = tmp_path / "out.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
            qvalue_threshold=qvalue_threshold,
        )
    return read_view_table(output_path).to_pylist()


def test_diann_pg_threshold_keeps_groups_above_pg_qvalue(tmp_path):
    """The threshold filters precursors, never protein-group q-values.

    Regression for bigbio/qpx#342: the pg view cut groups on Global.PG.Q.Value,
    so a pipeline's 5% precursor threshold dropped groups that the feature view
    kept. A group with confident precursors is kept with its PG q-value.
    """
    base = {
        "Run": "run_A",
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "GG.Q.Value": 0.004,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
        "PG.Quantity": 1000.0,
        "PG.MaxLFQ": 900.0,
    }
    rows = [
        # Confident group (Global.PG.Q.Value = 0.003 <= 0.01): kept
        {
            **base,
            "Protein.Group": "P1",
            "Protein.Names": "N1",
            "Genes": "G1",
            "Global.PG.Q.Value": 0.003,
            "Stripped.Sequence": "PEPTIDEK",
            "Precursor.Id": "PEPTIDEK2",
        },
        # Global.PG.Q.Value = 0.50 > 0.01, precursor Q.Value = 0.002: kept
        {
            **base,
            "Protein.Group": "P2",
            "Protein.Names": "N2",
            "Genes": "G2",
            "Global.PG.Q.Value": 0.50,
            "Stripped.Sequence": "PEPTIDER",
            "Precursor.Id": "PEPTIDER2",
        },
    ]
    matrix = [
        {"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": 900.0},
        {"Protein.Group": "P2", "Protein.Names": "N2", "Genes": "G2", "run_A": 800.0},
    ]
    out = _pg_rows_single_run(tmp_path, rows, matrix_rows=matrix, qvalue_threshold=0.01)
    global_qvalues = {tuple(row["pg_accessions"]): row["global_qvalue"] for row in out}
    assert global_qvalues == {("P1",): pytest.approx(0.003), ("P2",): pytest.approx(0.50)}


def test_diann_pg_without_qvalue_columns(tmp_path):
    """Reports without q-value columns convert unfiltered; a threshold needs Q.Value.

    Older DIA-NN reports may omit Global.PG.Q.Value / PG.Q.Value entirely
    (bigbio/qpx#241 guard).
    """
    rows = [
        {
            "Run": "run_A",
            "Protein.Group": "P1",
            "Protein.Names": "N1",
            "Genes": "G1",
            "Precursor.Charge": 2,
            "Proteotypic": 1,
            "Precursor.Quantity": 100.0,
            "PG.Quantity": 1000.0,
            "PG.MaxLFQ": 900.0,
            "Stripped.Sequence": "PEPTIDEK",
            "Precursor.Id": "PEPTIDEK2",
        }
    ]
    out = _pg_rows_single_run(tmp_path, rows, qvalue_threshold=None)
    assert len(out) == 1
    assert out[0]["pg_qvalue"] is None
    with pytest.raises(ValueError, match=r"Q\.Value"):
        _pg_rows_single_run(tmp_path, rows, qvalue_threshold=0.01)


def _feature_rows_single_run(
    tmp_path: Path,
    report_rows: list[dict],
    *,
    qvalue_threshold: float | None = None,
) -> list[dict]:
    """Convert a synthetic single-run DIA-NN report and return feature rows."""
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path = tmp_path / "report.tsv"
    pd.DataFrame(report_rows).to_csv(report_path, sep="\t", index=False)
    output_path = tmp_path / "out.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            output_path=str(output_path),
            qvalue_threshold=qvalue_threshold,
        )
    return read_view_table(output_path).to_pylist()


def _two_precursor_report_rows() -> list[dict]:
    """Two precursors in one run: one confident, one with a high Q.Value/PG.Q.Value."""
    shared = {
        "Run": "run_A",
        "Precursor.Charge": 2,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
        "PG.Quantity": 1000.0,
        "PG.MaxLFQ": 900.0,
    }
    return [
        {
            **shared,
            "Protein.Group": "P1",
            "Protein.Names": "N1",
            "Genes": "G1",
            "Modified.Sequence": "PEPTIDEK",
            "Stripped.Sequence": "PEPTIDEK",
            "Precursor.Id": "PEPTIDEK2",
            "Q.Value": 0.002,
            "PG.Q.Value": 0.002,
            "Global.PG.Q.Value": 0.003,
            "GG.Q.Value": 0.004,
        },
        {
            **shared,
            "Protein.Group": "P2",
            "Protein.Names": "N2",
            "Genes": "G2",
            "Modified.Sequence": "PEPTIDER",
            "Stripped.Sequence": "PEPTIDER",
            "Precursor.Id": "PEPTIDER2",
            "Q.Value": 0.50,
            "PG.Q.Value": 0.50,
            "Global.PG.Q.Value": 0.50,
            "GG.Q.Value": 0.50,
        },
    ]


def test_diann_empty_channel_column_is_treated_as_label_free(tmp_path):
    """DIA-NN writes an all-empty Channel column in real LFQ reports."""
    rows = [{**row, "Channel": ""} for row in _two_precursor_report_rows()]

    feature_rows = _feature_rows_single_run(tmp_path, rows)

    assert len(feature_rows) == 2
    assert all(row["intensities"][0]["label"] == "LFQ" for row in feature_rows)


def test_diann_mixed_empty_and_populated_channels_are_rejected(tmp_path):
    """A partially missing multiplex channel remains ambiguous and must fail."""
    rows = _two_precursor_report_rows()
    rows[0]["Channel"] = "1"
    rows[1]["Channel"] = ""

    with pytest.raises(ValueError, match="empty channel identifier"):
        _feature_rows_single_run(tmp_path, rows)


def test_diann_default_conversion_applies_no_qvalue_filter(tmp_path):
    """Default conversion (no --qvalue-threshold) emits every row as reported.

    bigbio/qpx#241: filtering is opt-in. DIA-NN already FDR-filters its main
    report and all q-value columns are carried through, so with no threshold the
    converter must keep even a deliberately high-Q.Value precursor and a
    high-PG.Q.Value protein group. Both views are consistent — neither filters.
    """
    rows = _two_precursor_report_rows()
    matrix = [
        {"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": 900.0},
        {"Protein.Group": "P2", "Protein.Names": "N2", "Genes": "G2", "run_A": 800.0},
    ]

    # Feature view: both precursors kept, including the Q.Value=0.50 one.
    feature_rows = _feature_rows_single_run(tmp_path, rows)
    feature_seqs = {row["sequence"] for row in feature_rows}
    assert feature_seqs == {"PEPTIDEK", "PEPTIDER"}, "no-filter default must keep the high-Q.Value precursor"

    # PG view: both groups kept, including the Global.PG.Q.Value=0.50 one.
    pg_rows = _pg_rows_single_run(tmp_path, rows, matrix_rows=matrix, qvalue_threshold=None)
    pg_accessions = {tuple(row["pg_accessions"]) for row in pg_rows}
    assert pg_accessions == {("P1",), ("P2",)}, "no-filter default must keep the high-PG.Q.Value group"


def test_diann_feature_without_qvalue_converts_when_unfiltered(tmp_path):
    """Q.Value is optional when no precursor q-value filter is requested."""
    rows = [{**row, "Channel": str(index)} for index, row in enumerate(_two_precursor_report_rows())]
    for row in rows:
        row.pop("Q.Value")

    feature_rows = _feature_rows_single_run(tmp_path, rows)

    assert len(feature_rows) == 2
    assert all(row["precursor_qvalue"] is None for row in feature_rows)
    assert all(all(score["score_name"] != "precursor_qvalue" for score in row["additional_scores"]) for row in feature_rows)


def test_diann_feature_threshold_requires_qvalue(tmp_path):
    """Filtering without DIA-NN Q.Value fails with an explicit error."""
    rows = _two_precursor_report_rows()
    for row in rows:
        row.pop("Q.Value")

    with pytest.raises(ValueError, match=r"Q\.Value"):
        _feature_rows_single_run(tmp_path, rows, qvalue_threshold=0.01)


def test_diann_threshold_filters_both_views_on_precursor_qvalue(tmp_path):
    """A supplied threshold filters the feature and pg views on precursor Q.Value.

    bigbio/qpx#241, #342: when --qvalue-threshold IS given, both views drop the
    sub-threshold precursor, so its protein group has no pg row either.
    """
    rows = _two_precursor_report_rows()
    matrix = [
        {"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": 900.0},
        {"Protein.Group": "P2", "Protein.Names": "N2", "Genes": "G2", "run_A": 800.0},
    ]

    # Feature view filters on precursor Q.Value: the 0.50 precursor is dropped.
    feature_rows = _feature_rows_single_run(tmp_path, rows, qvalue_threshold=0.01)
    feature_seqs = {row["sequence"] for row in feature_rows}
    assert feature_seqs == {"PEPTIDEK"}, "threshold must drop the high-Q.Value precursor from the feature view"

    # PG view aggregates the same precursors: P2's only precursor is dropped.
    pg_rows = _pg_rows_single_run(tmp_path, rows, matrix_rows=matrix, qvalue_threshold=0.01)
    pg_accessions = {tuple(row["pg_accessions"]) for row in pg_rows}
    assert pg_accessions == {("P1",)}, "threshold must drop the group whose precursors are all above it"


def test_diann_pg_conflicting_quantities_are_deterministic(tmp_path):
    """Merged rows disagreeing on PG.Quantity must yield a deterministic value.

    Regression for the Codex HIGH finding: the group's quantity was taken from
    whichever row appeared first, and the source SQL has no ORDER BY, so the
    emitted intensity was nondeterministic when annotation-inconsistent rows
    carried different quantities. The adapter now takes the max of the finite
    values, so row order cannot change the result.
    """
    base = {
        "Run": "run_A",
        "Protein.Group": "P1;P2",
        "Protein.Names": "N1;N2",
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
    }
    # Same protein group + run, inconsistent Genes annotation, DIFFERENT quantities.
    rows = [
        {
            **base,
            "Genes": "G1;G2",
            "PG.Quantity": 1000.0,
            "PG.MaxLFQ": 900.0,
            "Stripped.Sequence": "PEPTIDEK",
            "Precursor.Id": "PEPTIDEK2",
        },
        {
            **base,
            "Genes": "G1",
            "PG.Quantity": 3000.0,
            "PG.MaxLFQ": 2500.0,
            "Stripped.Sequence": "PEPTIDER",
            "Precursor.Id": "PEPTIDER2",
        },
    ]
    matrix = [{"Protein.Group": "P1;P2", "Protein.Names": "N1;N2", "Genes": "G1;G2", "run_A": 900.0}]

    out = _pg_rows_single_run(tmp_path, rows, matrix_rows=matrix)
    # Reversed row order must give the identical result.
    out_reversed = _pg_rows_single_run(tmp_path, list(reversed(rows)), matrix_rows=matrix)

    assert len(out) == 1 and len(out_reversed) == 1
    assert out[0]["intensity"] == 3000.0, "primary intensity must be the deterministic max of the finite values"
    assert out[0]["intensity"] == out_reversed[0]["intensity"], "result must not depend on row order"
    assert out[0]["additional_intensities"][0]["intensities"][0]["intensity_value"] == 2500.0


def test_diann_feature_observed_mz_is_null_without_mz_source(tmp_path):
    """observed_mz must be NULL (not 0.0) when the report lacks Precursor.Mz and
    no mzml_info_folder is provided.

    Regression for bigbio/qpx#244: a sentinel 0.0 looks like a real measurement
    and corrupts downstream mass-error / PPM math; a truthful NULL propagates as
    "unknown".
    """
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path = tmp_path / "no_mz_report.tsv"
    pd.DataFrame(
        [
            {
                "Run": "run_A",
                "Protein.Group": "P1",
                "Genes": "G1",
                "Modified.Sequence": "PEPTIDEK",
                "Stripped.Sequence": "PEPTIDEK",
                "Precursor.Charge": 2,
                "Q.Value": 0.002,
                "Precursor.Quantity": 100.0,
                "RT": 10.0,
            }
        ]
    ).to_csv(report_path, sep="\t", index=False)

    output_path = tmp_path / "no_mz.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            output_path=str(output_path),
            qvalue_threshold=0.01,
        )

    rows = pq.read_table(output_path).to_pylist()
    assert len(rows) == 1
    assert rows[0]["observed_mz"] is None, "absent observed_mz must be NULL, not a 0.0 sentinel"


def test_diann_feature_ion_mobility_is_null_without_ion_mobility_data(tmp_path):
    """DIA-NN reports IM, Predicted.IM and Predicted.iIM as 0 for data acquired without IMS.

    DIA-NN 1.8 also writes iIM = 0: all 195,691 PXD036609 features had
    ion_mobility 0.0 and the three cv values '0'. DIA-NN 2.x keeps a library iIM
    (0.75 to 1.38 on every row of the plexDIA MSV000093870). A 1/K0 or drift time
    is never 0: each zero is null or left out, while a library iIM and a measured
    ion mobility are kept.
    """
    zero_im_columns = ("IM", "IM.Start", "IM.Stop", "Predicted.IM", "Predicted.iIM")
    diann_18, measured = _two_precursor_report_rows()
    diann_2x = {**measured, "Modified.Sequence": "PEPTIDEA", "Stripped.Sequence": "PEPTIDEA", "Precursor.Id": "PEPTIDEA2"}
    diann_18.update(dict.fromkeys(zero_im_columns, 0.0), iIM=0.0)
    diann_2x.update(dict.fromkeys(zero_im_columns, 0.0), iIM=1.05)
    measured.update({"IM": 0.95, "IM.Start": 0.93, "IM.Stop": 0.97, "iIM": 0.9, "Predicted.IM": 0.96, "Predicted.iIM": 0.91})

    rows = {row["sequence"]: row for row in _feature_rows_single_run(tmp_path, [diann_18, measured, diann_2x])}

    def ion_mobility(row):
        cv = {entry["cv_name"]: entry["cv_value"] for entry in row["cv_params"] or []}
        fields = tuple(row[field] for field in ("ion_mobility", "ion_mobility_start", "ion_mobility_stop"))
        return fields, {name: cv.get(name) for name in ("iim", "predicted_im", "predicted_iim")}

    assert ion_mobility(rows["PEPTIDEK"]) == ((None, None, None), {"iim": None, "predicted_im": None, "predicted_iim": None})
    assert ion_mobility(rows["PEPTIDEA"]) == ((None, None, None), {"iim": "1.05", "predicted_im": None, "predicted_iim": None})
    fields, cv = ion_mobility(rows["PEPTIDER"])
    assert fields == pytest.approx((0.95, 0.93, 0.97))
    assert cv == {"iim": "0.9", "predicted_im": "0.96", "predicted_iim": "0.91"}


def test_diann_irt_is_only_the_irt_column(tmp_path):
    """iRT fills feature.irt and is not repeated in cv_params (#377)."""
    rows = _two_precursor_report_rows()
    rows[0].update({"iRT": 41.25, "Predicted.iRT": 40.5})

    features = {row["sequence"]: row for row in _feature_rows_single_run(tmp_path, rows)}

    assert features["PEPTIDEK"]["irt"] == pytest.approx(41.25)
    assert {entry["cv_name"] for entry in features["PEPTIDEK"]["cv_params"]} == {"proteotypic", "predicted_irt"}
    assert features["PEPTIDER"]["irt"] is None


def test_diann_library_decoys_drop_the_caret_and_keep_distinct_ids(tmp_path):
    """DIA-NN 2.x writes a library decoy with ^ and the decoy sequence generated from its parent.

    Two PXD019777 reports with --report-decoys held 119 and 362 (sequence, charge, run) keys
    shared by a library decoy and a target or a generated decoy; the first four rows below
    come from them. A BXD mouse report had a generated decoy with a target's sequence, the
    decoy of one tubulin isoform being another's peptide (third row). The ^ is not a residue,
    and is_decoy with is_library_decoy keeps the feature ids apart.
    """
    shared = {"Run": "run_A", "Precursor.Charge": 2, "Genes": "G1", "Q.Value": 0.001, "Precursor.Quantity": 100.0}

    def row(modified, protein, decoy, lib_index):
        stripped = re.sub(r"\(.*?\)|\^", "", modified)
        return {
            **shared,
            "Protein.Group": protein,
            "Modified.Sequence": modified,
            "Stripped.Sequence": stripped,
            "Precursor.Id": f"{modified}2",
            "Decoy": decoy,
            "Precursor.Lib.Index": lib_index,
        }

    report = [
        row("AILMDLEPGTMDSVR", "P29514", 0, 3630),
        row("^AILMDLEPGTMDSVR", "P29513", 1, 87366),
        row("AILMDLEPGTMDSVR", "P29513", 1, 2830),
        row("AHGFVDALER", "Q96I24", 1, 1956),
        row("^AHGFVDALER", "Q96I24", 1, 88890),
        row("^(UniMod:1)MEPSM(UniMod:35)K", "P1", 1, 87214),
    ]
    features = _feature_rows_single_run(tmp_path, report)

    assert len({feature["feature_id"] for feature in features}) == len(report)
    by_key = {(f["peptidoform"], f["is_decoy"], f["is_library_decoy"]): f for f in features}
    assert set(by_key) == {
        ("AILMDLEPGTMDSVR", False, False),
        ("AILMDLEPGTMDSVR", True, True),
        ("AILMDLEPGTMDSVR", True, False),
        ("AHGFVDALER", True, False),
        ("AHGFVDALER", True, True),
        ("[UNIMOD:1]-MEPSM[UNIMOD:35]K", True, True),
    }
    lib_index = {
        key: {entry["cv_name"]: entry["cv_value"] for entry in feature["cv_params"]}["diann_precursor_lib_index"]
        for key, feature in by_key.items()
    }
    assert lib_index[("AHGFVDALER", True, False)] == "1956"
    assert lib_index[("AHGFVDALER", True, True)] == "88890"
    modified = by_key[("[UNIMOD:1]-MEPSM[UNIMOD:35]K", True, True)]
    sites = {
        (mod["accession"], pos["position"], pos["amino_acid"]) for mod in modified["modifications"] for pos in mod["positions"]
    }
    assert ("UNIMOD:35", 5, "M") in sites


def test_diann_feature_warns_on_report_runs_missing_from_the_sdrf(tmp_path, caplog):
    """A report run the SDRF does not list, such as the '-PRM' run of DIA-NN --hybrid, is warned about.

    Its features are written, but no run or sample row describes them.
    """
    import logging

    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    quantified, _ = _two_precursor_report_rows()
    report_path = tmp_path / "report.tsv"
    pd.DataFrame([quantified, {**quantified, "Run": "run_A-PRM"}]).to_csv(report_path, sep="\t", index=False)
    sdrf_path = tmp_path / "hybrid.sdrf.tsv"
    pd.DataFrame([{"source name": "S1", "comment[data file]": "run_A.raw"}]).to_csv(sdrf_path, sep="\t", index=False)
    output_path = tmp_path / "out.feature.parquet"

    with caplog.at_level(logging.WARNING), DiannFeatureAdapter() as adapter:
        adapter.convert(diann_report=str(report_path), output_path=str(output_path), sdrf_path=str(sdrf_path))

    assert set(pq.read_table(output_path).column("run_file_name").to_pylist()) == {"run_A", "run_A-PRM"}
    [warning] = [rec.getMessage() for rec in caplog.records if "not in the SDRF" in rec.getMessage()]
    assert warning.endswith(": run_A-PRM")


def test_diann_hybrid_prm_run_without_ms_info_is_dropped_but_still_named_for_the_sdrf(tmp_path, caplog):
    """With an MS-info folder, a '-PRM' run, which has no MS-info file, loses its features.

    Its protein groups are still written, so the SDRF warning keeps naming it beside the dropped-run warning.
    """
    import logging

    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    quantified, _ = _two_precursor_report_rows()
    report_path = tmp_path / "report.tsv"
    pd.DataFrame([quantified, {**quantified, "Run": "run_A-PRM"}]).to_csv(report_path, sep="\t", index=False)
    sdrf_path = tmp_path / "hybrid.sdrf.tsv"
    pd.DataFrame([{"source name": "S1", "comment[data file]": "run_A.raw"}]).to_csv(sdrf_path, sep="\t", index=False)
    ms_info_dir = tmp_path / "ms_info"
    ms_info_dir.mkdir()
    pd.DataFrame({"rt": [10.0], "scan": [1], "precursor_mz": [500.0]}).to_parquet(
        ms_info_dir / "run_A_ms_info.parquet", index=False
    )
    output_path = tmp_path / "out.feature.parquet"

    with caplog.at_level(logging.WARNING), DiannFeatureAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            output_path=str(output_path),
            sdrf_path=str(sdrf_path),
            mzml_info_folder=str(ms_info_dir),
        )

    assert set(pq.read_table(output_path).column("run_file_name").to_pylist()) == {"run_A"}
    messages = [rec.getMessage() for rec in caplog.records]
    [dropped] = [message for message in messages if "*_ms_info.parquet" in message]
    [missing] = [message for message in messages if "not in the SDRF" in message]
    assert dropped.endswith(": run_A-PRM")
    assert missing.endswith(": run_A-PRM")


@pytest.mark.parametrize("own", [{"13": 1300, "3": 300}, {"a": 1, "a_ms_info": 2}])
def test_diann_run_takes_its_own_ms_info(tmp_path, own):
    """Run 3 takes no scan of run 13, whose MS-info file name ends with the name of its own, nor run a of a_ms_info."""
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    quantified, _ = _two_precursor_report_rows()
    report_path = tmp_path / "report.tsv"
    pd.DataFrame([{**quantified, "Run": run, "RT": 10.0} for run in own]).to_csv(report_path, sep="\t", index=False)
    ms_info_dir = tmp_path / "ms_info"
    ms_info_dir.mkdir()
    for run, scan in own.items():
        pd.DataFrame({"rt": [600.0], "scan": [str(scan)], "precursor_mz": [500.0]}).to_parquet(
            ms_info_dir / f"{run}_ms_info.parquet", index=False
        )
    output_path = tmp_path / "out.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(diann_report=str(report_path), output_path=str(output_path), mzml_info_folder=str(ms_info_dir))
    scans = {row["run_file_name"]: row["scan"] for row in pq.read_table(output_path).to_pylist()}
    assert scans == {run: [scan] for run, scan in own.items()}


def test_diann_feature_warns_on_runs_missing_ms_info(tmp_path, caplog):
    """A report Run without a matching *_ms_info.parquet must be warned about.

    Regression for bigbio/qpx#244: such runs are silently dropped from
    feature.parquet; the drop is unchanged but now visible in the logs.
    """
    import logging

    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    shared = {
        "Protein.Group": "P1",
        "Genes": "G1",
        "Modified.Sequence": "PEPTIDEK",
        "Stripped.Sequence": "PEPTIDEK",
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "Precursor.Quantity": 100.0,
        "RT": 10.0,
    }
    report_path = tmp_path / "two_run_report.tsv"
    pd.DataFrame(
        [
            {**shared, "Run": "run_A"},
            {**shared, "Run": "run_B"},  # no ms_info file for run_B
        ]
    ).to_csv(report_path, sep="\t", index=False)

    # Provide an ms_info file for run_A only.
    ms_info_dir = tmp_path / "ms_info"
    ms_info_dir.mkdir()
    pq.write_table(
        pa.Table.from_pandas(pd.DataFrame({"rt": [10.0], "scan": [1], "precursor_mz": [500.0]})),
        str(ms_info_dir / "run_A_ms_info.parquet"),
    )

    output_path = tmp_path / "two_run.feature.parquet"
    with caplog.at_level(logging.WARNING):
        with DiannFeatureAdapter() as adapter:
            adapter.convert(
                diann_report=str(report_path),
                output_path=str(output_path),
                mzml_info_folder=str(ms_info_dir),
                qvalue_threshold=0.01,
            )

    run_names = set(pq.read_table(output_path).column("run_file_name").to_pylist())
    assert run_names == {"run_A"}, "run_B has no ms_info and is dropped (unchanged behaviour)"
    assert any("run_B" in rec.message and "dropped" in rec.message for rec in caplog.records), (
        "dropped run must be reported in a warning"
    )


# ---------------------------------------------------------------------------
# Ontology conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestDiaNNOntologyConversion:
    """Validate ontology.parquet output from DIA-NN conversion.

    The ontology file is only written when scores are discovered during
    conversion. It may legitimately not exist if no scores were tracked.
    """

    def test_ontology_file_exists_or_no_scores(self, converted_output):
        path = converted_output / "diann_test.ontology.parquet"
        assert path.exists(), "ontology.parquet not written (no scores discovered)"

        table = pq.read_table(str(path))
        assert table.num_rows > 0, "ontology.parquet exists but is empty"

    def test_ontology_columns(self, converted_output):
        path = converted_output / "diann_test.ontology.parquet"
        assert path.exists(), "ontology.parquet not written (no scores discovered)"

        table = pq.read_table(str(path))
        column_names = set(table.column_names)
        expected = {"field_name", "view"}
        missing = expected - column_names
        assert not missing, f"Missing ontology columns: {missing}"

        entries = [row for row in table.to_pylist() if row["field_name"] == "precursor_qvalue" and row["view"] == "feature"]
        assert len(entries) == 1
        assert entries[0]["ontology_name"] == "precursor q-value"
        assert entries[0]["ontology_accession"] is None
        assert entries[0]["source_column_name"] == "Q.Value"
        assert entries[0]["source_tool"] == "DIA-NN"

    def test_copied_scores_and_intensities_name_their_report_column(self, converted_output):
        """A score or additional intensity copied from a report column names it; a field QPX derives names none."""
        table = pq.read_table(str(converted_output / "diann_test.ontology.parquet"))
        rows = {(row["view"], row["field_name"]): row for row in table.to_pylist()}
        expected = {
            ("feature", "diann_cscore"): "CScore",
            ("feature", "diann_lib_pg_qvalue"): "Lib.PG.Q.Value",
            ("feature", "pg_maxlfq"): "PG.MaxLFQ",
            ("pg", "maxlfq"): "PG.MaxLFQ",
            ("pg", "normalize_intensity"): "PG.Normalised",
            ("pg", "genes_maxlfq"): "Genes.MaxLFQ",
            ("pg", "genes_quantity"): "Genes.Quantity",
            ("pg", "protein_qvalue"): "Protein.Q.Value",
        }
        assert {key: (rows[key]["source_column_name"], rows[key]["source_tool"]) for key in expected} == {
            key: (column, "DIA-NN") for key, column in expected.items()
        }
        assert rows[("feature", "anchor_protein")]["source_column_name"] is None

    @pytest.mark.parametrize(
        ("report_run", "fallback_quantity", "expected_source"),
        [
            pytest.param(None, 10.0, (None, None), id="matrix-only-maxlfq"),
            pytest.param("run_C", 10.0, (None, None), id="mixed-sources"),
            pytest.param("run_A", 10.0, (None, None), id="matrix-in-second-batch"),
            pytest.param("run_A", None, ("PG.MaxLFQ", "DIA-NN"), id="matrix-only-for-primary"),
        ],
    )
    def test_maxlfq_source_column_with_pg_matrix(self, tmp_path, monkeypatch, report_run, fallback_quantity, expected_source):
        """Only matrix values emitted as additional MaxLFQ clear the ontology source column."""
        from click.testing import CliRunner

        from qpx.cli.convert import convert

        monkeypatch.setattr("qpx.converters.diann.converter.report_batch_rows", lambda _: 1)
        report = tmp_path / "report.tsv"
        rows = [
            _diann_row(**{"Run": "run_B", "Modified.Sequence": "PEPTIDEK", "PG.Quantity": fallback_quantity, "PG.MaxLFQ": 0.0})
        ]
        if report_run is not None:
            rows.append(
                _diann_row(
                    **{
                        "Run": report_run,
                        "Protein.Group": "P2",
                        "Stripped.Sequence": "PEPTIDER",
                        "Modified.Sequence": "PEPTIDER",
                        "Precursor.Id": "PEPTIDER2",
                        "PG.Quantity": 15.0,
                        "PG.MaxLFQ": 35.0,
                    }
                )
            )
        pd.DataFrame(rows).to_csv(report, sep="\t", index=False)
        matrix = tmp_path / "pg_matrix.tsv"
        pd.DataFrame([{"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_B": 20.0}]).to_csv(
            matrix, sep="\t", index=False
        )
        out = tmp_path / "out"
        result = CliRunner().invoke(
            convert,
            ["diann", "--report-path", str(report), "--pg-matrix-path", str(matrix), "--output-folder", str(out), "--no-mudata"],
        )
        assert result.exit_code == 0, result.output

        pg = {row["anchor_protein"]: row for row in read_view_table(out / "diann.pg.parquet").to_pylist()}
        assert pg["P1"]["intensity"] == (20.0 if fallback_quantity is None else fallback_quantity)
        maxlfq = {
            group: entry["intensity_value"]
            for group, row in pg.items()
            for channel in row["additional_intensities"] or []
            for entry in channel["intensities"]
            if entry["intensity_name"] == "maxlfq"
        }
        expected_maxlfq = {"P1": 20.0} if fallback_quantity is not None else {}
        if report_run is not None:
            expected_maxlfq["P2"] = 35.0
        assert maxlfq == expected_maxlfq

        features = {row["sequence"]: row for row in read_view_table(out / "diann.feature.parquet").to_pylist()}
        assert features["PEPTIDEK"]["additional_intensities"] is None
        ontology = {
            (row["view"], row["field_name"]): (row["source_column_name"], row["source_tool"])
            for row in pq.read_table(out / "diann.ontology.parquet").to_pylist()
        }
        if report_run is not None:
            assert ontology["feature", "pg_maxlfq"] == ("PG.MaxLFQ", "DIA-NN")
        assert ontology["pg", "maxlfq"] == expected_source

    def test_pg_qvalue_column_keeps_its_cv_term(self, converted_output):
        """PG.Q.Value is only the pg_qvalue column, and its row still names the PSI-MS term (#377)."""
        table = pq.read_table(str(converted_output / "diann_test.ontology.parquet"))
        entries = [row for row in table.to_pylist() if (row["field_name"], row["view"]) == ("pg_qvalue", "pg")]
        assert [(row["ontology_accession"], row["source_column_name"], row["source_tool"]) for row in entries] == [
            ("MS:1002373", "PG.Q.Value", "DIA-NN")
        ]

    def test_schema_validation(self, converted_output):
        from qpx.core.data import OntologySchema

        path = converted_output / "diann_test.ontology.parquet"
        assert path.exists(), "ontology.parquet not written (no scores discovered)"
        table = pq.read_table(str(path))
        errors = OntologySchema.validate(table)
        assert not errors, f"Schema validation errors: {errors}"


class TestDiannReportLoading:
    """Report loading and run batching (bigbio/qpx#221 — @Shen-YuFei)."""

    @staticmethod
    def _features(report, output_path, caplog, **kwargs):
        import logging

        from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

        with caplog.at_level(logging.INFO), DiannFeatureAdapter() as adapter:
            adapter.convert(diann_report=str(report), output_path=str(output_path), **kwargs)
        return pq.read_table(output_path).sort_by("feature_id")

    def test_text_report_is_read_through_a_temporary_parquet_copy(self, tmp_path, caplog):
        """A gzipped report is parsed once into a Parquet copy in the temp directory, removed on close."""
        import gzip

        from qpx.core.engine import duckdb_defaults

        report = tmp_path / "report.tsv.gz"
        report.write_bytes(gzip.compress(_REPORT.read_bytes()))
        spill = tmp_path / "spill"
        with duckdb_defaults(temp_directory=spill):
            from_gz = self._features(report, tmp_path / "gz.feature.parquet", caplog)
            assert not spill.exists()
        copies = [Path(record.args[0]) for record in caplog.records if record.msg == "DIA-NN report copied to %s"]
        assert [copy.parent for copy in copies] == [spill]
        assert not copies[0].exists()
        assert from_gz.equals(self._features(_REPORT, tmp_path / "tsv.feature.parquet", caplog))

    def test_parquet_report_in_large_row_groups_is_read_through_a_copy(self, tmp_path, caplog, monkeypatch):
        """A Parquet report in row groups over four of the copy's is copied, its rows in order, and read like the report."""
        import duckdb

        from qpx.converters.diann import base_adapter

        monkeypatch.setattr(base_adapter, "_COPY_ROW_GROUP_ROWS", 16)
        with duckdb.connect() as conn:
            table = conn.sql(f"SELECT * FROM read_csv_auto('{_REPORT}', delim='\t', header=true)").to_arrow_table()
        one_group, small_groups = tmp_path / "one_group.parquet", tmp_path / "small_groups.parquet"
        pq.write_table(table, one_group)
        pq.write_table(table, small_groups, row_group_size=64)
        with duckdb.connect() as conn:
            assert base_adapter.copy_report(conn, str(small_groups)) is None
            copy = base_adapter.copy_report(conn, str(one_group))
        metadata = pq.read_metadata(copy.path)
        assert [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)] == [16] * 62 + [8]
        assert pq.read_table(copy.path).equals(table)
        copy.remove()
        by_column = tmp_path / "by_column.parquet"
        base_adapter._copy_parquet(str(one_group), str(by_column), by_column=True)
        metadata = pq.read_metadata(by_column)
        assert [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)] == [16] * 62 + [8]
        assert pq.read_table(by_column).equals(table)
        assert [path.name for path in tmp_path.iterdir() if path.is_dir()] == []

        caplog.clear()
        from_copy = self._features(one_group, tmp_path / "copy.feature.parquet", caplog)
        copies = [Path(record.args[0]) for record in caplog.records if record.msg == "DIA-NN report copied to %s"]
        assert len(copies) == 1
        assert not copies[0].exists()
        assert from_copy.equals(self._features(small_groups, tmp_path / "in_place.feature.parquet", caplog))

    def test_runs_are_batched_by_report_rows(self, tmp_path, caplog):
        rows = pd.read_csv(_REPORT, sep="\t")
        report = tmp_path / "report.tsv"
        pd.concat([rows, rows.assign(Run=rows["Run"] + "_B")]).to_csv(report, sep="\t", index=False)
        one_batch = self._features(report, tmp_path / "one.feature.parquet", caplog)
        caplog.clear()
        per_run = self._features(report, tmp_path / "runs.feature.parquet", caplog, batch_rows=len(rows))
        batches = [record.getMessage() for record in caplog.records if record.getMessage().startswith("Processing runs")]
        assert batches == ["Processing runs 1-1 of 2", "Processing runs 2-2 of 2"]
        assert per_run.equals(one_batch)

    def test_a_limit_is_fitted_to_the_report(self, tmp_path, monkeypatch):
        """A limit below the estimate of the peak raises with the least limit that holds it; DuckDB gets what the estimate leaves of a larger one."""
        from qpx.converters.diann import base_adapter
        from qpx.core import memory
        from qpx.core.engine import _command_resources, duckdb_defaults
        from qpx.core.memory import MemoryLimit, MemoryLimitExceeded

        monkeypatch.setattr(memory, "resident_bytes", lambda: 0)
        # fit_to_limit sets the process-wide resources; outside a duckdb_defaults block nothing restores them.
        monkeypatch.setitem(_command_resources, "memory_limit", None)
        monkeypatch.setitem(_command_resources, "threads", None)
        report = tmp_path / "report.parquet"
        runs = [f"run{i % 10}" for i in range(10_000)]
        pq.write_table(pa.table({"Run": runs, "Precursor.Id": [f"P{i}" for i in range(10_000)]}), report, row_group_size=3_000)

        def fit(megabytes, mudata, by_column=False):
            share, threads, copied_by_column = base_adapter.fit_to_limit(
                str(report), MemoryLimit(megabytes * 10**6, f"{megabytes}MB", mudata=mudata, cpus=24)
            )
            assert copied_by_column is by_column
            return share, threads

        def needs(megabytes, mudata):
            with pytest.raises(
                MemoryLimitExceeded, match=f"--max-memory {megabytes}MB is too low: this input needs about"
            ) as raised:
                fit(megabytes, mudata)
            return [int(n) for n in re.findall(r"(\d+)MB", str(raised.value))[1:]]

        # A figure holds the estimate with 10 to 20MB over, for the baseline to differ between runs.
        (conversion,) = needs(100, mudata=False)
        assert needs(100, mudata=True) == [conversion]
        fit(conversion - 10, mudata=False)
        needs(conversion - 20, mudata=False)
        # A pg matrix, held as the pg view converts after the features, needs more than the report alone.
        with pytest.raises(MemoryLimitExceeded):
            base_adapter.fit_to_limit(
                str(report), MemoryLimit(conversion * 10**6, f"{conversion}MB", mudata=False, cpus=24), matrix_bytes=10**8
            )
        monkeypatch.setattr(base_adapter, "_MUDATA_BYTES_PER_PRECURSOR", 100_000)
        mudata, without = needs(100, mudata=True)
        assert without == conversion < mudata
        fit(mudata - 10, mudata=True)
        needs(mudata - 20, mudata=True)

        # A report copied by row group, when the limit holds the copy and what it keeps beside the
        # conversion, leaves DuckDB less; otherwise it is copied by column.
        in_place = int(fit(3_000, mudata=True)[0].removesuffix("B"))
        rows = base_adapter._COPY_ROW_GROUP_ROWS
        monkeypatch.setattr(base_adapter, "_COPY_ROW_GROUP_ROWS", 100)
        fit(mudata - 10, mudata=True, by_column=True)
        copied = int(fit(3_000, mudata=True)[0].removesuffix("B"))
        assert in_place - copied == base_adapter._group_copy_bytes(str(report)) // 4
        monkeypatch.setattr(base_adapter, "_COPY_ROW_GROUP_ROWS", rows)

        with duckdb_defaults(memory_limit="1GB", threads=24):
            share, threads = fit(3_000, mudata=True)
            assert (_command_resources["memory_limit"], _command_resources["threads"]) == (share, threads)
        share = int(share.removesuffix("B"))
        larger = int(fit(4_000, mudata=True)[0].removesuffix("B"))
        assert memory.DUCKDB_FLOOR < share < larger
        assert threads == min(24, share // memory._DUCKDB_BYTES_PER_THREAD)

    def test_the_largest_batch_bounds_the_batches_of_runs(self):
        """A batch takes runs smaller than its rows until it holds them, so the largest run and the small ones before it bound it."""
        import collections

        from qpx.converters.diann.base_adapter import _largest_batch

        assert _largest_batch(collections.Counter(a=4, b=5, c=20), 10) == 29
        assert _largest_batch(collections.Counter(a=40, b=50), 10) == 50

    def test_batches_shrink_under_a_memory_limit_below_16gb(self):
        """Under --max-memory a batch holds one report row per 15 KB of the limit, at most BATCH_ROWS, rounded down to a step."""
        from qpx.converters.diann.base_adapter import BATCH_ROWS
        from qpx.converters.diann.base_adapter import report_batch_rows as rows

        assert rows(None) == rows("16GB") == rows("1TB") == BATCH_ROWS
        # 143,165 rows lie between the steps 131,072 and 163,840, four per power of two.
        assert rows("2GiB") == 131_072
        assert rows("1GB") < rows("2GB") < rows("8GB") < BATCH_ROWS
        # Shares a few megabytes apart, as the baselines of two runs leave, give the same batches.
        assert rows("2000MB") == rows("2010MB")
        for limit in range(10**6, 15 * 10**9, 299_999_999):
            assert 0.8 * (limit // 15_000) < rows(f"{limit}B") <= limit // 15_000


# ---------------------------------------------------------------------------
# feature<->pg softlink round-trip (bigbio/qpx#269)
# ---------------------------------------------------------------------------


def _convert_diann_feature_and_pg(tmp_path, report_path, matrix_path, sdrf_path=None, pg_qvalue=None, feature_qvalue=None):
    """Convert both views and open the Dataset for the computed softlink."""
    from qpx.converters.diann.converter import DiaNNConverter

    out = tmp_path / "roundtrip"
    out.mkdir(exist_ok=True)
    conv = DiaNNConverter(report_path=str(report_path), sdrf_path=str(sdrf_path) if sdrf_path else None)
    conv.convert_features(output_folder=str(out), output_prefix="d", qvalue_threshold=feature_qvalue)
    conv.convert_pg(pg_matrix_path=str(matrix_path), output_folder=str(out), output_prefix="d", qvalue_threshold=pg_qvalue)
    return open_converted(out, prefix="d")


def test_feature_pg_softlink_plexdia_multilabel(tmp_path):
    """The computed softlink links each feature only to real pg rows with matching
    membership + run + a label it carries; the one plexDIA feature (two channels)
    links to one pg row per channel/label, never over-linking."""
    report_path, matrix_path, sdrf_path = _write_plexdia_inputs(tmp_path)
    with _convert_diann_feature_and_pg(tmp_path, report_path, matrix_path, sdrf_path, feature_qvalue=0.01) as ds:
        feat, pg, link = assert_softlink_valid(ds)

    assert len(feat) == 1  # channels folded into one feature
    fid = feat[0][0]
    linked = {(pid, label) for f, pid, label in link if f == fid}
    assert len(linked) == 2  # one pg row per channel
    assert {label for _pid, label in linked} == {"L", "H"}  # both channel labels
    assert {pid for pid, _label in linked} == {row[0] for row in pg}


def test_feature_pg_softlink_shared_leader_distinct(tmp_path):
    """Two distinct groups sharing leader P1 -> each feature links to the CORRECT
    distinct pg row, not the other's (membership match is set-wise, not by leader)."""
    common = {
        "Run": "run_A",
        "PG.Quantity": 1000.0,
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
    }
    report_path = tmp_path / "sl_report.tsv"
    pd.DataFrame(
        [
            {
                **common,
                "Protein.Group": "P1;P2",
                "Protein.Names": "N1;N2",
                "Genes": "G1;G2",
                "Stripped.Sequence": "PEPTIDEK",
                "Modified.Sequence": "PEPTIDEK",
                "Precursor.Id": "PEPTIDEK2",
            },
            {
                **common,
                "Protein.Group": "P1;P3",
                "Protein.Names": "N1;N3",
                "Genes": "G1;G3",
                "Stripped.Sequence": "PEPTIDER",
                "Modified.Sequence": "PEPTIDER",
                "Precursor.Id": "PEPTIDER2",
            },
        ]
    ).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "sl_matrix.tsv"
    pd.DataFrame(
        [
            {"Protein.Group": "P1;P2", "Protein.Names": "N1;N2", "Genes": "G1;G2", "run_A": 900.0},
            {"Protein.Group": "P1;P3", "Protein.Names": "N1;N3", "Genes": "G1;G3", "run_A": 800.0},
        ]
    ).to_csv(matrix_path, sep="\t", index=False)

    with _convert_diann_feature_and_pg(tmp_path, report_path, matrix_path) as ds:
        feat, pg, link = assert_softlink_valid(ds)

    pg_id_by_membership = {tuple(sorted(memb)): pg_id for pg_id, memb, *_ in pg}
    ids_by_seq = pg_ids_by_sequence(feat, link)
    assert ids_by_seq["PEPTIDEK"] == [pg_id_by_membership[("P1", "P2")]]
    assert ids_by_seq["PEPTIDER"] == [pg_id_by_membership[("P1", "P3")]]
    # the two features do not link to each other's pg row
    assert set(ids_by_seq["PEPTIDEK"]).isdisjoint(ids_by_seq["PEPTIDER"])


def test_feature_pg_softlink_empty_when_group_has_no_pg_row(tmp_path):
    """A feature whose group was filtered out of the pg view produces no softlink
    edge (identified but not quantified — not an error)."""
    common = {
        "Run": "run_A",
        "PG.Quantity": 1000.0,
        "Precursor.Charge": 2,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
    }
    report_path = tmp_path / "null_report.tsv"
    pd.DataFrame(
        [
            {
                **common,
                "Protein.Group": "P1",
                "Protein.Names": "N1",
                "Genes": "G1",
                "Stripped.Sequence": "PEPTIDEK",
                "Modified.Sequence": "PEPTIDEK",
                "Precursor.Id": "PEPTIDEK2",
                "Global.PG.Q.Value": 0.001,
            },
            {
                **common,
                "Protein.Group": "P2",
                "Protein.Names": "N2",
                "Genes": "G2",
                "Stripped.Sequence": "PEPTIDER",
                "Modified.Sequence": "PEPTIDER",
                "Precursor.Id": "PEPTIDER2",
                "Q.Value": 0.5,
                "Global.PG.Q.Value": 0.5,
            },
        ]
    ).to_csv(report_path, sep="\t", index=False)
    matrix_path = tmp_path / "null_matrix.tsv"
    pd.DataFrame(
        [
            {"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": 900.0},
            {"Protein.Group": "P2", "Protein.Names": "N2", "Genes": "G2", "run_A": 800.0},
        ]
    ).to_csv(matrix_path, sep="\t", index=False)

    # The pg view's q-value filter drops P2's precursor; the unfiltered feature view keeps both.
    with _convert_diann_feature_and_pg(tmp_path, report_path, matrix_path, pg_qvalue=0.01, feature_qvalue=None) as ds:
        feat, _pg, link = assert_softlink_valid(ds)

    ids_by_seq = pg_ids_by_sequence(feat, link)
    assert ids_by_seq["PEPTIDEK"]  # P1 kept in pg -> linked
    assert ids_by_seq["PEPTIDER"] == []  # P2 filtered from pg -> no link


@pytest.mark.integration
def test_feature_pg_softlink_real_small_dataset(tmp_path_factory):
    """Real DIA-NN example: the computed softlink links features to real pg rows
    with matching membership + run + carried label (bigbio/qpx#269)."""
    from qpx.converters.diann.converter import DiaNNConverter

    if not _REPORT.exists():
        pytest.skip(f"Test data not found: {_REPORT}")

    out = tmp_path_factory.mktemp("diann_pg_ids")
    mz = tmp_path_factory.mktemp("diann_pg_ids_msinfo")
    _prepare_ms_info_parquet(_MZML_TSV_DIR, mz)

    conv = DiaNNConverter(report_path=str(_REPORT), sdrf_path=str(_SDRF))
    conv.convert_pg(pg_matrix_path=str(_PG_MATRIX), output_folder=str(out), output_prefix="d")
    conv.convert_features(mzml_info_folder=str(mz), output_folder=str(out), output_prefix="d")

    with open_converted(out, prefix="d") as ds:
        _feat, _pg, link = assert_softlink_valid(ds)
    assert link, "expected at least some computed feature->pg softlink edges"


def _diann_row(**overrides) -> dict:
    row = {
        "Run": "run_A",
        "Protein.Group": "P1",
        "Protein.Names": "N1",
        "Genes": "G1",
        "Stripped.Sequence": "PEPTIDEK",
        "Precursor.Id": "PEPTIDEK2",
        "Precursor.Charge": 2,
        "Proteotypic": 1,
        "Precursor.Quantity": 100.0,
        "PG.Quantity": 1000.0,
        "Q.Value": 0.002,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
    }
    row.update(overrides)
    return row


def _group_unique_rows(q_c: float = 0.002) -> list[dict]:
    """Four precursors: A;B maps to its group, A;B also to C's group, C alone, D also to E (in no group)."""
    precursors = [
        ("AAAK", "A;B", "A;B", 0.002),
        ("BBBK", "A;B", "A;B;C", 0.002),
        ("CCCK", "C", "C", q_c),
        ("DDDK", "D", "D;E", 0.002),
    ]
    return [
        _diann_row(
            **{
                "Stripped.Sequence": sequence,
                "Modified.Sequence": sequence,
                "Precursor.Id": f"{sequence}2",
                "Protein.Group": group,
                "Protein.Ids": ids,
                "Q.Value": qvalue,
            }
        )
        for sequence, group, ids, qvalue in precursors
    ]


def test_diann_pg_counts_modifications_declared_in_the_log(tmp_path):
    """PG feature counts use the same modification masses as the feature view."""
    from qpx.converters.diann.converter import DiaNNConverter

    report = tmp_path / "report.tsv"
    log = tmp_path / "report.log.txt"
    log.write_text("--var-mod CustomPhos,79.966331,S\n", encoding="utf-8")
    rows = [
        _diann_row(
            **{
                "Modified.Sequence": f"PEPS({mod})TK",
                "Stripped.Sequence": "PEPSTK",
                "Precursor.Id": f"PEPS({mod})TK2",
                "Protein.Ids": "P1",
            }
        )
        for mod in ("UniMod:21", "CustomPhos")
    ]
    pd.DataFrame(rows).to_csv(report, sep="\t", index=False)

    DiaNNConverter(report, diann_log=str(log)).convert_pg(output_folder=tmp_path, output_prefix="d")

    [pg] = read_view_table(tmp_path / "d.pg.parquet").to_pylist()
    assert pg["feature_counts"] == {"total_features": 1, "unique_features": 1}


@pytest.mark.parametrize(
    ("qvalue_threshold", "expected"),
    [
        (None, {"AAAK": True, "BBBK": False, "CCCK": True, "DDDK": True}),
        # C's only precursor is filtered out, so C is no group of the converted rows.
        (0.01, {"AAAK": True, "BBBK": True, "DDDK": True}),
    ],
)
def test_diann_group_unique_against_the_groups_of_the_converted_rows(tmp_path, qvalue_threshold, expected):
    """A precursor is specific to its group unless a protein of Protein.Ids is in another converted group."""
    rows = _feature_rows_single_run(tmp_path, _group_unique_rows(q_c=0.5), qvalue_threshold=qvalue_threshold)
    assert {row["sequence"]: row["is_group_unique"] for row in rows} == expected


def test_diann_group_unique_counts_target_groups_and_is_null_for_decoys(tmp_path):
    """Groups only decoys carry are DECOY_ groups, not targets' groups; a decoy itself has no flag."""

    def row(sequence, group, ids, decoy):
        return _diann_row(
            **{
                "Stripped.Sequence": sequence,
                "Modified.Sequence": sequence,
                "Precursor.Id": f"{sequence}2",
                "Protein.Group": group,
                "Protein.Ids": ids,
                "Decoy": decoy,
            }
        )

    rows = [row("YYYK", "Y", "Y;X", 0), row("XXXK", "X", "X", 1), row("BLANKK", " ", "Z", 0)]
    flags = {r["sequence"]: (r["is_decoy"], r["is_group_unique"]) for r in _feature_rows_single_run(tmp_path, rows)}
    assert flags == {"YYYK": (False, True), "XXXK": (True, None), "BLANKK": (False, None)}


def test_diann_groups_sharing_a_protein_are_not_group_unique(tmp_path):
    """A;B and A;C share A, and the one-protein group D shares D with D;E: no precursor is specific to its group."""
    precursors = [("AAAK", "A;B", "A;B"), ("CCCK", "A;C", "A;C"), ("DDDK", "D", "D"), ("EEEK", "D;E", "D;E")]
    rows = [
        _diann_row(
            **{
                "Stripped.Sequence": sequence,
                "Modified.Sequence": sequence,
                "Precursor.Id": f"{sequence}2",
                "Protein.Group": group,
                "Protein.Ids": ids,
            }
        )
        for sequence, group, ids in precursors
    ]
    flags = {row["sequence"]: (row["unique"], row["is_group_unique"]) for row in _feature_rows_single_run(tmp_path, rows)}
    assert flags == {"AAAK": (False, False), "CCCK": (False, False), "DDDK": (False, False), "EEEK": (False, False)}


def _precursor_rows(precursors) -> list[dict]:
    """A report row per (sequence, Protein.Group, Protein.Ids, Decoy)."""
    return [
        _diann_row(
            **{
                "Stripped.Sequence": sequence,
                "Modified.Sequence": sequence,
                "Precursor.Id": f"{sequence}2",
                "Protein.Group": group,
                "Protein.Ids": ids,
                "Decoy": decoy,
            }
        )
        for sequence, group, ids, decoy in precursors
    ]


def test_diann_spellings_of_one_group_are_one_group(tmp_path):
    """A;C and C;A are the one group the pg view writes as [A, C], which shares no protein with D."""
    rows = _precursor_rows([("AAAK", "A;C", "A;C", 0), ("CCCK", "C;A", "A;C", 0), ("DDDK", "D", "D", 0)])
    flags = {row["sequence"]: (row["unique"], row["is_group_unique"]) for row in _feature_rows_single_run(tmp_path, rows)}
    assert flags == {"AAAK": (False, True), "CCCK": (False, True), "DDDK": (True, True)}


def test_diann_a_protein_protein_ids_lists_twice_counts_once(tmp_path):
    """PXD041421 lists a keratin twice in Protein.Ids of 198 rows; it is one protein the peptide maps to."""
    rows = _precursor_rows([("AAAK", "A", "A;A", 0)])
    flags = {row["sequence"]: (row["unique"], row["is_group_unique"]) for row in _feature_rows_single_run(tmp_path, rows)}
    assert flags == {"AAAK": (True, True)}


def test_diann_target_groups_do_not_decide_a_decoys_unique(tmp_path):
    """Target A is shared with A;C; a decoy of group A maps to its parent's proteins, so its unique is its own."""
    rows = _precursor_rows([("AAAK", "A", "A", 0), ("CCCK", "A;C", "A;C", 0), ("XXXK", "A", "A", 1)])
    flags = {row["sequence"]: (row["unique"], row["is_group_unique"]) for row in _feature_rows_single_run(tmp_path, rows)}
    assert flags == {"AAAK": (False, False), "CCCK": (False, False), "XXXK": (True, None)}


def test_diann_one_protein_group_another_group_shares_is_not_unique_without_protein_ids(tmp_path):
    """Without Protein.Ids a peptide still maps to its group's protein, which A;C also holds.

    D's group does not show what else DDDK maps to.
    """
    rows = [
        {k: v for k, v in row.items() if k != "Protein.Ids"}
        for row in _precursor_rows([("AAAK", "A", "A", 0), ("CCCK", "A;C", "A;C", 0), ("DDDK", "D", "D", 0)])
    ]
    flags = {row["sequence"]: (row["unique"], row["is_group_unique"]) for row in _feature_rows_single_run(tmp_path, rows)}
    assert flags == {"AAAK": (False, False), "CCCK": (False, False), "DDDK": (None, None)}


def test_diann_group_unique_is_null_for_disjoint_groups_without_protein_ids(tmp_path):
    """Without Protein.Ids, disjoint protein groups leave group specificity unknown."""
    rows = [{k: v for k, v in row.items() if k != "Protein.Ids"} for row in _group_unique_rows()]
    assert {row["is_group_unique"] for row in _feature_rows_single_run(tmp_path, rows)} == {None}


def test_diann_pg_flags_contaminants_like_the_openms_path(tmp_path):
    """pg.contaminant was hard-coded None for DIA-NN (bigbio/qpx#300).

    PXD017199 carries 176 CONTAM_ protein groups, all unflagged, while the
    OpenMS converter flags the same accessions. Both now share one rule.
    """
    group = "sp|CONTAM_P19001|CONTAM_K1C19_MOUSE"
    rows = [_diann_row(**{"Protein.Group": group, "Protein.Names": "CONTAM_K1C19_MOUSE"})]
    matrix = [{"Protein.Group": group, "Protein.Names": "CONTAM_K1C19_MOUSE", "Genes": "G1", "run_A": 900.0}]

    out = _pg_rows_single_run(tmp_path, rows, matrix_rows=matrix)

    assert out[0]["contaminant"] is True


def test_diann_pg_target_protein_is_not_a_contaminant(tmp_path):
    out = _pg_rows_single_run(tmp_path, [_diann_row()])

    assert out[0]["contaminant"] is False


def test_diann_pg_records_which_quantity_became_the_intensity(tmp_path):
    """pg.cv_params was hard-coded None; OpenMS stamps quantification_method (#300)."""
    out = _pg_rows_single_run(tmp_path, [_diann_row()])

    assert out[0]["intensity"] == 1000.0
    assert out[0]["cv_params"] == [{"cv_name": "quantification_method", "cv_value": "PG.Quantity"}]


def test_diann_pg_quantification_method_names_the_maxlfq_fallback(tmp_path):
    """Reports without PG.Quantity fall back to MaxLFQ, and must say so."""
    row = _diann_row(**{"PG.MaxLFQ": 700.0})
    del row["PG.Quantity"]
    matrix = [{"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": 700.0}]

    out = _pg_rows_single_run(tmp_path, [row], matrix_rows=matrix)

    assert out[0]["intensity"] == 700.0
    assert out[0]["cv_params"] == [{"cv_name": "quantification_method", "cv_value": "PG.MaxLFQ"}]


# ---------------------------------------------------------------------------
# Zero sentinels: DIA-NN writes 0 for a quantity it did not compute
# ---------------------------------------------------------------------------


def _single_group_matrix(value: float) -> list[dict]:
    return [{"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", "run_A": value}]


@pytest.mark.parametrize(
    ("maxlfq", "matrix_value"),
    [(0.0, float("nan")), (-1.0, float("nan")), (float("nan"), float("nan")), (float("nan"), 0.0), (float("nan"), -5.0)],
)
def test_diann_pg_unquantified_group_keeps_its_label_with_null_intensity(tmp_path, maxlfq, matrix_value):
    """QuantUMS (DIA-NN 2.x) writes PG.MaxLFQ = 0 for an identified group it did not quantify.

    Without PG.Quantity in the report, the 0 became intensity 0.0 (3,285 of 19,468
    PXD049692 pg rows), and a group without any quantity lost its label. DIA-NN
    leaves the group's pg_matrix cell empty; pg.md keeps the identified group's
    label with a null intensity.
    """
    row = _diann_row(**{"PG.MaxLFQ": maxlfq})
    del row["PG.Quantity"]

    out = _pg_rows_single_run(tmp_path, [row], matrix_rows=_single_group_matrix(matrix_value))

    assert len(out) == 1
    assert (out[0]["label"], out[0]["intensity"], out[0]["cv_params"]) == ("LFQ", None, None)
    assert out[0]["additional_intensities"] is None


def test_diann_pg_zero_maxlfq_is_left_out_of_additional_intensities(tmp_path):
    out = _pg_rows_single_run(tmp_path, [_diann_row(**{"PG.MaxLFQ": 0.0})], matrix_rows=_single_group_matrix(float("nan")))

    assert out[0]["intensity"] == 1000.0
    assert out[0]["additional_intensities"] is None


def test_diann_pg_zero_quantity_falls_back_to_maxlfq_like_a_missing_one(tmp_path):
    out = _pg_rows_single_run(tmp_path, [_diann_row(**{"PG.Quantity": 0.0, "PG.MaxLFQ": 900.0})])

    assert out[0]["intensity"] == 900.0
    assert out[0]["cv_params"] == [{"cv_name": "quantification_method", "cv_value": "PG.MaxLFQ"}]


@pytest.mark.parametrize(
    ("h_quantities", "expected"),
    [
        ({"PG.Quantity": None, "PG.MaxLFQ": 0.0}, {"L": 900.0, "H": None}),
        ({"PG.Quantity": float("nan"), "PG.MaxLFQ": float("nan")}, {"L": 1000.0, "H": None}),
    ],
)
def test_plexdia_pg_unquantified_channel_keeps_its_label(tmp_path, h_quantities, expected):
    """An identified channel without a quantity keeps its own row, label and null intensity.

    With a 0 PG.MaxLFQ the channel was written with intensity 0.0; with no value
    at all it had no row. Both are now a row with intensity = null (pg.md).
    """
    from qpx.converters.diann.pg_adapter import DiannPgAdapter

    report_path, matrix_path, sdrf_path = _write_plexdia_inputs(tmp_path)
    report = pd.read_csv(report_path, sep="\t")
    for column, value in h_quantities.items():
        if value is None:
            report = report.drop(columns=column)
        else:
            report.loc[report["Channel"] == "H", column] = value
    report.to_csv(report_path, sep="\t", index=False)
    output_path = tmp_path / "plexdia.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            pg_matrix_path=str(matrix_path),
            output_path=str(output_path),
            sdrf_path=str(sdrf_path),
        )

    rows = pq.read_table(output_path).to_pylist()
    assert {row["label"]: row["intensity"] for row in rows} == expected


@pytest.mark.parametrize("missing_quantity", [0.0, float("nan")])
def test_diann_feature_zero_quantities_are_not_measured_zeros(tmp_path, missing_quantity):
    """PXD036609 has 18 features with Precursor.Quantity = 0 and 20,450 with Ms1.Area = 0.

    They were written as measured 0.0 values, and a NaN Precursor.Quantity as 0.0
    too. The identified feature keeps its label with a null intensity, and a zero
    additional intensity is left out.
    """
    quantified, unquantified = _two_precursor_report_rows()
    quantified.update({"Precursor.Normalised": 110.0, "Ms1.Area": 0.0, "PG.MaxLFQ": 0.0})
    unquantified.update({"Precursor.Quantity": missing_quantity, "Precursor.Normalised": 0.0, "Ms1.Area": 50.0})

    rows = {row["sequence"]: row for row in _feature_rows_single_run(tmp_path, [quantified, unquantified])}

    assert rows["PEPTIDEK"]["intensities"] == [{"label": "LFQ", "intensity": 100.0}]
    assert rows["PEPTIDEK"]["additional_intensities"] == [
        {"label": "LFQ", "intensities": [{"intensity_name": "normalize_intensity", "intensity_value": 110.0}]}
    ]
    assert rows["PEPTIDER"]["intensities"] == [{"label": "LFQ", "intensity": None}]
    assert rows["PEPTIDER"]["additional_intensities"] == [
        {
            "label": "LFQ",
            "intensities": [
                {"intensity_name": "pg_maxlfq", "intensity_value": 900.0},
                {"intensity_name": "ms1_area", "intensity_value": 50.0},
            ],
        }
    ]


def test_diann_feature_translated_quantities_of_a_1_8_report(tmp_path):
    """DIA-NN 1.8 reports Precursor.Translated and Ms1.Translated; a 0 is left out as for the other quantities."""
    quantified, unquantified = _two_precursor_report_rows()
    quantified.update({"Precursor.Translated": 120.0, "Ms1.Translated": 0.0})
    unquantified.update({"Precursor.Translated": 0.0, "Ms1.Translated": 60.0})

    rows = {row["sequence"]: row for row in _feature_rows_single_run(tmp_path, [quantified, unquantified])}

    assert rows["PEPTIDEK"]["additional_intensities"] == [
        {
            "label": "LFQ",
            "intensities": [
                {"intensity_name": "pg_maxlfq", "intensity_value": 900.0},
                {"intensity_name": "precursor_translated", "intensity_value": 120.0},
            ],
        }
    ]
    assert rows["PEPTIDER"]["additional_intensities"] == [
        {
            "label": "LFQ",
            "intensities": [
                {"intensity_name": "pg_maxlfq", "intensity_value": 900.0},
                {"intensity_name": "ms1_translated", "intensity_value": 60.0},
            ],
        }
    ]


def test_plexdia_feature_translated_quantities_follow_each_channel(tmp_path):
    """Each plexDIA channel keeps its own Precursor.Translated and Ms1.Translated, under its label."""
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path, _, sdrf_path = _write_plexdia_inputs(tmp_path)
    report = pd.read_csv(report_path, sep="\t")
    # The rows are the L and the H channel; the H channel's translated quantity is 0.
    report["Precursor.Translated"] = [110.0, 0.0]
    report["Ms1.Translated"] = [55.0, 66.0]
    report.to_csv(report_path, sep="\t", index=False)
    output_path = tmp_path / "plexdia.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            output_path=str(output_path),
            sdrf_path=str(sdrf_path),
            qvalue_threshold=0.01,
        )

    (row,) = read_view_table(output_path).to_pylist()
    assert [entry["label"] for entry in row["additional_intensities"]] == ["H", "L"]
    assert {
        entry["label"]: {item["intensity_name"]: item["intensity_value"] for item in entry["intensities"]}
        for entry in row["additional_intensities"]
    } == {
        "H": {"pg_maxlfq": 1800.0, "ms1_translated": 66.0},
        "L": {"pg_maxlfq": 900.0, "precursor_translated": 110.0, "ms1_translated": 55.0},
    }


@pytest.mark.parametrize(("zero_channels", "expected"), [(["H"], {"L": 100.0, "H": None}), (["L", "H"], {"L": None, "H": None})])
def test_plexdia_feature_unquantified_channel_keeps_its_label(tmp_path, zero_channels, expected):
    """MSV000093870 (plexDIA) reports Precursor.Quantity = 0 on 13.2 % of its channel rows."""
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path, _, sdrf_path = _write_plexdia_inputs(tmp_path)
    report = pd.read_csv(report_path, sep="\t")
    report.loc[report["Channel"].isin(zero_channels), "Precursor.Quantity"] = 0.0
    report.to_csv(report_path, sep="\t", index=False)
    output_path = tmp_path / "plexdia.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(diann_report=str(report_path), output_path=str(output_path), sdrf_path=str(sdrf_path))

    rows = pq.read_table(output_path).to_pylist()
    assert len(rows) == 1
    assert {entry["label"]: entry["intensity"] for entry in rows[0]["intensities"]} == expected


def test_protein_properties_from_fasta_on_bare_diann_accessions(converted_output, tmp_path):
    """DIA-NN reports bare accessions (``P12345``) and no protein sequence at all.

    A FASTA keyed ``sp|P12345|NAME`` must still reach them. Proteins left out of
    the FASTA (as DIA-NN's internal decoys always are) stay null and are reported.
    """
    import duckdb
    from click.testing import CliRunner

    from qpx.cli.transform import transform

    feature = converted_output / "diann_test.feature.parquet"
    assert (converted_output / "diann_test.pg.parquet").exists(), "pg.parquet was not produced"
    groups = (
        duckdb.connect()
        .execute(
            "SELECT a, list(DISTINCT sequence) FROM (SELECT sequence, unnest(list_transform(pg_accessions, lambda x: x.accession)) a "
            "FROM read_parquet($1) WHERE NOT is_decoy) GROUP BY a ORDER BY a",
            [str(feature)],
        )
        .fetchall()
    )
    assert len(groups) >= 2, "fixture needs at least two proteins"
    withheld = groups[0][0]
    linker = "WWWWW"  # never inside a tryptic peptide here, so each peptide occurs once
    records = []
    for accession, peptides in groups[1:]:
        records.append(f">sp|{accession}|{accession}_HUMAN\nM{linker}{linker.join(sorted(peptides))}{linker}\n")
    fasta = tmp_path / "search.fasta"
    fasta.write_text("".join(records))

    out = tmp_path / "annotated"
    result = CliRunner().invoke(
        transform,
        ["protein-properties", "--dataset", str(converted_output), "--fasta", str(fasta), "--output-folder", str(out)],
    )
    assert result.exit_code == 0, result.output

    con = duckdb.connect()
    pg = dict(
        con.execute(
            "SELECT anchor_protein, any_value(molecular_weight) FROM read_parquet($1) WHERE NOT is_decoy GROUP BY 1",
            [str(out / "diann_test.pg.parquet")],
        ).fetchall()
    )
    assert pg[withheld] is None
    assert all(pg[accession] is not None for accession, _ in groups[1:] if accession in pg)
    assert withheld in result.output

    bad = con.execute(
        "SELECT count(*) FROM (SELECT sequence, unnest(pg_positions) p FROM read_parquet($1) WHERE pg_positions IS NOT NULL) "
        'WHERE p."end" - p.start + 1 <> length(sequence)',
        [str(out / "diann_test.feature.parquet")],
    ).fetchone()[0]
    filled = con.execute(
        "SELECT count(*) FROM read_parquet($1) WHERE pg_positions IS NOT NULL", [str(out / "diann_test.feature.parquet")]
    ).fetchone()[0]
    assert filled > 0
    assert bad == 0


def test_mudata_layers_read_in_batches_equal_those_read_at_once(converted_output, monkeypatch):
    """The layers of the additional intensities do not depend on the rows read at a time."""
    import qpx.mudata as qpx_mudata
    from qpx.dataset import Dataset

    def layers():
        dataset = Dataset(converted_output, file_prefix="diann_test")
        try:
            mdata = qpx_mudata.build_mudata(dataset)
        finally:
            dataset.close()
        return {name: dict(mdata.mod[name].layers) for name in ("precursors", "proteins")}

    whole = layers()
    monkeypatch.setattr(qpx_mudata, "_LAYER_BATCH_ROWS", 50)
    batched = layers()
    for name, modality in whole.items():
        assert modality and list(modality) == list(batched[name])
        for layer, matrix in modality.items():
            assert matrix.dtype == batched[name][layer].dtype
            assert (matrix != batched[name][layer]).nnz == 0


@pytest.mark.parametrize("mudata_flag, expect_h5mu", [([], True), (["--no-mudata"], False)])
def test_diann_convert_writes_the_mudata_view(tmp_path, mudata_flag, expect_h5mu):
    """The DIA-NN converter wrote the parquet views and stopped, so the MuData view
    had to be built by the caller (an embedded script in the nf-module)."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    out = tmp_path / "out"
    result = CliRunner().invoke(
        convert,
        [
            "diann",
            "--report-path",
            str(_REPORT),
            "--sdrf-file",
            str(_SDRF),
            "--pg-matrix-path",
            str(_PG_MATRIX),
            "--output-folder",
            str(out),
            "--output-prefix",
            "d",
            *mudata_flag,
        ],
    )

    assert result.exit_code == 0, result.output
    assert (out / "d.feature.parquet").is_file()
    assert (out / "d.h5mu").is_file() is expect_h5mu


def test_diann_convert_under_a_limit_too_low_says_what_it_needs(tmp_path, process_memory):
    """Under a --max-memory below the estimate of its peak, the conversion stops before it writes a view, saying what it needs."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    out = tmp_path / "out"
    args = [
        "diann",
        "--report-path",
        str(_REPORT),
        "--sdrf-file",
        str(_SDRF),
        "--output-folder",
        str(out),
        "--max-memory",
        "500MB",
    ]

    result = CliRunner().invoke(convert, args)
    assert result.exit_code == 1
    assert re.search(r"--max-memory 500MB is too low: this input needs about \d+MB$", result.output.strip())
    assert not list(out.iterdir())

    result = CliRunner().invoke(convert, [*args, "--no-mudata"])
    assert result.exit_code == 1
    assert re.search(r"--max-memory 500MB is too low: this input needs about \d+MB$", result.output.strip())


def test_a_tsv_report_copied_past_a_limit_too_low_still_says_what_it_needs(tmp_path, process_memory, monkeypatch):
    """A TSV report is fitted to the limit on its copy, which is not stopped for passing a limit too low for the report."""
    import time

    from click.testing import CliRunner

    from qpx.cli.convert import convert
    from qpx.converters.diann import converter as diann_converter
    from qpx.core import memory

    held = {"bytes": 100 * 10**6}
    monkeypatch.setattr(memory, "peak_bytes", lambda: held["bytes"])
    copy_report = diann_converter.copy_report

    def copied_past_the_limit(*args):
        held["bytes"] = 10**12
        time.sleep(0.3)
        return copy_report(*args)

    monkeypatch.setattr(diann_converter, "copy_report", copied_past_the_limit)
    out = tmp_path / "out"
    args = ["diann", "--report-path", str(_REPORT), "--sdrf-file", str(_SDRF), "--output-folder", str(out)]
    result = CliRunner().invoke(convert, [*args, "--max-memory", "500MB"])
    assert result.exit_code == 1
    assert re.search(r"--max-memory 500MB is too low: this input needs about \d+MB$", result.output.strip())


def test_diann_convert_under_a_limit_writes_the_views_it_writes_without(tmp_path, process_memory):
    """Under --max-memory, DuckDB gets a share and threads fitted to the report, and the views do not change."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    for name, limit in (("free", []), ("limited", ["--max-memory", "2GB", "--max-cpus", "3"])):
        result = CliRunner().invoke(
            convert,
            ["diann", "--report-path", str(_REPORT), "--sdrf-file", str(_SDRF), "--output-folder", str(tmp_path / name), *limit],
        )
        assert result.exit_code == 0, result.output
    for view in ("feature", "pg", "pepmap"):
        assert pq.read_table(tmp_path / "limited" / f"diann.{view}.parquet").equals(
            pq.read_table(tmp_path / "free" / f"diann.{view}.parquet")
        )
    assert (tmp_path / "limited" / "diann.h5mu").is_file()


@pytest.mark.parametrize("suffix", [".tsv", ".parquet"])
def test_diann_convert_under_a_limit_reads_a_report_without_precursor_ids(tmp_path, process_memory, suffix):
    """A report without Precursor.Id, which the conversion does not read, converts under --max-memory to the same views."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    report = pd.read_csv(_REPORT, sep="\t").drop(columns=["Precursor.Id"])
    path = tmp_path / f"report{suffix}"
    if suffix == ".tsv":
        report.to_csv(path, sep="\t", index=False)
    else:
        report.to_parquet(path, index=False)
    for name, limit in (("free", []), ("limited", ["--max-memory", "2GB"])):
        result = CliRunner().invoke(
            convert,
            ["diann", "--report-path", str(path), "--sdrf-file", str(_SDRF), "--output-folder", str(tmp_path / name), *limit],
        )
        assert result.exit_code == 0, result.output
    for view in ("feature", "pg", "pepmap"):
        assert pq.read_table(tmp_path / "limited" / f"diann.{view}.parquet").equals(
            pq.read_table(tmp_path / "free" / f"diann.{view}.parquet")
        )


@pytest.mark.parametrize("suffix", [".tsv", ".parquet"])
def test_diann_convert_under_a_limit_reads_an_empty_report(tmp_path, process_memory, suffix):
    """A report without rows converts under --max-memory to the files it converts to without one."""
    from click.testing import CliRunner
    from pyarrow import csv

    from qpx.cli.convert import convert

    path = tmp_path / f"report{suffix}"
    if suffix == ".tsv":
        pd.read_csv(_REPORT, sep="\t", nrows=0).to_csv(path, sep="\t", index=False)
    else:
        pq.write_table(csv.read_csv(_REPORT, parse_options=csv.ParseOptions(delimiter="\t")).slice(0, 0), path)
    written = []
    for name, limit in (("free", []), ("limited", ["--max-memory", "2GB"])):
        result = CliRunner().invoke(
            convert,
            ["diann", "--report-path", str(path), "--sdrf-file", str(_SDRF), "--output-folder", str(tmp_path / name), *limit],
        )
        assert result.exit_code == 0, result.output
        written.append(sorted(file.name for file in (tmp_path / name).iterdir()))
    assert written[0] == written[1]


def test_diann_convert_of_an_empty_report_leaves_no_earlier_pg(tmp_path):
    """A report without rows writes no pg view, and one an earlier conversion left in the folder goes."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    empty = tmp_path / "report.tsv"
    pd.read_csv(_REPORT, sep="\t", nrows=0).to_csv(empty, sep="\t", index=False)
    out = tmp_path / "out"
    for report in (_REPORT, empty):
        result = CliRunner().invoke(
            convert, ["diann", "--report-path", str(report), "--sdrf-file", str(_SDRF), "--output-folder", str(out)]
        )
        assert result.exit_code == 0, result.output
    assert not (out / "diann.pg.parquet").exists()


def test_diann_convert_that_fails_keeps_the_earlier_pg(tmp_path):
    """A conversion that fails leaves the pg view of an earlier one in place."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    out = tmp_path / "out"
    args = ["diann", "--report-path", str(_REPORT), "--sdrf-file", str(_SDRF), "--output-folder", str(out)]
    result = CliRunner().invoke(convert, args)
    assert result.exit_code == 0, result.output
    pg = out / "diann.pg.parquet"
    before = pg.read_bytes()
    matrix = tmp_path / "pg_matrix.tsv"
    matrix.write_text("wrong_matrix_header\n")
    result = CliRunner().invoke(convert, [*args, "--pg-matrix-path", str(matrix)])
    assert result.exit_code != 0
    assert pg.read_bytes() == before


def test_diann_convert_without_an_sdrf(tmp_path):
    """A label-free report converts without --sdrf-file to every view but sample and run; a plexDIA one stops."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    out = tmp_path / "out"
    result = CliRunner().invoke(
        convert, ["diann", "--report-path", str(_REPORT), "--output-folder", str(out), "--output-prefix", "d"]
    )

    assert result.exit_code == 0, result.output
    written = {path.name for path in out.iterdir()}
    assert {"d.feature.parquet", "d.pg.parquet", "d.pepmap.parquet", "d.h5mu"} <= written
    assert not written & {"d.sample.parquet", "d.run.parquet", "d.sdrf.tsv"}

    plex = tmp_path / "plex.tsv"
    pd.read_csv(_REPORT, sep="\t", nrows=5).assign(Channel="4").to_csv(plex, sep="\t", index=False)
    result = CliRunner().invoke(convert, ["diann", "--report-path", str(plex), "--output-folder", str(tmp_path / "plex")])

    assert result.exit_code == 2
    assert "--sdrf-file is required for a plexDIA report" in result.output
    assert not (tmp_path / "plex").exists()


def test_ms_info_scans_accept_one_component_native_ids():
    """tdf2mzml ``index=N`` IDs stay verbatim in MS-info tables and still give a scan number."""
    from qpx.converters.diann.feature_adapter import _ms_info_scans

    scans = _ms_info_scans(pd.Series(["7", "index=5", "controllerType=0 controllerNumber=1 scan=9", "frame=1 scan=2", None]))

    assert scans.tolist()[:3] == [7, 5, 9]
    assert scans.iloc[3:].isna().all()


def test_nearest_ms2_picks_the_precursor_window_among_spectra_sharing_a_time():
    """diaPASEF windows of one frame share a time; the window centre nearest the
    precursor m/z identifies the spectrum, and a later time is not chosen."""
    from qpx.converters.diann.feature_adapter import _nearest_ms2

    right = pd.DataFrame(
        {
            "_ms_rt": [100.0, 100.0, 100.0, 100.1],
            "_matched_scan": [1.0, 2.0, 3.0, 4.0],
            "_matched_mz": [412.5, 437.5, 462.5, 437.5],
        }
    )
    left = pd.DataFrame({"_merge_row": [0, 1, 2], "rt": [100.0, 100.0, 100.02], "precursor_mz": [440.1, 410.0, None]})

    nearest = _nearest_ms2(left, right).set_index("_merge_row")["_matched_scan"]

    assert nearest.to_dict() == {0: 2.0, 1: 1.0, 2: 1.0}


@pytest.mark.parametrize("scan_column", ["MS2.Scan", "Ms2.Scan"])
@pytest.mark.parametrize("with_ms_info", [False, True])
def test_diann_ms2_scan_position_becomes_a_scan_only_through_ms_info(tmp_path, with_ms_info, scan_column):
    """DIA-NN 1.8 MS2.Scan and 2.x Ms2.Scan count the run's MS2 spectra from 0. Without MS info it
    names no native scan, so feature.scan stays empty; with it, the position selects
    the scan. The MS-info precursor m/z is a DIA window centre and never fills
    observed_mz."""
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

    report_path = tmp_path / "report.tsv"
    pd.DataFrame(
        [
            {
                "Run": "run_A",
                "Protein.Group": "P1",
                "Genes": "G1",
                "Modified.Sequence": "PEPTIDEK",
                "Stripped.Sequence": "PEPTIDEK",
                "Precursor.Charge": 2,
                "Q.Value": 0.002,
                "Precursor.Quantity": 100.0,
                "RT": 10.0,
                scan_column: 2,
            }
        ]
    ).to_csv(report_path, sep="\t", index=False)
    ms_info = tmp_path / "ms_info"
    ms_info.mkdir()
    # Native scan 2 would read as "MS2.Scan is a scan number"; the RT alone points at scan 3.
    pd.DataFrame(
        {
            "scan": ["1", "2", "3", "4"],
            "ms_level": [1, 2, 2, 2],
            "rt": [599.0, 599.5, 600.0, 600.5],
            "precursor_mz": [None, 412.5, 437.5, 462.5],
        }
    ).to_parquet(ms_info / "run_A_ms_info.parquet", index=False)

    output_path = tmp_path / "report.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(
            diann_report=str(report_path),
            output_path=str(output_path),
            mzml_info_folder=str(ms_info) if with_ms_info else None,
            qvalue_threshold=0.01,
        )

    row = pq.read_table(output_path).to_pylist()[0]
    assert row["scan"] == ([4] if with_ms_info else [])
    assert row["observed_mz"] is None
    assert row["mass_error_ppm"] is None


@pytest.mark.integration
def test_features_and_pg_converted_together_match_separate_calls(tmp_path, caplog, monkeypatch):
    """convert_features_and_pg writes the views, and records them, as convert_features then convert_pg do.

    Both views read one copy of the text report, removed at the end with the spill folder it created.
    """
    import logging

    from qpx.converters.diann.converter import DiaNNConverter

    if not _REPORT.exists():
        pytest.skip(f"Test data not found: {_REPORT}")
    monkeypatch.chdir(tmp_path)
    sequential_dir, together_dir = tmp_path / "sequential", tmp_path / "together"
    sequential_dir.mkdir()
    together_dir.mkdir()
    sequential = DiaNNConverter(report_path=str(_REPORT), sdrf_path=str(_SDRF))
    sequential.convert_features(output_folder=str(sequential_dir), output_prefix="d")
    sequential.convert_pg(pg_matrix_path=str(_PG_MATRIX), output_folder=str(sequential_dir), output_prefix="d")
    together = DiaNNConverter(report_path=str(_REPORT), sdrf_path=str(_SDRF))
    caplog.clear()
    with caplog.at_level(logging.INFO):
        together.convert_features_and_pg(output_folder=str(together_dir), output_prefix="d", pg_matrix_path=str(_PG_MATRIX))
    copies = [Path(record.args[0]) for record in caplog.records if record.msg == "DIA-NN report copied to %s"]
    assert len(copies) == 1
    assert not copies[0].exists()

    for view in ("feature", "pepmap", "pg"):
        assert pq.read_table(together_dir / f"d.{view}.parquet").equals(pq.read_table(sequential_dir / f"d.{view}.parquet"))
    assert together._written_views == sequential._written_views == ["feature", "pepmap", "pg"]
    assert together._ontology_entries == sequential._ontology_entries
    assert together._resolved_mappings_by_view == sequential._resolved_mappings_by_view
    assert not (tmp_path / ".tmp").exists()


def test_feature_batches_are_sorted_as_sql_orders_them():
    """A batch sorted by its keys and taken a column at a time is in the order SQL's ORDER BY ... NULLS LAST gives."""
    import random

    import duckdb

    from qpx.converters.diann.feature_adapter import _BATCH_ORDER, _in_batch_order

    rng = random.Random(0)
    rows = 600
    table = pa.table(
        {
            "anchor_protein": [rng.choice(["P1", "P10", "Q9", None]) for _ in range(rows)],
            "peptidoform": [
                rng.choice(["PEPTIDEK", "PEPTIDE[+79.966]K", "peptidek", "P\u00c9PTIDEK", "Z", None]) for _ in range(rows)
            ],
            "charge": [rng.choice([1, 2, 3, None]) for _ in range(rows)],
            "run_file_name": [rng.choice(["run_10", "run_2", "Run_1", None]) for _ in range(rows)],
            "is_decoy": [rng.choice([False, True, None]) for _ in range(rows)],
            "is_library_decoy": [rng.choice([False, True, None]) for _ in range(rows)],
            "_report_row": rng.sample(range(10 * rows), rows),
            "intensities": [[{"label": "LFQ", "intensity": float(row)}] for row in range(rows)],
        }
    )
    table = pa.Table.from_batches(table.to_batches(max_chunksize=128))
    order = ", ".join(f"{column} ASC NULLS LAST" for column, _ in _BATCH_ORDER)
    with duckdb.connect() as con:
        con.register("batch", table)
        expected = [row for (row,) in con.execute(f"SELECT _report_row FROM batch ORDER BY {order}").fetchall()]
    position = {row: index for index, row in enumerate(table["_report_row"].to_pylist())}
    assert _in_batch_order(table).equals(table.take([position[row] for row in expected]))


def test_diann_provenance_credits_the_fragments_to_dia_nn(tmp_path):
    """The fragment view holds DIA-NN's fragment quantities, so the DIA-NN step lists it."""
    from click.testing import CliRunner

    from qpx.cli.convert.diann import convert_diann_cmd

    output = tmp_path / "out"
    report = EXAMPLES_DIR / "diann_report.tsv"
    result = CliRunner().invoke(
        convert_diann_cmd, ["--report-path", str(report), "--output-folder", str(output), "--fragments", "--no-mudata"]
    )
    assert result.exit_code == 0, result.output

    steps = pq.read_table(output / "diann.provenance.parquet").to_pylist()
    assert "fragment" in steps[0]["output_views"]
    assert "fragment" in steps[1]["output_views"]


def test_diann_2_8_feature_columns_become_scores_cv_params_and_isotope_intensities(tmp_path):
    """Columns of a DIA-NN 2.8.0 report are carried instead of dropped (bigbio/qpx#422).

    MS1 q-values (DDA), Empirical.Quality, FWHM, FWHM.DP and the Enterprise
    peak profile go to additional_scores / cv_params, FWHM in seconds as rt;
    the --export-quant per-isotope MS1 intensities Ms1.0..3 and the MS1 areas
    Ms1.Normalised and Ms1.Apex.Area become additional intensities, the
    isotopes' scores scores. The ontology names each cv param's report column.
    """
    quantified, _ = _two_precursor_report_rows()
    quantified.update(
        {
            "Ms1.Q.Value": 0.01,
            "Global.Ms1.Q.Value": 0.02,
            "Global.Ms1.Quality": 0.9,
            "Empirical.Quality": 0.8,
            "FWHM": 0.12,
            "FWHM.DP": 4.0,
            "Profile.Before": 0.1,
            "Profile.HM": 0.5,
            "Profile.After": 0.2,
            **{f"Ms1.{n}": 10.0 * (n + 1) for n in range(4)},
            **{f"Ms1.{n}.Score": 0.5 + n / 10 for n in range(4)},
            "Ms1.Normalised": 55.0,
            "Ms1.Apex.Area": 45.0,
        }
    )

    row = _feature_rows_single_run(tmp_path, [quantified])[0]

    scores = {entry["score_name"]: entry["score_value"] for entry in row["additional_scores"]}
    assert scores["diann_ms1_qvalue"] == pytest.approx(0.01)
    assert scores["diann_global_ms1_qvalue"] == pytest.approx(0.02)
    assert scores["diann_global_ms1_quality"] == pytest.approx(0.9)
    assert scores["diann_empirical_quality"] == pytest.approx(0.8)
    assert [scores[f"diann_ms1_isotope_{n}_score"] for n in range(4)] == pytest.approx([0.5, 0.6, 0.7, 0.8])

    cv = {entry["cv_name"]: entry["cv_value"] for entry in row["cv_params"]}
    assert {name: float(cv[name]) for name in cv if name.startswith(("diann_fwhm", "diann_profile"))} == pytest.approx(
        {
            "diann_fwhm": 7.2,  # 0.12 min
            "diann_fwhm_dp": 4.0,
            "diann_profile_before": 0.1,
            "diann_profile_hm": 0.5,
            "diann_profile_after": 0.2,
        }
    )

    intensities = {entry["intensity_name"]: entry["intensity_value"] for entry in row["additional_intensities"][0]["intensities"]}
    assert {name: intensities[name] for name in intensities if name.startswith("ms1_isotope")} == {
        "ms1_isotope_0": 10.0,
        "ms1_isotope_1": 20.0,
        "ms1_isotope_2": 30.0,
        "ms1_isotope_3": 40.0,
    }
    assert intensities["ms1_normalize_intensity"] == 55.0
    assert intensities["ms1_apex_area"] == 45.0

    from qpx.converters.base import resolve_columns
    from qpx.converters.mappings import get_field_mappings
    from qpx.core.scores import field_ontology_entries

    resolved = resolve_columns(get_field_mappings("diann", "feature"), list(quantified))
    entries = field_ontology_entries(view="feature", resolved_mappings=resolved, tool_name="DIA-NN")
    assert {
        e["field_name"]: e["source_column_name"] for e in entries if e["field_name"].startswith(("diann_fwhm", "diann_profile"))
    } == {
        "diann_fwhm": "FWHM",
        "diann_fwhm_dp": "FWHM.DP",
        "diann_profile_before": "Profile.Before",
        "diann_profile_hm": "Profile.HM",
        "diann_profile_after": "Profile.After",
    }


def test_diann_2_8_enterprise_pg_empirical_qualities_are_scores(tmp_path):
    """Enterprise PG/Genes MaxLFQ empirical qualities become pg additional_scores (bigbio/qpx#422)."""
    row = _diann_row(
        **{
            "PG.MaxLFQ.Empirical.Quality": 0.7,
            "Genes.MaxLFQ.Empirical.Quality": 0.6,
            "Genes.MaxLFQ.Empirical.Unique.Quality": 0.5,
        }
    )

    out = _pg_rows_single_run(tmp_path, [row])

    scores = {entry["score_name"]: entry["score_value"] for entry in out[0]["additional_scores"]}
    assert scores["pg_maxlfq_empirical_quality"] == pytest.approx(0.7)
    assert scores["genes_maxlfq_empirical_quality"] == pytest.approx(0.6)
    assert scores["genes_maxlfq_empirical_unique_quality"] == pytest.approx(0.5)
