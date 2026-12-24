"""CDAP converter integration tests.

Runs the full CDAP conversion pipeline once (module scope) and validates
that psm.parquet, feature.parquet, and pg.parquet are written with correct
schemas and plausible values.

By default uses the small bundled fixture at ``tests/examples/cdap/``.
Set environment variable ``CDAP_TEST_DATA_DIR`` to a full study directory
(e.g. ``/data/shenyufei/Bigbio_data/CPTAC/stage2/PDC000227``) for
full-scale validation.
"""

import os
import re
from pathlib import Path

import pyarrow.parquet as pq
import pytest
from sdrf_pipelines.converters.channel_map import CHANNEL_LABELS

from qpx.converters.cdap import CdapConverter

_FIXTURE_DIR = Path(__file__).resolve().parent.parent / "examples" / "cdap"
_PSM_DIR = Path(os.environ.get("CDAP_TEST_DATA_DIR", str(_FIXTURE_DIR)))
_PREFIX = "cdap_test"


# ---------------------------------------------------------------------------
# Module-scoped fixture: run conversion once, share outputs across tests
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def converted_output(tmp_path_factory):
    """Run CDAP conversion once for all tests in this module."""
    from qpx.converters.cdap import CdapConverter

    if not _PSM_DIR.exists() or not list(_PSM_DIR.glob("*.psm")):
        pytest.skip(f"Test data not found: {_PSM_DIR}")

    output = tmp_path_factory.mktemp("cdap_output")

    converter = CdapConverter(max_memory="8GB", max_cpus=24)
    converter.convert(
        psm_dir=_PSM_DIR,
        output_folder=output,
        output_prefix=_PREFIX,
        project_accession="PDC000227",
    )

    return output


@pytest.fixture(scope="module")
def psm_table(converted_output):
    path = converted_output / f"{_PREFIX}.psm.parquet"
    assert path.exists(), "psm.parquet was not produced"
    return pq.read_table(str(path))


@pytest.fixture(scope="module")
def feature_table(converted_output):
    path = converted_output / f"{_PREFIX}.feature.parquet"
    assert path.exists(), "feature.parquet was not produced"
    return pq.read_table(str(path))


@pytest.fixture(scope="module")
def pg_table(converted_output):
    path = converted_output / f"{_PREFIX}.pg.parquet"
    assert path.exists(), "pg.parquet was not produced"
    return pq.read_table(str(path))


# ---------------------------------------------------------------------------
# PSM conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestCdapPsmConversion:
    """Validate psm.parquet output from CDAP conversion."""

    def test_file_exists(self, converted_output):
        assert (converted_output / f"{_PREFIX}.psm.parquet").exists()

    def test_has_rows(self, psm_table):
        assert psm_table.num_rows > 0

    def test_sequence_values_nonempty(self, psm_table):
        for seq in psm_table.column("sequence").to_pylist():
            assert isinstance(seq, str) and len(seq) > 0

    def test_charge_in_range(self, psm_table):
        for charge in psm_table.column("charge").to_pylist():
            assert 1 <= charge <= 15, f"Charge out of range: {charge}"

    def test_calculated_mz_positive(self, psm_table):
        for mz in psm_table.column("calculated_mz").to_pylist():
            if mz is not None:
                assert mz > 0, f"Invalid calculated_mz: {mz}"

    def test_run_names_nonempty(self, psm_table):
        for name in psm_table.column("run_file_name").to_pylist():
            assert isinstance(name, str) and len(name) > 0

    def test_decoy_ratio_reasonable(self, psm_table):
        decoys = sum(1 for x in psm_table.column("is_decoy").to_pylist() if x)
        ratio = decoys / psm_table.num_rows
        assert ratio <= 0.15, f"Decoy ratio too high: {ratio:.2%}"

    def test_schema_validation(self, psm_table):
        from qpx.core.data import PsmSchema

        errors = PsmSchema.validate(psm_table)
        assert not errors, f"Schema validation errors: {errors}"


# ---------------------------------------------------------------------------
# Feature conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestCdapFeatureConversion:
    """Validate feature.parquet output from CDAP conversion."""

    def test_file_exists(self, converted_output):
        assert (converted_output / f"{_PREFIX}.feature.parquet").exists()

    def test_has_rows(self, feature_table):
        assert feature_table.num_rows > 0

    def test_sequence_values_nonempty(self, feature_table):
        for seq in feature_table.column("sequence").to_pylist():
            assert isinstance(seq, str) and len(seq) > 0

    def test_intensities_nonnegative(self, feature_table):
        for row_ints in feature_table.column("intensities").to_pylist():
            if row_ints is None:
                continue
            for entry in row_ints:
                assert entry["intensity"] is None or entry["intensity"] > 0, f"Invalid intensity: {entry}"

    def test_every_identified_row_lists_the_plex_channels(self, feature_table):
        """A channel without signal is a null entry with its canonical label, not a missing one."""
        rows = feature_table.column("intensities").to_pylist()
        assert all([entry["label"] for entry in row] == list(CHANNEL_LABELS["tmt10plex"].values()) for row in rows)
        assert any(entry["intensity"] is None for row in rows for entry in row)

    def test_intensities_have_tmt_labels(self, feature_table):
        """At least some features should have TMT10 labels."""
        labels_seen = set()
        for row_ints in feature_table.column("intensities").to_pylist()[:1000]:
            if row_ints is None:
                continue
            for entry in row_ints:
                labels_seen.add(entry["label"])
        assert any("TMT" in lab for lab in labels_seen), f"No TMT labels found: {labels_seen}"

    def test_anchor_protein_nonempty(self, feature_table):
        for ap in feature_table.column("anchor_protein").to_pylist():
            assert isinstance(ap, str) and len(ap) > 0

    def test_schema_validation(self, feature_table):
        from qpx.core.data import FeatureSchema

        errors = FeatureSchema.validate(feature_table)
        assert not errors, f"Schema validation errors: {errors}"


# ---------------------------------------------------------------------------
# PG conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestCdapPgConversion:
    """Validate pg.parquet output from CDAP conversion."""

    def test_file_exists(self, converted_output):
        assert (converted_output / f"{_PREFIX}.pg.parquet").exists()

    def test_has_rows(self, pg_table):
        assert pg_table.num_rows > 0

    def test_anchor_protein_nonempty(self, pg_table):
        for ap in pg_table.column("anchor_protein").to_pylist():
            assert isinstance(ap, str) and len(ap) > 0

    def test_intensities_nonnegative(self, pg_table):
        # pg is flattened since 1.1: scalar intensity column (one row per label).
        for intensity in pg_table.column("intensity").to_pylist():
            if intensity is None:
                continue
            assert intensity >= 0, f"Negative intensity: {intensity}"

    def test_pg_accessions_contain_anchor(self, pg_table):
        """The anchor protein must appear in pg_accessions."""
        anchors = pg_table.column("anchor_protein").to_pylist()
        pg_accs = pg_table.column("pg_accessions").to_pylist()
        for anchor, accs in zip(anchors, pg_accs):
            acc_names = [a["accession"] if isinstance(a, dict) else a for a in (accs or [])]
            assert anchor in acc_names, f"Anchor {anchor} not in pg_accessions {acc_names[:5]}"

    def test_schema_validation(self, pg_table):
        from qpx.core.data import PgSchema

        errors = PgSchema.validate(pg_table)
        assert not errors, f"Schema validation errors: {errors}"


# ---------------------------------------------------------------------------
# Ontology & metadata tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestCdapMetadata:
    """Validate ontology, provenance, and dataset parquet files."""

    def test_ontology_exists_and_nonempty(self, converted_output):
        path = converted_output / f"{_PREFIX}.ontology.parquet"
        assert path.exists(), "ontology.parquet not written"
        table = pq.read_table(str(path))
        assert table.num_rows > 0

    def test_rt_is_a_retention_time_not_a_scan_start_time(self, converted_output):
        """CDAP gives a PSM the retention time at half of its precursor's elution."""
        rows = pq.read_table(str(converted_output / f"{_PREFIX}.ontology.parquet")).to_pylist()
        terms = {row["view"]: (row["source_column_name"], row["ontology_accession"]) for row in rows if row["field_name"] == "rt"}
        assert terms == {view: ("RTAtPrecursorHalfElution", "MS:1000894") for view in ("psm", "feature")}

    def test_provenance_exists(self, converted_output):
        path = converted_output / f"{_PREFIX}.provenance.parquet"
        assert path.exists()
        table = pq.read_table(str(path))
        assert table.num_rows > 0

    def test_provenance_does_not_claim_sample_run(self, converted_output):
        """CDAP does not write sample/run, so provenance must not claim them."""
        path = converted_output / f"{_PREFIX}.provenance.parquet"
        table = pq.read_table(str(path))
        all_views = {view for views in table.column("output_views").to_pylist() for view in (views or [])}
        assert "sample" not in all_views
        assert "run" not in all_views

    def test_dataset_exists(self, converted_output):
        path = converted_output / f"{_PREFIX}.dataset.parquet"
        assert path.exists()
        table = pq.read_table(str(path))
        assert table.num_rows > 0


# ---------------------------------------------------------------------------
# LFQ compatibility tests
# ---------------------------------------------------------------------------


def test_cdap_lfq_precursor_area_uses_lfq_label(tmp_path):
    """CDAP LFQ PrecursorArea must be emitted with an LFQ label."""
    psm_dir = tmp_path / "lfq_psm"
    psm_dir.mkdir()
    psm_path = psm_dir / "sample_lfq.psm"
    psm_path.write_text(
        "\t".join(
            [
                "FileName",
                "ScanNum",
                "QueryPrecursorMz",
                "OriginalPrecursorMz",
                "PrecursorError(ppm)",
                "QueryCharge",
                "OriginalCharge",
                "PrecursorScanNum",
                "PrecursorArea",
                "PrecursorRelAb",
                "RTAtPrecursorHalfElution",
                "PeptideSequence",
                "AmbiguousMatch",
                "Protein",
                "DeNovoScore",
                "MSGFScore",
                "Evalue",
                "Qvalue",
                "PepQvalue",
                "PrecursorPurity",
                "FractionDecomposition",
            ]
        )
        + "\n"
        + "\t".join(
            [
                "run_lfq.raw",
                "1001",
                "500.25",
                "500.25",
                "1.2",
                "2",
                "2",
                "1000?",
                "12345.6",
                "0.1",
                "321.0",
                "PEPTIDEK",
                "0",
                "NP_000001.1(pre=K,post=A)",
                "50",
                "40",
                "0.001",
                "0.0",
                "0.0",
                "99.0,99.0",
                "99.0,99.0",
            ]
        )
        + "\n"
    )

    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter

    output_path = tmp_path / "lfq.feature.parquet"
    with CdapFeatureAdapter() as adapter:
        adapter.convert(psm_dir=str(psm_dir), output_path=str(output_path))

    table = pq.read_table(str(output_path))
    labels = {entry["label"] for row in table.column("intensities").to_pylist() for entry in (row or [])}
    assert labels == {"LFQ"}


# ---------------------------------------------------------------------------
# Peptidoform unit tests
# ---------------------------------------------------------------------------


_MIN_PSM_HEADER = [
    "FileName",
    "ScanNum",
    "QueryPrecursorMz",
    "OriginalPrecursorMz",
    "PrecursorError(ppm)",
    "QueryCharge",
    "OriginalCharge",
    "PrecursorScanNum",
    "PrecursorArea",
    "PrecursorRelAb",
    "RTAtPrecursorHalfElution",
    "PeptideSequence",
    "AmbiguousMatch",
    "Protein",
    "DeNovoScore",
    "MSGFScore",
    "Evalue",
    "Qvalue",
    "PepQvalue",
    "PrecursorPurity",
    "FractionDecomposition",
]


def _write_psm(psm_dir, name, rows, columns=_MIN_PSM_HEADER):
    """Write a minimal CDAP ``.psm`` file from a list of dict rows."""
    psm_dir.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row.get(col, "")) for col in columns))
    (psm_dir / name).write_text("\n".join(lines) + "\n")


def _base_row(**overrides):
    row = {
        "FileName": "run_a.raw",
        "ScanNum": "1000",
        "QueryPrecursorMz": "500.25",
        "OriginalPrecursorMz": "500.25",
        "PrecursorError(ppm)": "1.0",
        "QueryCharge": "2",
        "OriginalCharge": "2",
        "PrecursorScanNum": "999",
        "PrecursorArea": "10000",
        "PrecursorRelAb": "0.1",
        "RTAtPrecursorHalfElution": "300.0",
        "PeptideSequence": "PEPTIDEK",
        "AmbiguousMatch": "0",
        "Protein": "NP_000001.1(pre=K,post=A)",
        "DeNovoScore": "50",
        "MSGFScore": "40",
        "Evalue": "0.001",
        "Qvalue": "0.0",
        "PepQvalue": "0.0",
        "PrecursorPurity": "99.0,99.0",
        "FractionDecomposition": "99.0,99.0",
    }
    row.update(overrides)
    return row


def test_cdap_psms_that_all_fail_the_feature_filters_give_no_feature_or_pg(tmp_path):
    """AmbiguousMatch PSMs make no feature, so no protein group is quantified; the psm view is still written."""
    _write_psm(tmp_path / "psm", "run_a.psm", [_base_row(AmbiguousMatch="1")])

    CdapConverter().convert(tmp_path / "psm", tmp_path / "out", output_prefix="c")

    written = {path.name for path in (tmp_path / "out").iterdir()}
    assert "c.psm.parquet" in written
    assert not {"c.feature.parquet", "c.pg.parquet"} & written
    steps = pq.read_table(tmp_path / "out" / "c.provenance.parquet").to_pylist()
    assert steps[0]["output_views"] == ["psm"]
    assert set(steps[1]["output_views"]) == {"psm", "ontology"}


def test_cdap_feature_representative_from_single_psm(tmp_path):
    """Representative scan/mz/rt must all come from ONE best PSM (#250).

    Independent ``arg_min`` per column produced a Frankenstein record on
    tied/NULL Evalue. Here three PSMs share (peptidoform, charge, run); the
    winning (scan, observed_mz, rt) triple must equal exactly one input row.
    """
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter

    rows = [
        _base_row(Evalue="", ScanNum="100", QueryPrecursorMz="400.0", RTAtPrecursorHalfElution="5.0"),
        _base_row(Evalue="0.2", ScanNum="200", QueryPrecursorMz="500.0", RTAtPrecursorHalfElution="6.0"),
        _base_row(Evalue="0.2", ScanNum="300", QueryPrecursorMz="600.0", RTAtPrecursorHalfElution="7.0"),
    ]
    _write_psm(tmp_path / "psm", "frank.psm", rows)

    out = tmp_path / "frank.feature.parquet"
    with CdapFeatureAdapter() as adapter:
        adapter.convert(psm_dir=str(tmp_path / "psm"), output_path=str(out))

    table = pq.read_table(str(out))
    assert table.num_rows == 1
    scan = table.column("scan").to_pylist()[0]
    observed_mz = table.column("observed_mz").to_pylist()[0]
    rt = table.column("rt").to_pylist()[0]
    input_triples = {(100, 400.0, 5.0), (200, 500.0, 6.0), (300, 600.0, 7.0)}
    got = (scan[0], observed_mz, rt)
    assert got in input_triples, f"Frankenstein: {got} matches no input PSM"
    # Deterministic best: Evalue 0.2 tie broken by lowest scan -> row 200.
    assert got == (200, 500.0, 6.0)


def test_cdap_feature_representative_is_stable_on_full_tie(tmp_path):
    """Ties on the leading sort fields must not make payload selection depend
    on source-row order."""
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter

    rows = [
        _base_row(
            OriginalPrecursorMz="499.0",
            **{"PrecursorError(ppm)": "1.0"},
            MSGFScore="80",
            PrecursorArea="1234",
            Protein="P1(pre=K,post=A)",
        ),
        _base_row(
            OriginalPrecursorMz="501.0",
            **{"PrecursorError(ppm)": "2.0"},
            MSGFScore="20",
            PrecursorArea="9876",
            Protein="P2(pre=K,post=A)",
        ),
    ]

    outputs = []
    for name, ordered_rows in (("forward", rows), ("reverse", list(reversed(rows)))):
        psm_dir = tmp_path / name
        _write_psm(psm_dir, f"{name}.psm", ordered_rows)
        out = tmp_path / f"{name}.feature.parquet"
        with CdapFeatureAdapter() as adapter:
            adapter.convert(psm_dir=str(psm_dir), output_path=str(out))
        outputs.append(pq.read_table(out).to_pylist()[0])

    for record in outputs:
        assert record["anchor_protein"] == "P1"
        assert record["intensities"] == [{"label": "LFQ", "intensity": 1234.0}]
        scores = {score["score_name"]: score["score_value"] for score in record["additional_scores"]}
        assert scores["msgf_rawscore"] == 80.0
    assert outputs[0]["anchor_protein"] == outputs[1]["anchor_protein"]
    assert outputs[0]["intensities"] == outputs[1]["intensities"]
    assert outputs[0]["additional_scores"] == outputs[1]["additional_scores"]


def test_cdap_feature_unknown_mass_calc_mz_is_theoretical_not_observed(tmp_path):
    """An unknown mass shift stays in the peptidoform as [+mass], and
    calculated_mz is computed from it, never the observed precursor m/z (#250)."""
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter
    from qpx.converters.ptm import compute_precursor_mz

    # +123.456 is not in the CDAP mass table -> kept as a mass shift.
    rows = [_base_row(PeptideSequence="PEP+123.456TIDEK", OriginalPrecursorMz="777.7", QueryPrecursorMz="777.7")]
    _write_psm(tmp_path / "psm", "chemmod.psm", rows)

    out = tmp_path / "chemmod.feature.parquet"
    with CdapFeatureAdapter() as adapter:
        adapter.convert(psm_dir=str(tmp_path / "psm"), output_path=str(out))

    table = pq.read_table(str(out))
    assert table.num_rows == 1
    calc = table.column("calculated_mz").to_pylist()[0]
    assert table.column("peptidoform").to_pylist()[0] == "PEP[+123.4560]TIDEK"
    assert calc == pytest.approx(compute_precursor_mz("PEP[+123.4560]TIDEK", 2), abs=1e-3)


def test_cdap_pg_distinct_groups_sharing_leader(tmp_path):
    """Two distinct protein groups sharing a leading protein must NOT collapse
    into one pg (#250). ``P1;P2`` and ``P1;P3`` share leader ``P1``."""
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter
    from qpx.converters.cdap.pg_adapter import CdapPgAdapter

    rows = [
        _base_row(PeptideSequence="PEPTIDEA", Protein="P1(pre=K,post=A);P2(pre=K,post=A)"),
        _base_row(PeptideSequence="PEPTIDEB", Protein="P1(pre=K,post=A);P3(pre=K,post=A)"),
    ]
    _write_psm(tmp_path / "psm", "leader.psm", rows)

    feat = tmp_path / "leader.feature.parquet"
    with CdapFeatureAdapter() as adapter:
        adapter.convert(psm_dir=str(tmp_path / "psm"), output_path=str(feat))

    pg = tmp_path / "leader.pg.parquet"
    with CdapPgAdapter() as adapter:
        adapter.convert(feature_path=str(feat), output_path=str(pg))

    table = pq.read_table(str(pg))
    memberships = set()
    for accs in table.column("pg_accessions").to_pylist():
        names = frozenset(a["accession"] if isinstance(a, dict) else a for a in (accs or []))
        memberships.add(names)
    assert frozenset({"P1", "P2"}) in memberships
    assert frozenset({"P1", "P3"}) in memberships
    # Not collapsed to a single leader-keyed group.
    assert frozenset({"P1", "P2"}) != frozenset({"P1", "P3"})
    assert len(memberships) == 2


def test_cdap_decoys_stay_apart_from_their_targets(tmp_path):
    """A decoy keeps the marker of its accession, so its area stays out of the target's group.

    A target peptide does not come from a decoy protein that holds its sequence.
    """
    rows = [
        _base_row(PeptideSequence="PEPTIDEA", Protein="P1(pre=K,post=A);XXX_P2(pre=K,post=A)", PrecursorArea="10"),
        _base_row(PeptideSequence="AEDITPEP", Protein="XXX_P1(pre=K,post=A)", PrecursorArea="1000"),
    ]
    _write_psm(tmp_path / "psm", "run_a.psm", rows)

    CdapConverter().convert(tmp_path / "psm", tmp_path / "out", output_prefix="c")

    psms, features, groups = (
        pq.read_table(tmp_path / "out" / f"c.{view}.parquet").to_pylist() for view in ("psm", "feature", "pg")
    )
    assert [(row["protein_accessions"], row["is_decoy"]) for row in psms] == [(["P1", "XXX_P2"], False), (["XXX_P1"], True)]
    assert {(row["anchor_protein"], len(row["pg_accessions"]), row["unique"], row["is_decoy"]) for row in features} == {
        ("P1", 1, True, False),
        ("XXX_P1", 1, True, True),
    }
    assert {(*row["pg_accessions"], row["intensity"], row["is_decoy"]) for row in groups} == {
        ("P1", 10.0, False),
        ("XXX_P1", 1000.0, True),
    }


# Two features of one group, their proteins listed in different orders.
_ONE_GROUP_TWO_ORDERS = [
    _base_row(PeptideSequence="PEPTIDEA", Protein="P1(pre=K,post=A);P2(pre=K,post=A);P3(pre=K,post=A)"),
    _base_row(PeptideSequence="PEPTIDED", Protein="P1(pre=K,post=A);P3(pre=K,post=A);P2(pre=K,post=A)"),
]


def test_cdap_psms_follow_the_order_of_the_files_and_their_lines(tmp_path):
    """Files are read in parallel: the PSMs are written file by file, in name order, each in line order."""
    from qpx.converters.cdap.psm_adapter import CdapPsmAdapter

    names = [f"study_{index:02d}.psm" for index in range(8)]
    for index, name in enumerate(names):
        _write_psm(tmp_path / "psm", name, [_base_row(ScanNum=str(index * 10_000 + line)) for line in range(1, 5_001)])
    out = tmp_path / "study.psm.parquet"
    with CdapPsmAdapter() as adapter:
        adapter.convert(psm_dir=str(tmp_path / "psm"), output_path=str(out))

    scans = [scan[0] for scan in pq.read_table(out, columns=["scan"]).column("scan").to_pylist()]
    assert scans == [index * 10_000 + line for index in range(8) for line in range(1, 5_001)]


def test_cdap_channel_sums_do_not_follow_the_psm_order(tmp_path):
    """Added in one order, these reporter values round to 6817336.5 in float32; in the other, to 6817336.0."""
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter

    rows = [
        _base_row(ScanNum=str(1000 + index), **{"TMT11-126C": f"{value}/0.1"})
        for index, value in enumerate(["6805130.65", "8489.2", "3716.4"])
    ]
    tables = []
    for name, ordered in (("forward", rows), ("reverse", rows[::-1])):
        _write_psm(tmp_path / name, "group.psm", ordered, [*_MIN_PSM_HEADER, "TMT11-126C"])
        out = tmp_path / f"{name}.feature.parquet"
        with CdapFeatureAdapter() as adapter:
            adapter.convert(psm_dir=str(tmp_path / name), output_path=str(out))
        tables.append(pq.read_table(out))
    assert tables[0].column("intensities").to_pylist() == tables[1].column("intensities").to_pylist()


def test_cdap_features_come_out_in_key_order_whatever_the_psm_order(tmp_path):
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter

    tables = []
    for name, rows in (("forward", _ONE_GROUP_TWO_ORDERS), ("reverse", _ONE_GROUP_TWO_ORDERS[::-1])):
        _write_psm(tmp_path / name, "group.psm", rows)
        out = tmp_path / f"{name}.feature.parquet"
        with CdapFeatureAdapter() as adapter:
            adapter.convert(psm_dir=str(tmp_path / name), output_path=str(out))
        tables.append(pq.read_table(out))

    assert tables[0].column("sequence").to_pylist() == ["PEPTIDEA", "PEPTIDED"]
    assert tables[0].equals(tables[1])


def test_cdap_pg_does_not_follow_the_order_of_the_features(tmp_path):
    """A group lists its features in feature_id order: the order of its accessions, taken from them, stays put."""
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter
    from qpx.converters.cdap.pg_adapter import CdapPgAdapter

    _write_psm(tmp_path / "psm", "group.psm", _ONE_GROUP_TWO_ORDERS)
    features = tmp_path / "group.feature.parquet"
    with CdapFeatureAdapter() as adapter:
        adapter.convert(psm_dir=str(tmp_path / "psm"), output_path=str(features))
    table = pq.read_table(features)
    reversed_features = tmp_path / "reversed.feature.parquet"
    pq.write_table(table.take(list(range(table.num_rows))[::-1]), reversed_features)

    pgs = []
    for path in (features, reversed_features):
        out = tmp_path / path.name.replace("feature", "pg")
        with CdapPgAdapter() as adapter:
            adapter.convert(feature_path=str(path), output_path=str(out))
        pgs.append(pq.read_table(out))
    assert pgs[0].equals(pgs[1])


class TestCdapPeptidoform:
    """Unit tests for the ProForma conversion logic."""

    def test_nterm_label_strip(self):
        from qpx.converters.cdap.peptidoform import strip_label_tags

        stripped = strip_label_tags("+229.163PEPTIDEK+229.163")
        assert stripped == "PEPTIDEK"

    def test_internal_ptm(self):
        from qpx.converters.cdap.peptidoform import cdap_to_proforma

        result = cdap_to_proforma("+229.163PEPTM+15.995IDEK+229.163")
        assert "UNIMOD:" in result or "+15.995" in result

    def test_no_labels(self):
        from qpx.converters.cdap.peptidoform import strip_label_tags

        stripped = strip_label_tags("PEPTIDEK")
        assert stripped == "PEPTIDEK"

    def test_plain_sequence_roundtrip(self):
        from qpx.converters.cdap.peptidoform import cdap_to_proforma

        result = cdap_to_proforma("PEPTIDEK")
        assert result == "PEPTIDEK"

    @pytest.mark.parametrize(
        ("peptide", "expected"),
        [
            # Every delta-mass token of the CPTAC survey, at the residue it modifies
            ("+229.163PEPTIDEK+229.163", "[UNIMOD:737]-PEPTIDEK[UNIMOD:737]"),
            ("+304.207PEPTIDEK+304.207", "[UNIMOD:2016]-PEPTIDEK[UNIMOD:2016]"),
            ("+144.102PEPTIDEK+144.102", "[UNIMOD:214]-PEPTIDEK[UNIMOD:214]"),
            ("PEPTC+57.021K", "PEPTC[UNIMOD:4]K"),
            ("PEPS+79.966T+79.966Y+79.966K", "PEPS[UNIMOD:21]T[UNIMOD:21]Y[UNIMOD:21]K"),
            ("PEPM+15.995K", "PEPM[UNIMOD:35]K"),
            ("+42.011PEPTIDEK", "[UNIMOD:1]-PEPTIDEK"),
            ("+42.010PEPTIDEK", "[UNIMOD:1]-PEPTIDEK"),
            ("PEPK+114.043R", "PEPK[UNIMOD:121]R"),
            ("PEPN+0.984Q+0.984K", "PEPN[UNIMOD:7]Q[UNIMOD:7]K"),
            ("-17.027QPEPTIDEK", "[UNIMOD:28]-QPEPTIDEK"),
            # Butyryl, not the equally heavy Crotonaldehyde (UNIMOD:253)
            ("PEPK+70.042R", "PEPK[UNIMOD:1289]R"),
            ("PEP+123.456TIDEK", "PEP[+123.4560]TIDEK"),
        ],
    )
    def test_mass_tokens_resolve_to_unimod(self, peptide, expected):
        """TMTpro is UNIMOD:2016; the hand-written table mapped it to iTRAQ8plex (UNIMOD:730)."""
        from qpx.converters.cdap.peptidoform import cdap_to_proforma

        assert cdap_to_proforma(peptide) == expected


@pytest.mark.parametrize(
    ("peptide", "label"),
    [
        ("+144.102PEPTIDEK+144.102", "iTRAQ4plex"),
        ("+304.207PEPTIDEK+304.207", "TMTpro"),
        ("+229.163PEPTIDEK+229.163", "TMT6plex"),
    ],
)
@pytest.mark.parametrize("charge", [2, 3])
def test_cdap_labelled_calculated_mz_matches_pyopenms(tmp_path, peptide, label, charge):
    """``calculated_mz`` of labelled peptides equals the pyopenms ``AASequence`` m/z.

    iTRAQ4plex peptides were 162.11 Da per label too light because the Unimod
    table gave UNIMOD:214 the Glu->pyro-Glu mass (-18.0106 instead of +144.1021).
    """
    import pyopenms as oms

    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter
    from qpx.converters.cdap.psm_adapter import CdapPsmAdapter

    expected = oms.AASequence.fromString(f"({label})PEPTIDEK({label})").getMZ(charge)
    precursor = f"{expected:.4f}"
    row = _base_row(
        PeptideSequence=peptide,
        QueryCharge=str(charge),
        OriginalCharge=str(charge),
        QueryPrecursorMz=precursor,
        OriginalPrecursorMz=precursor,
    )
    _write_psm(tmp_path / "psm", "label.psm", [row])

    for adapter_cls, name in [(CdapPsmAdapter, "psm"), (CdapFeatureAdapter, "feature")]:
        out = tmp_path / f"label.{name}.parquet"
        with adapter_cls() as adapter:
            adapter.convert(psm_dir=str(tmp_path / "psm"), output_path=str(out))
        assert pq.read_table(str(out)).column("calculated_mz").to_pylist() == [pytest.approx(expected, abs=1e-4)]


class TestCdapPgUnits:
    """pg rows are per plex or sample, not per fraction file."""

    RUNS = ("01CPTAC_CompRef_UCEC_A_PNNL_20180621_B1S5_f01", "01CPTAC_CompRef_UCEC_A_PNNL_20180621_B1S5_f02")

    @staticmethod
    def _pg(tmp_path, **kwargs):
        CdapConverter().convert(_FIXTURE_DIR, tmp_path, output_prefix="c", **kwargs)
        return pq.read_table(tmp_path / "c.pg.parquet").to_pylist()

    def test_fraction_suffix_groups_runs(self, tmp_path):
        rows = self._pg(tmp_path)
        assert {tuple(row["grouped_runs"]) for row in rows} == {self.RUNS}

    def test_one_row_per_group_and_channel_without_null_labels(self, tmp_path):
        rows = self._pg(tmp_path)
        keys = [(tuple(str(member) for member in row["pg_accessions"]), row["label"]) for row in rows]
        assert len(keys) == len(set(keys))
        assert {row["label"] for row in rows} == set(CHANNEL_LABELS["tmt10plex"].values())
        assert any(row["intensity"] is None for row in rows)

    def test_explicit_units_take_precedence(self, tmp_path):
        units = {run: [run] for run in self.RUNS}
        assert {tuple(row["grouped_runs"]) for row in self._pg(tmp_path, run_units=units)} == {(run,) for run in self.RUNS}

    def test_sdrf_defines_the_units(self, tmp_path):
        sdrf = tmp_path / "study.sdrf.tsv"
        columns = ("source name", "comment[data file]", "comment[label]", "comment[fraction identifier]")
        columns += ("characteristics[biological replicate]", "comment[technical replicate]")
        lines = ["\t".join(columns)]
        lines += [f"s{i}\t{run}.raw\tTMT126\t1\t1\t1" for i, run in enumerate(self.RUNS)]
        sdrf.write_text("\n".join(lines) + "\n")
        assert {tuple(row["grouped_runs"]) for row in self._pg(tmp_path, sdrf_path=sdrf)} == {(run,) for run in self.RUNS}


def test_runs_without_a_fraction_suffix_stay_separate():
    from qpx.converters.cdap.pg_adapter import units_from_fraction_names

    assert units_from_fraction_names(["a_f01", "a_F02", "b_f1", "c"]) == {
        "a_F02": ["a_F02", "a_f01"],
        "a_f01": ["a_F02", "a_f01"],
        "b_f1": ["b_f1"],
        "c": ["c"],
    }


def test_canonical_labels_follow_the_plex():
    from qpx.converters.cdap.constants import CANONICAL_LABELS

    assert CANONICAL_LABELS["TMT10-131"] == "TMT131"
    assert CANONICAL_LABELS["TMT11-131N"] == "TMT131N"
    assert CANONICAL_LABELS["TMT11-126C"] == "TMT126"
    assert CANONICAL_LABELS["TMT18-135N"] == "TMT135N"
    assert CANONICAL_LABELS["iTRAQ114"] == "ITRAQ114"


def test_convert_under_a_limit_too_low_says_what_it_needs(tmp_path, process_memory):
    """Under a --max-memory below the estimate of its peak, the conversion stops before it writes a view, saying what it needs."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    out = tmp_path / "out"

    result = CliRunner().invoke(
        convert, ["cdap", "--psm-dir", str(_FIXTURE_DIR), "--output-folder", str(out), "--max-memory", "300MB"]
    )

    assert result.exit_code == 1
    assert re.search(r"--max-memory 300MB is too low: this input needs about \d+MB$", result.output.strip())
    assert not list(out.iterdir())
