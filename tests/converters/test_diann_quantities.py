"""DIA-NN 2.x reports: unmeasured zeros, measured m/z, plexDIA channels and the report-only pg view."""

import logging

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from qpx.cli.transform.quantify import _quantify_sdrf_mapping, _sdrf_samples
from qpx.converters.diann.converter import parse_diann_mod_masses
from qpx.converters.diann.feature_adapter import DiannFeatureAdapter
from qpx.converters.diann.pg_adapter import DiannPgAdapter
from tests.conftest import read_view_table

# Theoretical m/z of PEPTIDEK 2+ and of its mTRAQ-light form, as DIA-NN reports in Precursor.Mz.
_MZ = 464.7347285
_MTRAQ_MZ = 604.8296915


def _row(**overrides) -> dict:
    row = {
        "Run": "run_A.raw",
        "Protein.Group": "P1",
        "Protein.Ids": "P1",
        "Protein.Names": "N1",
        "Genes": "G1",
        "Modified.Sequence": "PEPTIDEK",
        "Stripped.Sequence": "PEPTIDEK",
        "Precursor.Id": "PEPTIDEK2",
        "Precursor.Charge": 2,
        "Proteotypic": 1,
        "Q.Value": 0.001,
        "Precursor.Quantity": 100.0,
        "Precursor.Mz": _MZ,
        "Ms1.Apex.Mz.Delta": 0.0023,
        "RT": 10.0,
        "IM": 0.0,
        "Predicted.IM": 0.0,
        "PG.MaxLFQ": 900.0,
        "PG.Q.Value": 0.002,
        "Global.PG.Q.Value": 0.003,
        "GG.Q.Value": 0.004,
    }
    row.update(overrides)
    return row


def _sdrf(tmp_path, labels) -> str:
    path = tmp_path / "plex.sdrf.tsv"
    pd.DataFrame(
        [{"source name": f"S_{label}", "comment[data file]": "run_A.raw", "comment[label]": label} for label in labels]
    ).to_csv(path, sep="\t", index=False)
    return str(path)


def _features(tmp_path, rows, sdrf=None, mod_masses=(), **options) -> list[dict]:
    report = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(report, sep="\t", index=False)
    output = tmp_path / "out.feature.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(diann_report=str(report), output_path=str(output), sdrf_path=sdrf, mod_masses=mod_masses, **options)
    return read_view_table(output).to_pylist()


def _pg(tmp_path, rows, sdrf=None, **options) -> list[dict]:
    report = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(report, sep="\t", index=False)
    output = tmp_path / "out.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(diann_report=str(report), pg_matrix_path=None, output_path=str(output), sdrf_path=sdrf, **options)
    return read_view_table(output).to_pylist()


def _mtraq_rows(**per_channel) -> list[dict]:
    """One mTRAQ precursor in channels 0, 4 and 8 (DIA-NN 2.x plexDIA), each overridden by *per_channel*."""
    rows = []
    for channel, offset in (("0", 0.0), ("4", 2.0035497), ("8", 4.0070994)):
        rows.append(
            _row(
                **{
                    "Channel": channel,
                    "Modified.Sequence": "(mTRAQ)PEPTIDEK(mTRAQ)",
                    "Precursor.Id": f"(mTRAQ-{channel})PEPTIDEK(mTRAQ-{channel})2",
                    "Precursor.Mz": _MTRAQ_MZ + offset,
                    **per_channel.get(channel, {}),
                }
            )
        )
    return rows


def test_unmeasured_zeros_are_null(tmp_path):
    """DIA-NN writes 0 for a quantity it has not estimated and for ion mobility without IMS."""
    rows = [
        _row(**{"Precursor.Quantity": 0.0}),
        _row(**{"Modified.Sequence": "PEPTIDER", "Stripped.Sequence": "PEPTIDER", "Precursor.Id": "PEPTIDER2", "IM": 0.9}),
    ]

    features = {row["sequence"]: row for row in _features(tmp_path, rows)}

    assert features["PEPTIDEK"]["intensities"] == [{"label": "LFQ", "intensity": None}]
    assert features["PEPTIDEK"]["ion_mobility"] is None
    assert "predicted_im" not in {param["cv_name"] for param in features["PEPTIDEK"]["cv_params"]}
    assert features["PEPTIDER"]["intensities"] == [{"label": "LFQ", "intensity": 100.0}]
    assert features["PEPTIDER"]["ion_mobility"] == pytest.approx(0.9)


def test_observed_mz_is_the_measured_ms1_apex(tmp_path):
    """Precursor.Mz is theoretical; the measured m/z adds Ms1.Apex.Mz.Delta, and a zero offset measured nothing."""
    rows = [
        _row(),
        _row(
            **{
                "Modified.Sequence": "PEPTIDER",
                "Stripped.Sequence": "PEPTIDER",
                "Precursor.Id": "PEPTIDER2",
                "Ms1.Apex.Mz.Delta": 0.0,
            }
        ),
    ]

    features = {row["sequence"]: row for row in _features(tmp_path, rows)}

    measured = features["PEPTIDEK"]
    assert measured["observed_mz"] == pytest.approx(_MZ + 0.0023, abs=1e-4)
    assert measured["mass_error_ppm"] == pytest.approx(0.0023 / _MZ * 1e6, abs=0.1)
    assert features["PEPTIDER"]["observed_mz"] is None
    assert features["PEPTIDER"]["mass_error_ppm"] is None


def test_unique_is_a_one_protein_group_of_a_peptide_mapping_nowhere_else(tmp_path):
    """Proteotypic follows DIA-NN's grouping level; unique follows feature.yaml through Protein.Ids."""
    rows = [
        _row(),
        _row(
            **{
                "Modified.Sequence": "PEPTIDER",
                "Stripped.Sequence": "PEPTIDER",
                "Precursor.Id": "PEPTIDER2",
                "Protein.Ids": "P1;P2",
            }
        ),
        _row(
            **{
                "Modified.Sequence": "PEPTIDEH",
                "Stripped.Sequence": "PEPTIDEH",
                "Precursor.Id": "PEPTIDEH2",
                "Protein.Group": "P3;P4",
                "Protein.Ids": "P3;P4",
            }
        ),
    ]

    unique = {row["sequence"]: row["unique"] for row in _features(tmp_path, rows)}

    assert unique == {"PEPTIDEK": True, "PEPTIDER": False, "PEPTIDEH": False}


def test_plexdia_channels_resolve_to_canonical_sdrf_labels(tmp_path):
    """DIA-NN names mTRAQ channels 0/4/8; the SDRF declares MTRAQ0/4/8, and the feature
    peptidoform is the light partner's in canonical form."""
    sdrf = _sdrf(tmp_path, ["MTRAQ0", "MTRAQ4", "MTRAQ8"])

    feature = _features(tmp_path, _mtraq_rows(), sdrf)[0]
    pg = _pg(tmp_path, _mtraq_rows(), sdrf)

    assert [entry["label"] for entry in feature["intensities"]] == ["MTRAQ0", "MTRAQ4", "MTRAQ8"]
    assert feature["peptidoform"] == "[UNIMOD:888]-PEPTIDEK[UNIMOD:888]"
    assert feature["calculated_mz"] == pytest.approx(_MTRAQ_MZ)
    assert sorted(row["label"] for row in pg) == ["MTRAQ0", "MTRAQ4", "MTRAQ8"]


def test_plexdia_representative_channel_is_deterministic(tmp_path):
    """Scalar fields come from the best q-value channel, ties broken by label; m/z describes the lightest partner."""
    tied = _mtraq_rows(**{"0": {"RT": 10.0}, "4": {"RT": 10.2}, "8": {"RT": 10.4}})
    best_heavy = _mtraq_rows(**{"0": {"RT": 10.0, "Q.Value": 0.002}, "8": {"RT": 10.4, "Q.Value": 0.0005}})

    tied_rt = [_features(tmp_path, rows)[0]["rt"] for rows in (tied, tied[::-1])]
    heavy = _features(tmp_path, best_heavy[::-1])[0]

    assert tied_rt == [pytest.approx(600.0)] * 2
    assert heavy["rt"] == pytest.approx(624.0)
    assert heavy["observed_mz"] == pytest.approx(_MTRAQ_MZ + 0.0023, abs=1e-4)
    assert heavy["mass_error_ppm"] == pytest.approx(0.0023 / _MTRAQ_MZ * 1e6, abs=0.1)


def test_a_plexdia_multiplet_without_its_lightest_partner_has_no_mass_error(tmp_path):
    """Its peptidoform and calculated m/z are those of the lightest partner, its observed m/z that of a heavier one."""
    [feature] = _features(tmp_path, _mtraq_rows()[1:], _sdrf(tmp_path, ["MTRAQ0", "MTRAQ4", "MTRAQ8"]))

    assert feature["calculated_mz"] == pytest.approx(_MTRAQ_MZ)
    assert feature["observed_mz"] == pytest.approx(_MTRAQ_MZ + 2.0035497 + 0.0023, abs=1e-4)
    assert feature["mass_error_ppm"] is None


def test_plexdia_pg_keeps_each_channels_scores_without_a_matrix(tmp_path):
    """DIA-NN writes no pg matrix for a channel report; each channel keeps its own q-value,
    and a channel MaxLFQ of 0 is a labelled row with a null intensity."""
    rows = _mtraq_rows(**{"0": {"PG.Q.Value": 0.001}, "4": {"PG.Q.Value": 0.02}, "8": {"PG.Q.Value": 0.03, "PG.MaxLFQ": 0.0}})

    pg = {row["label"]: row for row in _pg(tmp_path, rows)}

    assert {label: row["pg_qvalue"] for label, row in pg.items()} == {
        "0": pytest.approx(0.001),
        "4": pytest.approx(0.02),
        "8": pytest.approx(0.03),
    }
    assert pg["8"]["intensity"] is None
    assert pg["0"]["intensity"] == 900.0
    assert len(pg) == 3
    for row in pg.values():
        assert row["feature_counts"] == {"total_features": 1, "unique_features": 1}


def test_pg_counts_charge_and_normalized_peptidoform_without_precursor_id(tmp_path):
    """Two notations for one modification collapse, while different charges stay distinct."""
    rows = [
        _row(**{"Modified.Sequence": f"PEPS({mod})IDEK", "Stripped.Sequence": "PEPSIDEK", "Precursor.Charge": charge})
        for mod, charge in [("UniMod:21", 2), ("Phospho", 2), ("Phospho", 3)]
    ]
    for row in rows:
        del row["Precursor.Id"]
        del row["Proteotypic"]

    [pg] = _pg(tmp_path, rows)

    assert pg["peptide_counts"] == {"total_sequences": 1, "unique_sequences": 1}
    assert pg["feature_counts"] == {"total_features": 2, "unique_features": 2}


@pytest.mark.parametrize("evidence", [{}, {"Protein.Ids": "P1", "Decoy": 1}])
def test_pg_counts_are_null_without_mapping_evidence_or_for_decoys(tmp_path, evidence):
    """Groups without target mapping evidence have unknown counts."""
    row = _row()
    del row["Protein.Ids"]
    [pg] = _pg(tmp_path, [row | evidence])

    assert pg["is_decoy"] == bool(evidence)
    assert pg["peptide_counts"] is None
    assert pg["feature_counts"] is None


@pytest.mark.parametrize(
    ("other_group", "qvalue_threshold", "expected_runs", "shared"),
    [
        pytest.param("P1;P2", None, {"run_A", "run_B"}, True, id="overlapping"),
        pytest.param("P2", None, {"run_A", "run_B"}, False, id="disjoint"),
        pytest.param("P1;P2", 0.01, {"run_A"}, False, id="overlap-filtered"),
    ],
)
def test_pg_counts_use_known_group_overlap_without_protein_ids(tmp_path, other_group, qvalue_threshold, expected_runs, shared):
    """Without Protein.Ids, overlap among retained target groups proves sharing."""
    rows = [
        _row(),
        _row(**{"Run": "run_B.raw", "Protein.Group": other_group, "Q.Value": 0.02}),
    ]
    for row in rows:
        del row["Protein.Ids"]

    pg = {row["anchor_run"]: row for row in _pg(tmp_path, rows, qvalue_threshold=qvalue_threshold)}

    assert set(pg) == expected_runs
    for row in pg.values():
        assert row["peptide_counts"] == ({"total_sequences": 1, "unique_sequences": 0} if shared else None)
        assert row["feature_counts"] == ({"total_features": 1, "unique_features": 0} if shared else None)


def test_pg_counts_combine_specificity_per_object_across_runs(tmp_path):
    """The dataset's groups determine specificity, and a shared form makes its sequence shared."""
    rows = [
        _row(**{"Protein.Group": "P1;P4"}),
        _row(**{"Protein.Group": "P1;P4", "Protein.Ids": "P1;P4", "Precursor.Charge": 3, "Precursor.Id": "PEPTIDEK3"}),
        _row(**{"Run": "run_B.raw", "Protein.Group": "P2;P4", "Protein.Ids": "P2", "PG.Q.Value": 0.2}),
        _row(**{"Run": "run_C.raw", "Protein.Group": "P1;P5", "Protein.Ids": "P1", "Q.Value": 0.2}),
    ]
    features = {
        row["charge"]: row["is_group_unique"]
        for row in _features(tmp_path, rows, qvalue_threshold=0.01)
        if row["run_file_name"] == "run_A"
    }
    assert features == {2: True, 3: False}
    pg = {row["anchor_run"]: row for row in _pg(tmp_path, rows, batch_rows=1, qvalue_threshold=0.01)}

    assert pg["run_A"]["peptide_counts"] == {"total_sequences": 1, "unique_sequences": 0}
    assert pg["run_A"]["feature_counts"] == {"total_features": 2, "unique_features": 1}
    assert set(pg) == {"run_A", "run_B"}


def test_pg_counts_detect_unknown_features_separately_from_sequences(tmp_path):
    """A known form resolves its sequence and leaves other forms of that sequence unknown."""
    rows = [
        _row(),
        _row(**{"Protein.Ids": None, "Precursor.Charge": 3, "Precursor.Id": "PEPTIDEK3"}),
    ]
    [pg] = _pg(tmp_path, rows)

    assert pg["peptide_counts"] == {"total_sequences": 1, "unique_sequences": 1}
    assert pg["feature_counts"] is None


def test_silac_channels_drop_the_label_tag(tmp_path):
    """DIA-NN marks plexDIA SILAC residues with a zero-mass (SILAC) tag; the light peptidoform has no label."""
    rows = [
        _row(**{"Channel": channel, "Modified.Sequence": "PEPTIDEK(SILAC)", "Precursor.Id": f"PEPTIDEK(SILAC-{channel})2"})
        for channel in ("L", "H")
    ]

    feature = _features(tmp_path, rows, _sdrf(tmp_path, ["SILAC light", "SILAC heavy"]))[0]

    assert feature["peptidoform"] == "PEPTIDEK"
    assert [entry["label"] for entry in feature["intensities"]] == ["SILAC heavy", "SILAC light"]


def test_modifications_named_in_the_log_resolve_by_mass(tmp_path):
    """--original-mods reports keep the declared names; the logged declaration gives their mass."""
    log = tmp_path / "diann.log"
    log.write_text("diann --f run_A.raw --var-mod Phos,79.966331,STY --fixed-mod Carbamidomethyl,57.021464,C\n")
    rows = [_row(**{"Modified.Sequence": "PEPS(Phos)IDEK", "Stripped.Sequence": "PEPSIDEK", "Precursor.Id": "PEPS(Phos)IDEK2"})]

    masses = parse_diann_mod_masses(str(log))
    feature = _features(tmp_path, rows, mod_masses=masses)[0]

    assert masses == (("Phos", 79.966331), ("Carbamidomethyl", 57.021464))
    assert feature["peptidoform"] == "PEPS[UNIMOD:21]IDEK"
    assert feature["calculated_mz"] is not None


def test_pg_zero_maxlfq_is_null_and_warns(tmp_path, caplog):
    """DIA-NN 2.x has no PG.Quantity and writes PG.MaxLFQ = 0 for a group it did not quantify."""
    with caplog.at_level(logging.WARNING):
        pg = _pg(tmp_path, [_row(**{"PG.MaxLFQ": 0.0})])

    assert [(row["label"], row["intensity"], row["cv_params"]) for row in pg] == [("LFQ", None, None)]
    assert "No DIA-NN protein group has a quantity" in caplog.text


def test_pg_carries_the_spec_mapped_quantities_and_scores(tmp_path):
    """pg.md maps PG.Normalised, PG.TopN, Genes.MaxLFQ(.Unique) and the QuantUMS qualities.

    DIA-NN 1.8 reports Genes.Quantity and Genes.Normalised too.
    """
    row = _row(
        **{
            "PG.Quantity": 1000.0,
            "PG.Normalised": 950.0,
            "PG.TopN": 0.0,
            "Genes.MaxLFQ": 880.0,
            "Genes.MaxLFQ.Unique": 870.0,
            "Genes.Quantity": 860.0,
            "Genes.Normalised": 850.0,
            "PG.MaxLFQ.Quality": 0.8,
            "Genes.MaxLFQ.Quality": 0.7,
            "Genes.MaxLFQ.Unique.Quality": 0.65,
            "Lib.PG.Q.Value": 0.005,
            "Protein.Q.Value": 0.006,
        }
    )

    pg = _pg(tmp_path, [row])[0]

    additional = {entry["intensity_name"]: entry["intensity_value"] for entry in pg["additional_intensities"][0]["intensities"]}
    scores = {score["score_name"]: (score["score_value"], score["higher_better"]) for score in pg["additional_scores"]}
    assert pg["intensity"] == 1000.0
    assert additional == {
        "maxlfq": 900.0,
        "normalize_intensity": 950.0,
        "genes_maxlfq": 880.0,
        "genes_maxlfq_unique": 870.0,
        "genes_quantity": 860.0,
        "genes_normalize_intensity": 850.0,
    }
    assert scores["pg_maxlfq_quality"] == (pytest.approx(0.8), True)
    assert scores["genes_maxlfq_quality"] == (pytest.approx(0.7), True)
    assert scores["genes_maxlfq_unique_quality"] == (pytest.approx(0.65), True)
    assert scores["lib_pg_qvalue"] == (pytest.approx(0.005), False)
    assert scores["protein_qvalue"] == (pytest.approx(0.006), False)
    # PG.Q.Value is the pg_qvalue column only (#377).
    assert pg["pg_qvalue"] == pytest.approx(0.002)
    assert "pg_qvalue" not in scores


def test_pg_annotation_is_the_first_in_report_order(tmp_path):
    """A group's names and genes come from its first annotated report row, however DuckDB orders a batch.

    Once a report spans row groups and threads, DuckDB returns a batch's rows in no
    fixed order, and the first non-empty annotation changed from run to run.
    """
    groups = [f"P{index}" for index in range(1, 21)]
    # The first row group ends with the first annotated rows; DuckDB reads the
    # later row groups, annotated differently, while it is still on the first.
    blocks = [("", 500), (".first", 1), (".later", 3500)]
    columns = {name: [value] * (len(groups) * sum(repeats for _, repeats in blocks)) for name, value in _row().items()}
    columns["Protein.Group"] = columns["Protein.Ids"] = groups * sum(repeats for _, repeats in blocks)
    columns["Protein.Names"] = [
        suffix and f"N{group}{suffix}" for suffix, repeats in blocks for _ in range(repeats) for group in groups
    ]
    columns["Genes"] = [suffix and f"G{group}{suffix}" for suffix, repeats in blocks for _ in range(repeats) for group in groups]
    report = tmp_path / "report.parquet"
    pq.write_table(pa.table(columns), report, row_group_size=len(groups) * 501)
    output = tmp_path / "out.pg.parquet"
    with DiannPgAdapter(duckdb_threads=8) as adapter:
        adapter.convert(diann_report=str(report), pg_matrix_path=None, output_path=str(output))

    out = read_view_table(output).to_pylist()
    assert sorted((row["anchor_protein"], row["pg_names"], row["gg_accessions"]) for row in out) == [
        (group, [f"N{group}.first"], [f"G{group}.first"]) for group in sorted(groups)
    ]


def test_pg_genes_of_an_all_numeric_column_stay_text(tmp_path):
    """DuckDB types a TSV report's all-numeric Genes column as numbers; the gene names stay text."""
    out = _pg(tmp_path, [_row(Genes=1001), _row(**{"Protein.Group": "P2", "Protein.Ids": "P2", "Genes": 1002})])

    assert sorted((row["gg_accessions"], row["gg_names"]) for row in out) == [(["1001"], ["1001"]), (["1002"], ["1002"])]


def test_quantify_reads_numeric_plexdia_labels(tmp_path):
    """An SDRF of DIA-NN channel labels 0/4/8 maps them as text instead of crashing on numbers."""
    path = tmp_path / "numeric.sdrf.tsv"
    pd.DataFrame(
        [{"source name": f"S{label}", "comment[data file]": "run_A.raw", "comment[label]": label} for label in (0, 4, 8)]
    ).to_csv(path, sep="\t", index=False)

    mapping = _quantify_sdrf_mapping(path)

    assert mapping["_label_key"].tolist() == ["0", "4", "8"]


def test_quantify_keeps_a_sample_named_na(tmp_path):
    """A source name of NA is a sample, not the missing value that stopped the command."""
    path = tmp_path / "na.sdrf.tsv"
    path.write_text("source name\tcomment[data file]\tcomment[label]\nNA\trun_A.raw\tlabel free sample\n")
    assert _quantify_sdrf_mapping(path)["SampleID"].tolist() == ["NA"]


def test_quantify_finds_a_run_by_its_name_before_an_extension_is_taken_off(tmp_path):
    """The run of A.wiff.dia is A.wiff, beside the run A of A.wiff, as in PXD054417."""
    path = tmp_path / "runs.sdrf.tsv"
    files = {"S1": "A.wiff", "S2": "A.wiff.dia", "S3": "B.raw"}
    header = "source name\tcomment[data file]\tcomment[label]\n"
    path.write_text(header + "".join(f"{sample}\t{file}\tlabel free sample\n" for sample, file in files.items()))
    samples, _ = _sdrf_samples(pd.DataFrame({"run_file_name": ["A", "A.wiff", "B", "B.raw"], "label": "LFQ"}), path)
    assert list(samples) == ["S1", "S2", "S3", "S3"]


def test_a_run_that_the_sdrf_names_with_an_extension_keeps_it(tmp_path):
    """DIA-NN and the MS-info files name the run of run_A.DIA.raw run_A.DIA, as in IPX0003407000; run_B.wiff is that of run_B.wiff."""
    sdrf = tmp_path / "x.sdrf.tsv"
    pd.DataFrame(
        [
            {"source name": f"S{number}", "comment[data file]": file, "comment[label]": "label free sample"}
            for number, file in enumerate(("run_A.DIA.raw", "run_B.wiff"))
        ]
    ).to_csv(sdrf, sep="\t", index=False)
    rows = [_row(Run=run, **{"PG.MaxLFQ": 0.0, "Fragment.Quant.Raw": "5;"}) for run in ("run_A.DIA", "run_B.wiff")]
    report = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(report, sep="\t", index=False)
    for run, scan in (("run_A.DIA", 7), ("run_B", 8)):
        pd.DataFrame({"rt": [600.0], "scan": [scan], "precursor_mz": [_MZ]}).to_parquet(tmp_path / f"{run}_ms_info.parquet")
    with DiannFeatureAdapter() as adapter:
        paths = {"diann_report": str(report), "output_path": str(tmp_path / "out.feature.parquet"), "sdrf_path": str(sdrf)}
        adapter.convert(**paths, mzml_info_folder=str(tmp_path))
        assert adapter.write_fragments(str(tmp_path / "out.fragment.parquet"), None)
    features = pq.read_table(tmp_path / "out.feature.parquet").to_pylist()
    assert {row["run_file_name"]: row["scan"] for row in features} == {"run_A.DIA": [7], "run_B": [8]}
    assert {row["id_run_file_name"] for row in features} == {"run_A.DIA", "run_B"}
    assert set(pq.read_table(tmp_path / "out.fragment.parquet")["run_file_name"].to_pylist()) == {"run_A.DIA", "run_B"}
    matrix = tmp_path / "report.pg_matrix.tsv"
    quantities = {"D:\\data\\run_A.DIA.raw": 7200.0, "D:\\data\\run_B.wiff.dia": 8200.0}
    pd.DataFrame([{"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1", **quantities}]).to_csv(
        matrix, sep="\t", index=False
    )
    with DiannPgAdapter() as adapter:
        paths = {"diann_report": str(report), "output_path": str(tmp_path / "out.pg.parquet"), "sdrf_path": str(sdrf)}
        adapter.convert(**paths, pg_matrix_path=str(matrix))
    groups = read_view_table(tmp_path / "out.pg.parquet").to_pylist()
    assert {row["grouped_runs"][0]: row["intensity"] for row in groups} == {"run_A.DIA": 7200.0, "run_B": 8200.0}


def test_pepmap_lists_every_protein_of_the_converted_peptidoforms(tmp_path):
    """Protein.Ids reaches the pepmap view: all mapped proteins, target rows within the q-value cut only."""
    rows = [
        _row(**{"Protein.Group": "P1", "Protein.Ids": "P1;P9"}),
        _row(**{"Run": "run_B.raw", "Protein.Group": "P1", "Protein.Ids": "P1;P8"}),
        _row(**{"Modified.Sequence": "SAMPLER", "Stripped.Sequence": "SAMPLER", "Protein.Ids": "P2", "Protein.Group": "P2"}),
        _row(**{"Modified.Sequence": "LATER", "Stripped.Sequence": "LATER", "Q.Value": 0.2}),
        _row(**{"Decoy": 1, "Protein.Ids": "P7"}),
    ]
    rows = [{"Decoy": 0, **row} for row in rows]
    report = tmp_path / "report.tsv"
    pd.DataFrame(rows).to_csv(report, sep="\t", index=False)
    pepmap = tmp_path / "out.pepmap.parquet"
    with DiannFeatureAdapter() as adapter:
        adapter.convert(diann_report=str(report), output_path=str(tmp_path / "out.feature.parquet"), qvalue_threshold=0.01)
        assert adapter.write_pepmap(str(pepmap))

    entries = {
        row["peptidoform"]: ([protein["accession"] for protein in row["pg_accessions"]], row["is_unique"])
        for row in pq.read_table(pepmap).to_pylist()
    }
    assert entries == {"PEPTIDEK": (["P1", "P8", "P9"], False), "SAMPLER": (["P2"], True)}


def test_site_occupancy_probabilities_become_scores_and_candidates(tmp_path):
    """Site.Occupancy.Probabilities, PTM.Site.Confidence and Peptidoform.Q.Value reach the feature."""
    row = _row(
        **{
            "Modified.Sequence": "PEPS(UniMod:21)TK",
            "Stripped.Sequence": "PEPSTK",
            "Precursor.Id": "PEPS(UniMod:21)TK2",
            "Site.Occupancy.Probabilities": "PEPS(UniMod:21){0.92}T(UniMod:21){0.08}K",
            "PTM.Site.Confidence": 0.92,
            "Peptidoform.Q.Value": 0.004,
        }
    )
    feature = _features(tmp_path, [row])[0]

    assert [(c["position"], c["amino_acid"], c["name"], c["probability"], c["assigned"], c["alternative_group"])
            for c in feature["modification_candidates"]] == [
        (4, "S", "Phospho", 0.92, True, 1),
        (5, "T", "Phospho", 0.08, False, 1),
    ]  # fmt: skip
    score = feature["modifications"][0]["positions"][0]["scores"][0]
    assert (score["score_name"], score["score_value"]) == ("localization_probability", pytest.approx(0.92))
    scores = {s["score_name"]: s["score_value"] for s in feature["additional_scores"]}
    assert scores["diann_ptm_site_confidence"] == pytest.approx(0.92)
    assert scores["diann_peptidoform_qvalue"] == pytest.approx(0.004)


def test_occupancy_of_a_fixed_modification_and_declared_mass(tmp_path):
    """Only bracketed values are sites; a name declared in the log resolves to its mass."""
    from qpx.converters.diann.constants import occupancy_sites

    assert occupancy_sites("C(UniMod:4)PM(UniMod:35){1.0}K", "CPMK") == {"UNIMOD:35": {3: 1.0}}
    assert occupancy_sites("(Custom){0.5}PK(Custom){0.5}", "PK", (("Custom", 12.5),)) == {"+12.5000": {0: 0.5, 2: 0.5}}
    assert occupancy_sites("PEPK", "PEPK") == {}


def test_numeric_protein_ids_are_read_as_text(tmp_path):
    """A custom FASTA's numeric ids stay identifiers: the views split and compare them as text."""
    rows = [_row(**{"Protein.Group": "12345;67890", "Protein.Ids": "12345"})]

    [pg] = _pg(tmp_path, rows)
    [feature] = _features(tmp_path, rows)

    assert pg["peptide_counts"] == {"total_sequences": 1, "unique_sequences": 1}
    assert feature["is_group_unique"] is True


@pytest.mark.parametrize("group", ["DECOY_P1", " DECOY_P1"])
def test_pg_counts_are_null_for_a_group_of_decoy_proteins_the_report_does_not_flag(tmp_path, group):
    """A pg row written as a decoy has null counts, as when DIA-NN flags the precursor a decoy."""
    [pg] = _pg(tmp_path, [_row(**{"Protein.Group": group, "Protein.Ids": "DECOY_P1", "Decoy": 0})])

    assert pg["is_decoy"] is True
    assert (pg["peptide_counts"], pg["feature_counts"]) == (None, None)


@pytest.mark.parametrize(
    ("run", "column"),
    [("run_A.raw", "run_A.raw"), ("run_A", "D:\\data\\run_A.raw"), ("run_A", "/data/run_A.mzML"), ("run_A", "run_A")],
)
def test_pg_matrix_keeps_numeric_identifiers(tmp_path, run, column):
    """The PG matrix intensity of a group whose identifier is all digits is found, its leading zeros kept.

    DIA-NN names the column of a run by the path it was given.
    """
    report = tmp_path / "report.tsv"
    pd.DataFrame([_row(**{"Run": run, "Protein.Group": "00123", "Protein.Ids": "00123", "PG.MaxLFQ": 0.0})]).to_csv(
        report, sep="\t", index=False
    )
    matrix = tmp_path / "report.pg_matrix.tsv"
    pd.DataFrame([{"Protein.Group": "00123", "Protein.Names": "N1", "Genes": "G1", column: 7200.0}]).to_csv(
        matrix, sep="\t", index=False
    )
    output = tmp_path / "out.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(diann_report=str(report), pg_matrix_path=str(matrix), output_path=str(output))
    [pg] = read_view_table(output).to_pylist()
    assert (pg["anchor_protein"], pg["intensity"]) == ("00123", 7200.0)


@pytest.mark.parametrize(
    ("runs", "files", "columns"),
    [
        (["X.raw", "X.DIA.raw"], [], {"/data/X.DIA.raw": "X.DIA"}),
        (["X.DIA", "Y"], ["X.DIA.raw", "Y.raw"], {"X.DIA": "X.DIA", "Y": "Y"}),
        (["X", "X.raw"], ["X.raw", "X.raw.raw"], {"X": "X", "X.raw": "X.raw"}),
        (["X", "X.raw"], ["X.raw", "X.raw.raw"], {"X.raw": "X", "X.raw.raw": "X.raw"}),
        (["X"], [], {"X.raw": "X", "X.DIA.raw": None}),
        (["X.raw"], [], {"X.raw": None, "X.raw.raw": "X"}),
    ],
)
def test_a_pg_matrix_column_is_that_of_the_run_the_report_has(tmp_path, runs, files, columns):
    """It is named by the file of the run, or as the run is, whichever the report has; the report may lack a run."""
    report, matrix, sdrf = (tmp_path / name for name in ("report.tsv", "report.pg_matrix.tsv", "x.sdrf.tsv"))
    pd.DataFrame([_row(Run=run, **{"PG.MaxLFQ": 0.0}) for run in runs]).to_csv(report, sep="\t", index=False)
    quantities = {column: 1000.0 * number for number, column in enumerate(columns, start=1)}
    header = {"Protein.Group": "P1", "Protein.Names": "N1", "Genes": "G1"}
    pd.DataFrame([{**header, **quantities}]).to_csv(matrix, sep="\t", index=False)
    sdrf.write_text("source name\tcomment[data file]\n" + "".join(f"S\t{file}\n" for file in files))
    output = tmp_path / "out.pg.parquet"
    with DiannPgAdapter() as adapter:
        adapter.convert(str(report), str(matrix), str(output), sdrf_path=str(sdrf))
    read = {row["grouped_runs"][0]: row["intensity"] for row in read_view_table(output).to_pylist()}
    expected = {run: quantities[column] for column, run in columns.items() if run}
    assert {run: value for run, value in read.items() if value} == expected


@pytest.mark.parametrize("folders", ["ab", "aa"])
def test_pg_matrix_with_two_columns_of_a_run_is_rejected(tmp_path, folders):
    """Files of one name in two folders are one Run in the report, and so is a file given twice."""
    report, matrix = tmp_path / "report.tsv", tmp_path / "report.pg_matrix.tsv"
    pd.DataFrame([_row()]).to_csv(report, sep="\t", index=False)
    columns = ["Protein.Group", "Protein.Names", "Genes", *(f"{folder}/run_A.raw" for folder in folders)]
    matrix.write_text("\t".join(columns) + "\nP1\tN1\tG1\t1.0\t2.0\n")
    with DiannPgAdapter() as adapter, pytest.raises(ValueError, match="several columns of the same run: run_A"):
        adapter.convert(diann_report=str(report), pg_matrix_path=str(matrix), output_path=str(tmp_path / "out.pg.parquet"))
