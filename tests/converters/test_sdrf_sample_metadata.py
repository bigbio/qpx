"""Sample ontology accessions read from SDRF characteristics."""

import pyarrow as pa
import pyarrow.parquet as pq

from qpx.converters.sdrf import SdrfConverter
from qpx.core.data import SampleSchema


def _convert_sdrf(tmp_path, header, rows):
    source = tmp_path / "input.sdrf.tsv"
    source.write_text("\n".join("\t".join(row) for row in [header, *rows]) + "\n", encoding="utf-8")
    output = tmp_path / "sample.parquet"
    with SdrfConverter(duckdb_threads=1) as converter:
        converter.convert(str(source), sample_output=str(output))
    table = pq.read_table(output)
    assert SampleSchema.validate_full(table, strict=True).is_valid
    return table


def test_sample_accessions_use_sdrf_terms(tmp_path):
    terms = [
        ("organism", "organism", "Homo sapiens", "NCBITaxon:9606"),
        ("organism part", "organism_part", "bone marrow", "UBERON:0002371"),
        ("disease", "disease", "breast cancer", "MONDO:0007254"),
        ("cell line", "cell_line", "HeLa", "CVCL_0030"),
        ("cell type", "cell_type", "epithelial cell", "CL:0000066"),
        ("sex", "sex", "female", "PATO:0000383"),
        ("developmental stage", "developmental_stage", "adult stage", "HsapDv:0000087"),
        ("ancestry category", "ancestry", "European", "HANCESTRO:0005"),
        ("material type", "material_type", "cell culture", "EFO:0000322"),
    ]
    header = ["source name", *(f"characteristics[{source}]" for source, _, _, _ in terms)]
    table = _convert_sdrf(tmp_path, header, [["S1", *(f"NT={name};AC={ac}" for _, _, name, ac in terms)]])

    row = table.to_pylist()[0]
    for _, field, name, accession in terms:
        assert row[field] == name
        assert row[f"{field}_accession"] == accession
        assert table.schema.field(f"{field}_accession").type == pa.string()
        assert table.schema.field(f"{field}_accession").nullable


def test_a_custom_accession_column_does_not_replace_the_accession_of_a_term(tmp_path):
    """characteristics[organism accession] and [antibody accession] name fields that a term's AC= fills."""
    header = [
        "source name",
        "characteristics[organism]",
        "characteristics[organism accession]",
        "characteristics[antibody]",
        "characteristics[antibody accession]",
    ]
    rows = [["S1", "NT=Homo sapiens;AC=NCBITaxon:9606", "NCBITaxon:10090", "NT=anti-CD3;AC=AB:1", "AB:2"]]
    row = _convert_sdrf(tmp_path, header, rows).to_pylist()[0]
    assert row["organism_accession"] == "NCBITaxon:9606"
    assert row["antibody_accession"] == "AB:1"


def test_cellosaurus_accessions_follow_the_cell_line_columns(tmp_path):
    table = _convert_sdrf(
        tmp_path,
        ["source name", *["characteristics[cell line]"] * 2, *["characteristics[cellosaurus accession]"] * 2],
        [
            ["S1", "HEK293", "Neuro-2a", "CVCL_0045", "CVCL_0470"],
            ["S1", "HEK293", "Neuro-2a", "CVCL_0045", "CVCL_0470"],
            ["S2", "HeLa", "NMuMG", "CVCL_0030", "not available"],
        ],
    )

    first, second = table.to_pylist()
    assert first["cell_line"] == "HEK293; Neuro-2a"
    assert first["cell_line_accession"] == "CVCL_0045; CVCL_0470"
    assert second["cell_line"] == "HeLa; NMuMG"
    assert second["cell_line_accession"] is None
    assert "cellosaurus_accession" not in table.column_names


def test_cellosaurus_column_without_cell_line_names(tmp_path):
    table = _convert_sdrf(tmp_path, ["source name", "characteristics[cellosaurus accession]"], [["S1", "CVCL_0092"]])

    row = table.to_pylist()[0]
    assert row["cell_line"] is None
    assert row["cell_line_accession"] == "CVCL_0092"
    assert "cellosaurus_accession" not in table.column_names


def test_sample_accessions_keep_pairs_and_skip_missing_ids(tmp_path):
    table = _convert_sdrf(
        tmp_path,
        ["source name", "characteristics[organism]", "characteristics[disease]", "characteristics[treatment]"],
        [
            ["S1", "NT=human;AC=NCBITaxon:9606", "NT=normal;AC=not applicable", "not available"],
            ["S1", "NT=Homo sapiens;AC=NCBITaxon:9606", "NT=normal;AC=not applicable", "NT=drug;AC=CHEBI:23888"],
            ["S1", "NT=human;AC=NCBITaxon:9606", "NT=normal;AC=not applicable", "not available"],
            ["S2", "NT=human;AC=NCBITaxon:9606", "not available", "not applicable"],
            ["S2", "yeast", "not available", "not applicable"],
        ],
    )

    first, second = table.to_pylist()
    assert first["organism"] == "human; Homo sapiens"
    assert first["organism_accession"] == "NCBITaxon:9606; NCBITaxon:9606"
    assert first["disease"] == "normal"
    assert first["treatment"] == "drug"
    assert first["treatment_accession"] == "CHEBI:23888"
    assert second["organism"] == "human; yeast"
    assert second["organism_accession"] is None
    assert second["disease"] == "not available"
    assert second["treatment"] == "not applicable"
    assert second["treatment_accession"] is None
    assert table.column("organism_part_accession").null_count == table.num_rows
    assert table.column("disease_accession").null_count == table.num_rows


def test_a_cell_line_without_an_accession_in_some_rows_keeps_it_from_the_others(tmp_path):
    header = ["source name", "characteristics[cell line]", "characteristics[cellosaurus accession]"]
    rows = [["S1", "A", "not available"], ["S1", "B", "CVCL_000B"], ["S1", "A", "CVCL_000A"]]
    row = _convert_sdrf(tmp_path, header, rows).to_pylist()[0]

    assert row["cell_line"] == "A; B"
    assert row["cell_line_accession"] == "CVCL_000A; CVCL_000B"
