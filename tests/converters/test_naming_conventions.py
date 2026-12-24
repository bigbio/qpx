"""One rule per dataset for run names, protein accessions, modification names and MS1 labels."""

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from qpx.converters.cdap.base_adapter import CdapBaseAdapter
from qpx.converters.channel_labels import normalize_label, plex_for_columns
from qpx.converters.diann.base_adapter import decoy_protein_group_sql
from qpx.converters.diann.pg_adapter import DiannPgAdapter
from qpx.converters.ptm import from_proforma
from qpx.core.files import run_file_stem
from qpx.pdc.metadata import _strip_raw_extension
from qpx.transforms.accession_normalizer import normalize_parquet, to_bare


@pytest.mark.parametrize(
    "name",
    ["run.raw", "run.RAW", "run.mzML", "run.mzml.gz", "run.d", "run.d.zip", "run.wiff", "run.wiff2", "run.htrms", "run.mgf"],
)
def test_every_converter_stems_a_run_file_alike(name):
    assert run_file_stem(name) == "run"
    assert CdapBaseAdapter.strip_run_extension(name) == "run"
    assert _strip_raw_extension(name) == "run"
    with DiannPgAdapter() as adapter:
        adapter._define_run_name([name], None)
        assert adapter._conn.execute("SELECT run_name(?)", [name]).fetchone() == ("run",)


@pytest.mark.parametrize(
    ("reported", "names"),
    [
        (["X", "X.raw"], ["X", "X.raw"]),
        (["X.raw", "Y.raw"], ["X.raw", "Y"]),
        (["X", "X.raw", "Y.raw"], ["X", "X.raw", "Y"]),
        (["O'Brien.DIA", "Y.raw"], ["O'Brien.DIA", "Y"]),
        (["O'Brien.DIA.raw", "Y"], ["O'Brien.DIA", "Y"]),
    ],
)
def test_a_run_that_the_sdrf_has_keeps_its_name(tmp_path, reported, names):
    """X.raw is the run of X.raw.raw, whatever other runs the SDRF lacks; Y.raw, of DIA-NN's copy Y.raw.dia, is the run Y."""
    sdrf = tmp_path / "x.sdrf.tsv"
    files = ("X.raw", "X.raw.raw", "Y.raw", "O'Brien.DIA.raw")
    sdrf.write_text("source name\tcomment[data file]\n" + "".join(f"S\t{file}\n" for file in files))
    with DiannPgAdapter() as adapter:
        assert adapter._define_run_name(reported, str(sdrf)) == dict(zip(reported, names))


def test_two_runs_of_a_report_are_not_given_one_name():
    """Without an SDRF that has both, X.raw may be the run of X.raw.raw."""
    with DiannPgAdapter() as adapter, pytest.raises(ValueError, match="no data file .* apart: X$"):
        adapter._define_run_name(["X", "X.raw", "Y.raw"], None)


def test_diann_decoy_group_carries_bare_accessions():
    sql = decoy_protein_group_sql("'sp|O95299|NDUAA_HUMAN;P12345'", "1")
    assert duckdb.connect().execute(f"SELECT {sql}").fetchone()[0] == "DECOY_O95299;DECOY_P12345"


@pytest.mark.parametrize(
    "full, bare",
    [
        ("sp|P04114|APOB_HUMAN", "P04114"),
        ("REV__sp|P04114|APOB_HUMAN", "REV__P04114"),
        ("DECOY_sp|P04114|APOB_HUMAN", "DECOY_P04114"),
        ("CONTAM_sp|CONTAM_P02768|X", "CONTAM_P02768"),
    ],
)
def test_normalizer_strips_prefixed_decoys_and_contaminants(full, bare):
    assert to_bare(full) == bare


def test_normalizer_moves_entry_names_to_pg_names(tmp_path):
    source = tmp_path / "in.pg.parquet"
    pq.write_table(
        pa.table(
            {
                "pg_accessions": [
                    ["sp|P04114|A_HUMAN", "sp|P02768|B_HUMAN"],
                    ["sp|P68871|C_HUMAN", "P69905"],
                    ["sp|P01308|E_HUMAN"],
                ],
                "pg_names": [None, None, ["kept"]],
                "anchor_protein": ["sp|P04114|A_HUMAN", "sp|P68871|C_HUMAN", "sp|P01308|E_HUMAN"],
            }
        ),
        source,
    )
    output = tmp_path / "out.pg.parquet"
    normalize_parquet(source, output)
    table = pq.read_table(output)
    assert table.column("pg_accessions").to_pylist() == [["P04114", "P02768"], ["P68871", "P69905"], ["P01308"]]
    # Names align with accessions, so a group with an unnamed member has none.
    assert table.column("pg_names").to_pylist() == [["A_HUMAN", "B_HUMAN"], None, ["kept"]]


@pytest.mark.parametrize(
    "view, sort_order, keep_order",
    [
        ("feature", b"anchor_protein,peptidoform,charge,run_file_name", False),
        ("psm", b"peptidoform,charge,run_file_name,scan", True),
        ("psm", b"protein_accessions,peptidoform,charge", False),
    ],
)
def test_normalizer_drops_only_accession_sort_orders(tmp_path, view, sort_order, keep_order):
    """Accession rewrites drop accession sort orders but keep unrelated ones and rounding metadata."""
    source = tmp_path / f"in.{view}.parquet"
    accessions = ["sp|Q15149|PLEC_HUMAN", "tr|P04114|APOB_HUMAN"]
    column = "anchor_protein" if view == "feature" else "protein_accessions"
    values = accessions if view == "feature" else [[accession] for accession in accessions]
    table = pa.table(
        {
            column: values,
            "peptidoform": ["ANOTHERK", "PEPTIDEK"],
            "charge": [2, 2],
            "run_file_name": ["run_01", "run_01"],
            "scan": [[1], [2]],
            "rt": [1.0, 2.0],
        }
    )
    with pq.ParquetWriter(source, table.schema) as writer:
        writer.write_table(table)
        writer.add_key_value_metadata({b"qpx.sort_order": sort_order, b"qpx.mantissa_bits": b'{"rt":16}'})

    output = tmp_path / f"out.{view}.parquet"
    result = normalize_parquet(source, output)

    assert result["accessions_changed"] == 2
    normalized = pq.read_table(output)
    expected = ["Q15149", "P04114"] if view == "feature" else [["Q15149"], ["P04114"]]
    assert normalized.column(column).to_pylist() == expected
    footer = pq.read_metadata(output).metadata
    assert footer.get(b"qpx.sort_order") == (sort_order if keep_order else None)
    assert footer[b"qpx.mantissa_bits"] == b'{"rt":16}'


def test_modification_name_is_the_unimod_title_without_metadata():
    _, modifications = from_proforma("AC[UNIMOD:4]K", "ACK")
    assert [(entry["name"], entry["accession"]) for entry in modifications] == [("Carbamidomethyl", "UNIMOD:4")]


@pytest.mark.parametrize(
    "spelling, label",
    [
        ("iTRAQ reagent 114", "ITRAQ114"),
        ("iTRAQ4plex-114", "ITRAQ114"),
        ("TMTpro-134C", "TMT134C"),
        ("TMT6plex-127", "TMT127"),
        ("TMT10plex-127", "TMT10plex-127"),  # not a channel of the plex it names
        ("label free sample", "LFQ"),
    ],
)
def test_reporter_spellings_resolve_to_their_channel(spelling, label):
    assert normalize_label(spelling) == label


def test_partial_plex_takes_the_position_of_the_table_size():
    labels = {"ITRAQ114", "ITRAQ115", "ITRAQ116", "ITRAQ117"}
    assert {v: k for k, v in plex_for_columns("iTRAQ", labels, 4).items()}["ITRAQ114"] == 1
    assert {v: k for k, v in plex_for_columns("iTRAQ", labels, 8).items()}["ITRAQ114"] == 2
