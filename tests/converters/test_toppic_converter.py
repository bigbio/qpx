"""TopPIC converter tests: PrSM and proteoform XML to the top-down views."""

from __future__ import annotations

import importlib
import re

import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner
from defusedxml.ElementTree import fromstring, tostring

from qpx.cli.main import qpx_main
from qpx.converters.toppic.converter import ToppicConverter
from qpx.converters.toppic.reader import parse_prsm
from qpx.core.memory import MemoryLimit

# Two spectra of one proteoform (the second localises the dimethyl to another
# range), and one spectrum of a second proteoform (N-terminally acetylated).
PRSM_XML = """<?xml version="1.0" encoding="UTF-8"?>
<prsm_list>
<prsm>
  <file_name>G:/data/run01_ms2.msalign</file_name>
  <prsm_id>1</prsm_id>
  <spectrum_id>10</spectrum_id>
  <spectrum_scan>42</spectrum_scan>
  <spectrum_number>1</spectrum_number>
  <ori_prec_mass>9243.0000000000</ori_prec_mass>
  <adjusted_prec_mass>9242.9500000000</adjusted_prec_mass>
  <fdr>1.0000000000e-03</fdr>
  <proteoform_fdr>2.0000000000e-03</proteoform_fdr>
  <match_peak_num>30.0000000000</match_peak_num>
  <match_fragment_num>20.0000000000</match_fragment_num>
  <norm_match_fragment_num>22.0000000000</norm_match_fragment_num>
  <fraction_feature_time_apex>319.9100000000</fraction_feature_time_apex>
  <sample_feature_id>4468</sample_feature_id>
  <sample_feature_inte>7665410533.8699989319</sample_feature_inte>
  <proteoform>
    <fasta_seq>
      <seq_name>sp|P02313|HMGN2_BOVIN</seq_name>
      <seq_desc>Non-histone chromosomal protein HMG-17</seq_desc>
    </fasta_seq>
    <prot_mod><name>NME</name></prot_mod>
    <start_pos>1</start_pos>
    <end_pos>6</end_pos>
    <proteo_cluster_id>33</proteo_cluster_id>
    <prot_id>6</prot_id>
    <variable_ptm_num>1</variable_ptm_num>
    <unexpected_ptm_num>0</unexpected_ptm_num>
    <proteo_match_seq>M.PKR(K)[Dimethyl]AE.</proteo_match_seq>
    <mass_shift_list>
      <mass_shift>
        <left_bp_pos>3</left_bp_pos>
        <right_bp_pos>4</right_bp_pos>
        <shift>28.0313000000</shift>
        <alteration_list>
          <alteration>
            <left_bp_pos>3</left_bp_pos>
            <right_bp_pos>4</right_bp_pos>
            <alter_type><name>Variable</name></alter_type>
            <mass>28.0313000000</mass>
            <mod>
              <ori_residue>
                <amino_acid><name>Lysine</name></amino_acid>
                <ptm><abbreviation>No PTM</abbreviation><unimod>-1</unimod></ptm>
              </ori_residue>
              <mod_residue>
                <amino_acid><name>Lysine</name></amino_acid>
                <ptm><abbreviation>Dimethyl</abbreviation><unimod>36</unimod></ptm>
              </mod_residue>
            </mod>
          </alteration>
        </alteration_list>
      </mass_shift>
    </mass_shift_list>
  </proteoform>
  <extreme_value>
    <one_protein_probability>1.0e-10</one_protein_probability>
    <test_number>2.0e+00</test_number>
    <adjust_factor>1.0</adjust_factor>
    <p_value>2.0e-10</p_value>
    <e_value>2.0e-10</e_value>
  </extreme_value>
</prsm>
<prsm>
  <file_name>G:/data/run01_ms2.msalign</file_name>
  <prsm_id>2</prsm_id>
  <spectrum_id>11</spectrum_id>
  <spectrum_scan>43</spectrum_scan>
  <spectrum_number>1</spectrum_number>
  <ori_prec_mass>9243.0000000000</ori_prec_mass>
  <adjusted_prec_mass>9242.9500000000</adjusted_prec_mass>
  <fdr>5.0000000000e-03</fdr>
  <proteoform_fdr>2.0000000000e-03</proteoform_fdr>
  <match_peak_num>12.0000000000</match_peak_num>
  <match_fragment_num>9.0000000000</match_fragment_num>
  <norm_match_fragment_num>10.0000000000</norm_match_fragment_num>
  <fraction_feature_time_apex>320.5000000000</fraction_feature_time_apex>
  <sample_feature_id>4468</sample_feature_id>
  <sample_feature_inte>7665410533.8699989319</sample_feature_inte>
  <proteoform>
    <fasta_seq>
      <seq_name>sp|P02313|HMGN2_BOVIN</seq_name>
      <seq_desc>Non-histone chromosomal protein HMG-17</seq_desc>
    </fasta_seq>
    <prot_mod><name>NME</name></prot_mod>
    <start_pos>1</start_pos>
    <end_pos>6</end_pos>
    <proteo_cluster_id>33</proteo_cluster_id>
    <prot_id>6</prot_id>
    <variable_ptm_num>1</variable_ptm_num>
    <unexpected_ptm_num>0</unexpected_ptm_num>
    <proteo_match_seq>M.PK(RK)[Dimethyl]AE.</proteo_match_seq>
    <mass_shift_list>
      <mass_shift>
        <left_bp_pos>2</left_bp_pos>
        <right_bp_pos>4</right_bp_pos>
        <shift>28.0313000000</shift>
        <alteration_list>
          <alteration>
            <left_bp_pos>2</left_bp_pos>
            <right_bp_pos>4</right_bp_pos>
            <alter_type><name>Variable</name></alter_type>
            <mass>28.0313000000</mass>
            <mod>
              <ori_residue>
                <amino_acid><name>Lysine</name></amino_acid>
                <ptm><abbreviation>No PTM</abbreviation><unimod>-1</unimod></ptm>
              </ori_residue>
              <mod_residue>
                <amino_acid><name>Lysine</name></amino_acid>
                <ptm><abbreviation>Dimethyl</abbreviation><unimod>36</unimod></ptm>
              </mod_residue>
            </mod>
          </alteration>
        </alteration_list>
      </mass_shift>
    </mass_shift_list>
  </proteoform>
  <extreme_value>
    <one_protein_probability>1.0e-05</one_protein_probability>
    <test_number>2.0e+00</test_number>
    <adjust_factor>1.0</adjust_factor>
    <p_value>2.0e-05</p_value>
    <e_value>2.0e-05</e_value>
  </extreme_value>
</prsm>
<prsm>
  <file_name>G:/data/run01_ms2.msalign</file_name>
  <prsm_id>3</prsm_id>
  <spectrum_id>12</spectrum_id>
  <spectrum_scan>44</spectrum_scan>
  <spectrum_number>1</spectrum_number>
  <ori_prec_mass>9243.0000000000</ori_prec_mass>
  <adjusted_prec_mass>9242.9500000000</adjusted_prec_mass>
  <fdr>1.0000000000e-02</fdr>
  <proteoform_fdr>1.0000000000e-02</proteoform_fdr>
  <match_peak_num>8.0000000000</match_peak_num>
  <match_fragment_num>6.0000000000</match_fragment_num>
  <norm_match_fragment_num>7.0000000000</norm_match_fragment_num>
  <fraction_feature_time_apex>321.0000000000</fraction_feature_time_apex>
  <sample_feature_id>4469</sample_feature_id>
  <sample_feature_inte>1.0000000000e+09</sample_feature_inte>
  <proteoform>
    <fasta_seq>
      <seq_name>sp|P02313|HMGN2_BOVIN</seq_name>
      <seq_desc>Non-histone chromosomal protein HMG-17</seq_desc>
    </fasta_seq>
    <prot_mod><name>NME_ACETYLATION_PRO</name></prot_mod>
    <start_pos>1</start_pos>
    <end_pos>6</end_pos>
    <proteo_cluster_id>90</proteo_cluster_id>
    <prot_id>6</prot_id>
    <variable_ptm_num>0</variable_ptm_num>
    <unexpected_ptm_num>0</unexpected_ptm_num>
    <proteo_match_seq>M.[Acetyl]-PKRKAE.</proteo_match_seq>
    <mass_shift_list/>
  </proteoform>
  <extreme_value>
    <one_protein_probability>1.0e-03</one_protein_probability>
    <test_number>2.0e+00</test_number>
    <adjust_factor>1.0</adjust_factor>
    <p_value>2.0e-03</p_value>
    <e_value>2.0e-03</e_value>
  </extreme_value>
</prsm>
</prsm_list>
"""

# The producer's cutoff file reports the first proteoform only.
PROTEOFORM_XML = PRSM_XML.partition("</prsm>")[0] + "</prsm>\n</prsm_list>\n"


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _write_mzml(path, scans=(42, 43, 44), peaks=((100.5, 10.0), (200.25, 20.0))):
    """Write a minimal mzML whose spectra carry the native IDs ``scan=<n>``."""
    import pyopenms as oms

    experiment = oms.MSExperiment()
    for scan in scans:
        spectrum = oms.MSSpectrum()
        spectrum.setNativeID(f"scan={scan}")
        spectrum.setMSLevel(2)
        spectrum.setRT(300.0)
        spectrum.set_peaks(([mz for mz, _ in peaks], [intensity for _, intensity in peaks]))
        experiment.addSpectrum(spectrum)
    oms.MzMLFile().store(str(path), experiment)
    return path


def test_conversion_writes_both_views(tmp_path):
    """Two spectra of one proteoform and one of another become three PrSMs and two proteoforms."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run")

    prsm_table = pq.read_table(out / "run.prsm.parquet")
    td_table = pq.read_table(out / "run.proteoform_composition.parquet")
    assert prsm_table.num_rows == 3
    assert td_table.num_rows == 2

    # The two spectra of one proteoform share its id, whatever range each localises.
    by_scan = {row["scan"][0]: row for row in prsm_table.to_pylist()}
    assert by_scan[42]["proteoform_composition_id"] == by_scan[43]["proteoform_composition_id"]
    assert by_scan[42]["proteoform_composition_id"] != by_scan[44]["proteoform_composition_id"]

    # The run is the base name of the spectrum file, and the accession is bare.
    assert {row["run_file_name"] for row in prsm_table.to_pylist()} == {"run01"}
    assert {row["protein_accessions"][0] for row in prsm_table.to_pylist()} == {"P02313"}

    # Termini and the N-terminal form.
    first = by_scan[42]
    assert (first["protein_start"], first["protein_end"]) == (2, 7)
    assert first["prev_amino_acid"] == "M" and first["next_amino_acid"] is None
    assert first["n_terminal_form"] == "NME"

    # The dimethyl is a composition; its localisation range is in mass_shifts.
    assert first["modifications"] == [{"name": "Dimethyl", "accession": "UNIMOD:36", "positions": []}]
    assert first["peptidoform"] == "PKRK[UNIMOD:36]AE"
    assert first["mass_shifts"][0]["left_bp_pos"] == 4
    assert first["mass_shifts"][0]["right_bp_pos"] == 4
    assert by_scan[43]["mass_shifts"][0]["left_bp_pos"] == 3
    assert by_scan[43]["mass_shifts"][0]["right_bp_pos"] == 4

    # A protein N-terminal acetylation is a ProForma prefix.
    assert by_scan[44]["n_terminal_form"] == "NME_ACETYLATION_PRO"
    assert by_scan[44]["peptidoform"] == "[UNIMOD:1]-PKRKAE"

    # The proteoform view aggregates the PrSMs.
    td = {row["proteoform_composition_id"]: row for row in td_table.to_pylist()}
    merged = td[by_scan[42]["proteoform_composition_id"]]
    assert merged["psm_count"] == 2
    assert merged["intensity"] == pytest.approx(7665410533.87, rel=1e-6)
    assert merged["grouped_runs"] == ["run01"]
    # TopPIC quantifies label-free: both views carry the LFQ channel.
    assert merged["label"] == "LFQ"
    assert {row["label"] for row in prsm_table.to_pylist()} == {"LFQ"}

    # TopPIC determines its termini and reports no level, precursor confidence or
    # fragment charge; a PrSM is identified by its spectrum and peptidoform.
    assert {row["termini_determined"] for row in prsm_table.to_pylist()} == {True}
    assert {row["proteoform_level"] for row in prsm_table.to_pylist()} == {None}
    assert {row["precursor_mass_qscore"] for row in prsm_table.to_pylist()} == {None}
    assert {row["proteoform_mass_source"] for row in prsm_table.to_pylist()} == {None}
    assert {row["charge_array"] for row in prsm_table.to_pylist()} == {None}
    assert pq.read_schema(out / "run.prsm.parquet").metadata[b"identity_composite"] == (b"run_file_name,scan,peptidoform,charge")
    assert pq.read_schema(out / "run.proteoform_composition.parquet").metadata[b"identity_composite"] == (
        b"protein_accession,sequence,protein_start,protein_end,modification_signature,grouped_runs,label"
    )


def test_conversion_summary_counts_the_top_down_views(tmp_path):
    """The conversion summary counts the PrSMs and proteoform compositions a TopPIC conversion writes."""
    from qpx.converters.summary import conversion_summary

    out = tmp_path / "out"
    ToppicConverter().convert(_write(tmp_path, "run_prsm.xml", PRSM_XML), out, "run")

    summary = conversion_summary(out)
    assert summary["n_prsms"] == pq.read_metadata(out / "run.prsm.parquet").num_rows > 0
    assert summary["n_proteoform_compositions"] == pq.read_metadata(out / "run.proteoform_composition.parquet").num_rows > 0


def test_prsms_join_their_compositions_on_the_foreign_key(tmp_path):
    """An unqualified join of the two top-down views uses prsm.proteoform_composition_id, not another shared column."""
    import qpx

    out = tmp_path / "out"
    ToppicConverter().convert(_write(tmp_path, "run_prsm.xml", PRSM_XML), out, "run")

    ds = qpx.open_dataset(str(out))
    assert ds.prsm._auto_join_key(ds.proteoform_composition) == "proteoform_composition_id"
    assert ds.proteoform_composition._auto_join_key(ds.prsm) == "proteoform_composition_id"


def test_proteoform_file_restricts_the_prsm_view(tmp_path):
    """The proteoform file is the cutoff result: PrSMs of other proteoforms are left out."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    proteoform = _write(tmp_path, "run_proteoform.xml", PROTEOFORM_XML)
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", proteoform_path=proteoform)

    assert pq.read_table(out / "run.prsm.parquet").num_rows == 2
    td = pq.read_table(out / "run.proteoform_composition.parquet")
    assert td.num_rows == 1
    assert td.column("psm_count").to_pylist() == [2]


def test_max_qvalue_filters_prsms(tmp_path):
    """A PrSM above the q-value cutoff is dropped, and its proteoform with it."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", max_qvalue=0.002)

    prsm_table = pq.read_table(out / "run.prsm.parquet")
    assert sorted(row["prsm_id"] for row in prsm_table.to_pylist()) == [1]
    td = pq.read_table(out / "run.proteoform_composition.parquet")
    assert td.num_rows == 1  # the second proteoform has no PrSM left


def test_max_qvalue_leaves_a_proteoform_of_the_prsms_it_keeps(tmp_path):
    """Without a proteoform file, a cluster is represented by a PrSM within the cutoff, though another has a better e-value."""
    # PrSM 1, the better e-value, now fails the cutoff that PrSM 2 passes.
    text = PRSM_XML.replace("<fdr>1.0000000000e-03</fdr>", "<fdr>X</fdr>", 1)
    text = text.replace("<fdr>5.0000000000e-03</fdr>", "<fdr>1.0000000000e-03</fdr>", 1).replace(
        "<fdr>X</fdr>", "<fdr>5.0000000000e-03</fdr>"
    )
    prsm = _write(tmp_path, "run_prsm.xml", text)
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", max_qvalue=0.002)

    [kept] = pq.read_table(out / "run.prsm.parquet").to_pylist()
    [composition] = pq.read_table(out / "run.proteoform_composition.parquet").to_pylist()
    assert kept["prsm_id"] == 2
    assert composition["peptidoform"] == kept["peptidoform"]
    assert composition["proteoform_composition_id"] == kept["proteoform_composition_id"]


# A limit far above the worker's own memory: a pytest worker can hold more than 1 GB before this test.
@pytest.mark.parametrize("resources", [[], ["--max-memory", "16GB", "--max-cpus", "2"]])
def test_cli_converts(tmp_path, resources):
    """``qpxc convert toppic`` writes both views and the dataset metadata."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    out = tmp_path / "out"
    result = CliRunner().invoke(
        qpx_main,
        ["convert", "toppic", "--prsm-path", str(prsm), "--output-folder", str(out), "--output-prefix", "run", *resources],
    )
    assert result.exit_code == 0, result.output
    assert (out / "run.prsm.parquet").is_file()
    assert (out / "run.proteoform_composition.parquet").is_file()
    assert (out / "run.dataset.parquet").is_file()


def test_mzml_peaks_are_attached(tmp_path):
    """``--mzml-dir`` attaches the peaks of each PrSM's scan, and the footer says so."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    mzml = tmp_path / "mzml"
    mzml.mkdir()
    _write_mzml(mzml / "run01.mzML")
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", mzml_dir=mzml)

    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    # The run is run01 after the _ms2 suffix is dropped; its mzML is found by name.
    assert rows[0]["mz_array"] == pytest.approx([100.5, 200.25])
    assert rows[0]["intensity_array"] == pytest.approx([10.0, 20.0])
    metadata = pq.ParquetFile(out / "run.prsm.parquet").metadata.metadata
    assert metadata[b"spectrum_content"] == b"all_peaks"


def test_missing_mzml_leaves_arrays_null(tmp_path):
    """Without a readable mzML the arrays stay null and no spectrum_content is declared."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    empty = tmp_path / "mzml"
    empty.mkdir()
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", mzml_dir=empty)

    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    assert all(row["mz_array"] is None and row["intensity_array"] is None for row in rows)
    metadata = pq.ParquetFile(out / "run.prsm.parquet").metadata.metadata
    assert b"spectrum_content" not in metadata


def _prsm_xml(proteoforms):
    """A TopPIC prsm XML around one ``<proteoform>`` body per spectrum.

    Each body is ``(match_seq, start, end, form, mass_shift_alterations)``, with
    the alterations as ``(left_bp_pos, right_bp_pos, mass, abbreviation, unimod)``.
    """
    prsms = []
    for index, (match_seq, start, end, form, alterations) in enumerate(proteoforms, start=1):
        shifts = ""
        if alterations:
            shift = "".join(
                f"""
          <alteration>
            <left_bp_pos>{left}</left_bp_pos><right_bp_pos>{right}</right_bp_pos>
            <alter_type><name>Protein variable</name></alter_type>
            <mass>{mass}</mass>
            <mod>
              <ori_residue><amino_acid><name>Lysine</name></amino_acid>
                <ptm><abbreviation>No PTM</abbreviation><unimod>-1</unimod></ptm></ori_residue>
              <mod_residue><amino_acid><name>Lysine</name></amino_acid>
                <ptm><abbreviation>{abbreviation}</abbreviation><unimod>{unimod}</unimod></ptm></mod_residue>
            </mod>
          </alteration>"""
                for left, right, mass, abbreviation, unimod in alterations
            )
            shifts = f"<mass_shift_list><mass_shift><left_bp_pos>0</left_bp_pos><right_bp_pos>1</right_bp_pos><shift>{alterations[0][2]}</shift><alteration_list>{shift}</alteration_list></mass_shift></mass_shift_list>"
        prsms.append(
            f"""<prsm>
  <file_name>G:/data/run01_ms2.msalign</file_name>
  <prsm_id>{index}</prsm_id>
  <spectrum_scan>{40 + index}</spectrum_scan>
  <ori_prec_mass>1000.0</ori_prec_mass>
  <adjusted_prec_mass>1000.0</adjusted_prec_mass>
  <fdr>0.0</fdr>
  <proteoform_fdr>0.0</proteoform_fdr>
  <proteoform>
    <fasta_seq><seq_name>sp|P02313|HMGN2_BOVIN</seq_name><seq_desc>x</seq_desc></fasta_seq>
    <prot_mod><name>{form}</name></prot_mod>
    <start_pos>{start}</start_pos><end_pos>{end}</end_pos>
    <proteo_cluster_id>-1</proteo_cluster_id><prot_id>6</prot_id>
    <variable_ptm_num>0</variable_ptm_num><unexpected_ptm_num>0</unexpected_ptm_num>
    <proteo_match_seq>{match_seq}</proteo_match_seq>
    {shifts}
  </proteoform>
</prsm>"""
        )
    return '<?xml version="1.0" encoding="UTF-8"?>\n<prsm_list>\n' + "\n".join(prsms) + "\n</prsm_list>\n"


def test_n_terminal_acetylation_is_counted_once(tmp_path):
    """TopPIC writes the acetyl as both the form and a position-1 shift; ProForma carries it once."""
    prsm = _write(
        tmp_path,
        "run_prsm.xml",
        _prsm_xml([("M.[Acetyl]-PKRKAE.", 1, 6, "NME_ACETYLATION_SER", [(0, 1, 42.010565, "Acetyl", 1)])]),
    )
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run")
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]

    assert row["n_terminal_form"] == "NME_ACETYLATION_SER"
    assert row["peptidoform"] == "[UNIMOD:1]-PKRKAE"
    assert row["peptidoform"].count("[UNIMOD:1]") == 1
    assert row["modifications"] is None
    assert row["modification_signature"] == "N:UNIMOD:1"
    assert row["proteoform_mass"] is not None


def test_modifications_without_an_accession_stay_distinct(tmp_path):
    """Two unexpected shifts of different mass, both without an accession, are two proteoforms."""
    prsm = _write(
        tmp_path,
        "run_prsm.xml",
        _prsm_xml(
            [
                ("M.PKR(K)[+15.9949]AE.", 1, 6, "NME", [(3, 4, 15.9949, "No PTM", -1)]),
                ("M.PKR(K)[+42.0106]AE.", 1, 6, "NME", [(3, 4, 42.0106, "No PTM", -1)]),
            ]
        ),
    )
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run")
    prsm_table = pq.read_table(out / "run.prsm.parquet")
    td_table = pq.read_table(out / "run.proteoform_composition.parquet")
    assert prsm_table.num_rows == 2
    assert td_table.num_rows == 2
    assert len({row["proteoform_composition_id"] for row in prsm_table.to_pylist()}) == 2
    assert {row["modification_signature"] for row in prsm_table.to_pylist()} == {"+15.9949", "+42.0106"}


@pytest.mark.parametrize(("retention_time", "expected_rt"), [(-1, None), (24.5, 24.5)])
def test_toppic_unset_values_are_null(retention_time, expected_rt):
    """Feature, RT, cluster and confidence sentinels represent missing data."""
    xml = (
        PROTEOFORM_XML.replace(
            "<fraction_feature_time_apex>319.9100000000</fraction_feature_time_apex>",
            f"<frac_feature_apex_time>-1</frac_feature_apex_time><rt>{retention_time}</rt>",
        )
        .replace("1.0000000000e-03", "-1")
        .replace("2.0000000000e-03", "-1")
    )
    element = fromstring(xml).find("prsm")
    for tag in ("sample_feature_id", "sample_feature_inte", "proteoform/proteo_cluster_id"):
        element.find(tag).text = "-1"
    element.extend(fromstring("<extra><protein_fdr>-1</protein_fdr><frac_feature_score>-1</frac_feature_score></extra>"))
    row = parse_prsm(element)
    assert (row.qvalue, row.proteoform_qvalue, row.protein_qvalue) == (None, None, None)
    assert (row.sample_feature_id, row.intensity, row.proteoform.proteo_cluster_id) == (None, None, None)
    assert row.rt == expected_rt
    assert "frac_feature_score" not in {score["score_name"] for score in row.additional_scores}


@pytest.mark.parametrize("missing_q", ["", "-1"])
@pytest.mark.parametrize("level", ["fdr", "proteoform_fdr"])
def test_qvalue_cutoff_excludes_unset_values(tmp_path, missing_q, level):
    """Apply the cutoff at the confidence level of each input report."""
    report = PRSM_XML.replace(f"{level}>1.0000000000e-02</{level}>", f"{level}>{missing_q}</{level}>")
    prsm = _write(tmp_path, "prsm.xml", report)
    reference = None
    if level == "proteoform_fdr":
        first, _, third = report.split("<prsm>")[1:]
        reference = _write(tmp_path, "proteoform.xml", f"<prsm_list><prsm>{first}<prsm>{third}")
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", proteoform_path=reference, max_qvalue=0.01)
    assert pq.read_table(out / "run.prsm.parquet").column("prsm_id").to_pylist() == [1, 2]
    assert pq.read_table(out / "run.proteoform_composition.parquet").num_rows == 1


@pytest.mark.parametrize("reference_supplied", [False, True])
def test_prsms_follow_their_cluster_representative(tmp_path, reference_supplied):
    """The representative determines the link while each spectrum keeps its own shift."""
    xml = _prsm_xml(
        [("M.PKR(K)[+15.9949]AE.", 1, 6, "NME", [(3, 4, mass, "No PTM", -1)]) for mass in (15.9949, 15.9951)]
    ).replace("<proteo_cluster_id>-1</proteo_cluster_id>", "<proteo_cluster_id>33</proteo_cluster_id>")
    elements = fromstring(xml)
    for element, score in zip(elements, ("0.01", "1e-6")):
        element.append(fromstring(f"<extreme_value><e_value>{score}</e_value></extreme_value>"))
    prsm = _write(tmp_path, "prsm.xml", tostring(elements, encoding="unicode"))
    first = tostring(elements[0], encoding="unicode")
    reference = _write(tmp_path, "proteoform.xml", f"<prsm_list>{first}</prsm_list>") if reference_supplied else None
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", proteoform_path=reference)
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    (td,) = pq.read_table(out / "run.proteoform_composition.parquet").to_pylist()
    assert [row["modification_signature"] for row in rows] == ["+15.9949", "+15.9951"]
    assert [row["peptidoform"] for row in rows] == ["PKRK[+15.9949]AE", "PKRK[+15.9951]AE"]
    assert {row["proteoform_composition_id"] for row in rows} == {td["proteoform_composition_id"]}
    assert td["modification_signature"] == ("+15.9949" if reference_supplied else "+15.9951")
    assert td["psm_count"] == 2


def test_unclustered_prsm_matches_reference_by_composition(tmp_path):
    """Use the composition only when a PrSM omits its cluster ID."""
    first, second = PRSM_XML.split("<prsm>")[1:3]
    first = first.replace("<proteo_cluster_id>33</proteo_cluster_id>", "")
    second = second.replace("<proteo_cluster_id>33</proteo_cluster_id>", "<proteo_cluster_id>34</proteo_cluster_id>")
    prsm = _write(tmp_path, "prsm.xml", f"<prsm_list><prsm>{first}<prsm>{second}</prsm_list>")
    reference = _write(tmp_path, "proteoform.xml", PROTEOFORM_XML)
    ToppicConverter().convert(prsm, tmp_path, "run", proteoform_path=reference)
    (row,) = pq.read_table(tmp_path / "run.prsm.parquet").to_pylist()
    (td,) = pq.read_table(tmp_path / "run.proteoform_composition.parquet").to_pylist()
    assert row["prsm_id"] == 1
    assert row["proteo_cluster_id"] is None
    assert row["proteoform_composition_id"] == td["proteoform_composition_id"]


@pytest.mark.parametrize("dropped", [("sample_feature_id", "sample_feature_inte"), ("sample_feature_inte",)])
def test_identification_only_xml_has_no_intensity(tmp_path, dropped):
    """Without a feature intensity a proteoform is unquantified: null, not a measured zero."""
    report = PRSM_XML
    for tag in dropped:
        report = re.sub(rf"<{tag}>[^<]*</{tag}>", "", report)
    ToppicConverter().convert(_write(tmp_path, "prsm.xml", report), tmp_path, "run")
    assert set(pq.read_table(tmp_path / "run.proteoform_composition.parquet").column("intensity").to_pylist()) == {None}
    assert set(pq.read_table(tmp_path / "run.prsm.parquet").column("intensity").to_pylist()) == {None}


def test_clusters_with_the_same_composition_merge_quantification(tmp_path):
    """Two producer clusters of one run can share one QPX composition and contribute both totals."""
    first, second = PRSM_XML.split("<prsm>")[1:3]
    first = first.replace("</proteoform>", "<proteo_inte>60</proteo_inte></proteoform>")
    second = second.replace("<proteo_cluster_id>33", "<proteo_cluster_id>34")
    second = second.replace("</proteoform>", "<proteo_inte>40</proteo_inte></proteoform>")
    xml = _write(tmp_path, "reference.xml", f"<prsm_list><prsm>{first}<prsm>{second}</prsm_list>")
    ToppicConverter().convert(xml, tmp_path, "run", proteoform_path=xml)
    (td,) = pq.read_table(tmp_path / "run.proteoform_composition.parquet").to_pylist()
    rows = pq.read_table(tmp_path / "run.prsm.parquet").to_pylist()
    assert {row["proteo_cluster_id"] for row in rows} == {33, 34}
    assert {row["proteoform_composition_id"] for row in rows} == {td["proteoform_composition_id"]}
    assert td["grouped_runs"] == ["run01"]
    assert td["psm_count"] == 2
    assert td["intensity"] == 100


def test_compositions_of_disjoint_runs_are_separate_units(tmp_path):
    """grouped_runs is identity, so the same composition in two runs is one row per unit."""
    first, second = PRSM_XML.split("<prsm>")[1:3]
    second = second.replace("<proteo_cluster_id>33", "<proteo_cluster_id>34").replace("run01_ms2", "run02_ms2")
    xml = _write(tmp_path, "reference.xml", f"<prsm_list><prsm>{first}<prsm>{second}</prsm_list>")
    ToppicConverter().convert(xml, tmp_path, "run", proteoform_path=xml)
    td = pq.read_table(tmp_path / "run.proteoform_composition.parquet").to_pylist()
    assert sorted(row["grouped_runs"] for row in td) == [["run01"], ["run02"]]
    assert len({row["proteoform_composition_id"] for row in td}) == 2
    rows = pq.read_table(tmp_path / "run.prsm.parquet").to_pylist()
    assert len({row["proteoform_composition_id"] for row in rows}) == 2


def test_one_cluster_across_two_runs_links_each_prsm_to_its_unit(tmp_path):
    """A cluster id that repeats in two runs is two units; every PrSM reference resolves."""
    import qpx

    first, second = PRSM_XML.split("<prsm>")[1:3]
    second = second.replace("run01_ms2", "run02_ms2")
    xml = _write(tmp_path, "reference.xml", f"<prsm_list><prsm>{first}<prsm>{second}</prsm_list>")
    out = tmp_path / "out"
    ToppicConverter().convert(xml, out, "run", proteoform_path=xml)

    td = pq.read_table(out / "run.proteoform_composition.parquet").to_pylist()
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    assert sorted(row["grouped_runs"] for row in td) == [["run01"], ["run02"]]
    by_unit = {row["grouped_runs"][0]: row["proteoform_composition_id"] for row in td}
    assert {row["run_file_name"]: row["proteoform_composition_id"] for row in rows} == by_unit

    ds = qpx.open_dataset(str(out))
    try:
        results = ds.validate(["prsm", "proteoform_composition"], strict=True)
    finally:
        ds.close()
    assert not results["prsm"].issues
    assert not results["proteoform_composition"].issues


def test_localization_ptm_supplies_the_modification():
    """A PTM can be named by the localization annotation."""
    xml = _prsm_xml([("M.PKR(K)[Phospho]AE.", 1, 6, "NME", [(3, 4, 79.9663, "No PTM", -1)])])
    xml = xml.replace(
        "</mod>",
        "</mod><localization_annotation><ptm><abbreviation>Phospho</abbreviation><unimod>21</unimod></ptm></localization_annotation>",
    )
    entry = parse_prsm(fromstring(xml).find("prsm")).proteoform
    assert entry.signature == "UNIMOD:21"
    assert entry.peptidoform == "PKRK[UNIMOD:21]AE"
    assert entry.mass_shifts[0]["alterations"][0]["modification_accession"] == "UNIMOD:21"


@pytest.mark.parametrize("reported_mass", [None, 755.0])
def test_truncated_proteoform_reads_n_terminal_modification(tmp_path, reported_mass):
    """The truncation modification changes composition, ProForma and theoretical mass."""
    xml = _prsm_xml([("M.PKRKAE.", 2, 7, "NONE", []), ("M.[Acetyl]-PKRKAE.", 2, 7, "NONE", [])])
    trunc_mod = """<trunc_n_term_mod><mod><mod_residue><amino_acid><name>Proline</name></amino_acid>
    <ptm><abbreviation>Acetyl</abbreviation><unimod>1</unimod></ptm></mod_residue></mod></trunc_n_term_mod>"""
    if reported_mass is not None:
        trunc_mod += f"<proteoform_mass>{reported_mass}</proteoform_mass>"
    xml = xml.replace("M.[Acetyl]-PKRKAE.</proteo_match_seq>", f"M.[Acetyl]-PKRKAE.</proteo_match_seq>{trunc_mod}")
    ToppicConverter().convert(_write(tmp_path, "prsm.xml", xml), tmp_path, "run")
    bare, acetyl = pq.read_table(tmp_path / "run.prsm.parquet").to_pylist()
    assert bare["proteoform_composition_id"] != acetyl["proteoform_composition_id"]
    assert acetyl["peptidoform"] == "[UNIMOD:1]-PKRKAE"
    assert acetyl["modification_signature"] == "N:UNIMOD:1"
    assert acetyl["modifications"] == [{"name": "Acetyl", "accession": "UNIMOD:1", "positions": []}]
    expected = reported_mass if reported_mass is not None else bare["proteoform_mass"] + 42.010565
    assert acetyl["proteoform_mass"] == pytest.approx(expected)


def test_run_override_allows_prsms_without_file_name(tmp_path):
    """The same explicit name applies when both source reports omit their file name."""
    text = PROTEOFORM_XML.replace("<file_name>G:/data/run01_ms2.msalign</file_name>", "")
    xml = _write(tmp_path, "prsm.xml", text)
    ToppicConverter().convert(xml, tmp_path, "run", run_file_name="override", proteoform_path=xml)
    assert pq.read_table(tmp_path / "run.prsm.parquet").column("run_file_name").to_pylist() == ["override"]
    assert pq.read_table(tmp_path / "run.proteoform_composition.parquet").column("grouped_runs").to_pylist() == [["override"]]


@pytest.mark.parametrize("scan_text", ["42 43", "42"])
def test_combined_spectra_use_first_scan_without_mzml_peaks(tmp_path, scan_text):
    """A raw scan cannot supply the peaks of a combined spectrum."""
    first = f"<spectrum_scan>{scan_text}</spectrum_scan>\n  <spectrum_number>2</spectrum_number>"
    xml = PRSM_XML.replace("<spectrum_scan>42</spectrum_scan>\n  <spectrum_number>1</spectrum_number>", first)
    _write_mzml(tmp_path / "run01.mzML")
    ToppicConverter().convert(_write(tmp_path, "prsm.xml", xml), tmp_path, "run", mzml_dir=tmp_path)
    combined, single, _ = pq.read_table(tmp_path / "run.prsm.parquet").to_pylist()
    assert combined["scan"] == [42]
    assert combined["spectrum_number"] == 2
    assert combined["mz_array"] is None and combined["intensity_array"] is None
    assert single["mz_array"] and single["intensity_array"]


def test_cli_rejects_an_insufficient_memory_limit_before_writing(tmp_path):
    """The estimate rejects an undersized budget before opening any writer."""
    prsm = _write(tmp_path, "prsm.xml", PRSM_XML)
    out = tmp_path / "out"
    importlib.import_module("pandas")
    baseline = MemoryLimit(10**12, "1TB").baseline
    low_memory = f"{baseline + 64_000_000}B"
    result = CliRunner().invoke(
        qpx_main,
        [
            "convert",
            "toppic",
            "--prsm-path",
            str(prsm),
            "--output-folder",
            str(out),
            "--max-memory",
            low_memory,
            "--max-cpus",
            "2",
        ],
    )
    assert result.exit_code == 1, result.output
    assert "this input needs about" in result.output and "MB" in result.output, result.output
    assert not out.exists()


@pytest.mark.parametrize("reported", [-1, 0, 123])
def test_reference_proteoform_intensity_takes_priority(tmp_path, reported):
    """Use a reported total, including zero, and sum features when it is unset."""
    prsm = _write(tmp_path, "prsm.xml", PRSM_XML)
    xml = PROTEOFORM_XML.replace("</proteoform>", f"<proteo_inte>{reported}</proteo_inte></proteoform>")
    reference = _write(tmp_path, "reference.xml", xml)
    ToppicConverter().convert(prsm, tmp_path, "run", proteoform_path=reference)
    expected = reported if reported >= 0 else 7665410533.87
    assert pq.read_table(tmp_path / "run.proteoform_composition.parquet").column("intensity").to_pylist() == pytest.approx(
        [expected]
    )


def test_run_view_includes_reference_proteoforms_without_passing_prsms(tmp_path):
    """A surviving reference proteoform can name a run with no PrSM below the cutoff."""
    first, _, third = PRSM_XML.split("<prsm>")[1:]
    third = third.replace("run01_ms2", "run02_ms2").replace("<proteoform_fdr>1.0000000000e-02", "<proteoform_fdr>0.001")
    prsm = _write(tmp_path, "prsm.xml", PRSM_XML)
    reference = _write(tmp_path, "reference.xml", f"<prsm_list><prsm>{first}<prsm>{third}")
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", proteoform_path=reference, max_qvalue=0.002)
    assert pq.read_table(out / "run.prsm.parquet").column("prsm_id").to_pylist() == [1]
    assert pq.read_table(out / "run.proteoform_composition.parquet").column("grouped_runs").to_pylist() == [["run01"], ["run02"]]
    assert pq.read_table(out / "run.run.parquet").column("run_file_name").to_pylist() == ["run01", "run02"]
    result = CliRunner().invoke(qpx_main, ["validate", "--dataset", str(out), "--conformance"])
    assert result.exit_code == 0, result.output
