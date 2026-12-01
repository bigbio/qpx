"""TopPIC converter tests: PrSM and proteoform XML to the top-down views."""

from __future__ import annotations

import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.converters.toppic.converter import ToppicConverter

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
PROTEOFORM_XML = PRSM_XML.split("<prsm>")[0] + "<prsm>" + PRSM_XML.split("<prsm>", 2)[1] + "</prsm_list>\n"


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
    td_table = pq.read_table(out / "run.td_proteoform.parquet")
    assert prsm_table.num_rows == 3
    assert td_table.num_rows == 2

    # The two spectra of one proteoform share its id, whatever range each localises.
    by_scan = {row["scan"][0]: row for row in prsm_table.to_pylist()}
    assert by_scan[42]["proteoform_id"] == by_scan[43]["proteoform_id"]
    assert by_scan[42]["proteoform_id"] != by_scan[44]["proteoform_id"]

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
    td = {row["proteoform_id"]: row for row in td_table.to_pylist()}
    merged = td[by_scan[42]["proteoform_id"]]
    assert merged["psm_count"] == 2
    assert merged["intensity"] == pytest.approx(7665410533.87, rel=1e-6)
    assert merged["grouped_runs"] == ["run01"]


def test_proteoform_file_restricts_the_prsm_view(tmp_path):
    """The proteoform file is the cutoff result: PrSMs of other proteoforms are left out."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    proteoform = _write(tmp_path, "run_proteoform.xml", PROTEOFORM_XML)
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", proteoform_path=proteoform)

    assert pq.read_table(out / "run.prsm.parquet").num_rows == 2
    td = pq.read_table(out / "run.td_proteoform.parquet")
    assert td.num_rows == 1
    assert td.column("psm_count").to_pylist() == [2]


def test_max_qvalue_filters_prsms(tmp_path):
    """A PrSM above the q-value cutoff is dropped, and its proteoform with it."""
    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    out = tmp_path / "out"
    ToppicConverter().convert(prsm, out, "run", max_qvalue=0.002)

    prsm_table = pq.read_table(out / "run.prsm.parquet")
    assert sorted(row["prsm_id"] for row in prsm_table.to_pylist()) == [1]
    td = pq.read_table(out / "run.td_proteoform.parquet")
    assert td.num_rows == 1  # the second proteoform has no PrSM left


def test_cli_converts(tmp_path):
    """``qpxc convert toppic`` writes both views and the dataset metadata."""
    from qpx.cli.main import qpx_main

    prsm = _write(tmp_path, "run_prsm.xml", PRSM_XML)
    out = tmp_path / "out"
    result = CliRunner().invoke(
        qpx_main,
        ["convert", "toppic", "--prsm-path", str(prsm), "--output-folder", str(out), "--output-prefix", "run"],
    )
    assert result.exit_code == 0, result.output
    assert (out / "run.prsm.parquet").is_file()
    assert (out / "run.td_proteoform.parquet").is_file()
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
    <proteo_cluster_id>1</proteo_cluster_id><prot_id>6</prot_id>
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
    td_table = pq.read_table(out / "run.td_proteoform.parquet")
    assert prsm_table.num_rows == 2
    assert td_table.num_rows == 2
    assert len({row["proteoform_id"] for row in prsm_table.to_pylist()}) == 2
    assert {row["modification_signature"] for row in prsm_table.to_pylist()} == {"+15.9949", "+42.0106"}
