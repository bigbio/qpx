"""Top-down mzIdentML conversion tests: SII/Peptide/PeptideEvidence to prsm and td_proteoform."""

from __future__ import annotations

import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.converters.mzidentml.topdown import MzIdentMLTopDownConverter

_NS = "http://psidev.info/psi/pi/mzIdentML/1.3"

# A top-down mzIdentML 1.3 file: the initiator Met is excised (start=2, pre=M),
# a dimethyl sits on residue 4 of the proteoform, and one spectrum measures it.
MZID = f"""<?xml version="1.0" encoding="UTF-8"?>
<MzIdentML xmlns="{_NS}" version="1.3.0">
  <SequenceCollection>
    <DBSequence id="DB1" accession="sp|P02313|HMGN2_BOVIN" length="90" searchDatabase_ref="SDB1"/>
    <Peptide id="PEP1">
      <PeptideSequence>PKRKAE</PeptideSequence>
      <Modification location="4" monoisotopicMassDelta="28.0313">
        <cvParam cvRef="UNIMOD" accession="UNIMOD:36" name="Dimethyl"/>
      </Modification>
    </Peptide>
    <PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1" start="2" end="7" pre="M" post="K" isDecoy="false"/>
  </SequenceCollection>
  <DataCollection>
    <Inputs>
      <SpectraData id="SD1" location="file:///data/run01.mzML" name="run01">
        <FileFormat>
          <cvParam cvRef="MS" accession="MS:1000584" name="mzML format"/>
        </FileFormat>
        <SpectrumIDFormat>
          <cvParam cvRef="MS" accession="MS:1000768" name="Thermo nativeID format"/>
        </SpectrumIDFormat>
      </SpectraData>
    </Inputs>
    <AnalysisData>
      <SpectrumIdentificationList id="SIL1">
        <SpectrumIdentificationResult id="SIR1" spectrumID="scan=42" spectraData_ref="SD1">
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="5.0" unitName="minute"/>
          <SpectrumIdentificationItem id="SII1" chargeState="5" experimentalMassToCharge="1201.0"
              calculatedMassToCharge="1200.99" rank="1" passThreshold="true" peptide_ref="PEP1">
            <PeptideEvidenceRef peptideEvidence_ref="PE1"/>
          </SpectrumIdentificationItem>
        </SpectrumIdentificationResult>
        <SpectrumIdentificationResult id="SIR2" spectrumID="scan=43" spectraData_ref="SD1">
          <SpectrumIdentificationItem id="SII2" chargeState="5" experimentalMassToCharge="1201.0"
              calculatedMassToCharge="1200.99" rank="1" passThreshold="true" peptide_ref="PEP1">
            <PeptideEvidenceRef peptideEvidence_ref="PE1"/>
          </SpectrumIdentificationItem>
        </SpectrumIdentificationResult>
      </SpectrumIdentificationList>
    </AnalysisData>
  </DataCollection>
</MzIdentML>
"""

# An N-terminal acetylation on the excised-Met proteoform, and one modification
# the producer did not localise (no location, only the residue types).
MZID_ACETYL_UNLOCATED = f"""<?xml version="1.0" encoding="UTF-8"?>
<MzIdentML xmlns="{_NS}" version="1.3.0">
  <SequenceCollection>
    <DBSequence id="DB1" accession="P02313" length="90"/>
    <Peptide id="PEP1">
      <PeptideSequence>PKRKAE</PeptideSequence>
      <Modification location="0" monoisotopicMassDelta="42.010565">
        <cvParam cvRef="UNIMOD" accession="UNIMOD:1" name="Acetyl"/>
      </Modification>
      <Modification residues="STY" monoisotopicMassDelta="79.966331">
        <cvParam cvRef="UNIMOD" accession="UNIMOD:21" name="Phospho"/>
      </Modification>
    </Peptide>
    <PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1" start="2" end="7" pre="M" post="K"/>
  </SequenceCollection>
  <DataCollection>
    <Inputs>
      <SpectraData id="SD1" location="file:///data/run01.mzML" name="run01">
        <FileFormat><cvParam cvRef="MS" accession="MS:1000584" name="mzML format"/></FileFormat>
        <SpectrumIDFormat><cvParam cvRef="MS" accession="MS:1000768" name="Thermo nativeID format"/></SpectrumIDFormat>
      </SpectraData>
    </Inputs>
    <AnalysisData>
      <SpectrumIdentificationList id="SIL1">
        <SpectrumIdentificationResult id="SIR1" spectrumID="scan=42" spectraData_ref="SD1">
          <SpectrumIdentificationItem id="SII1" chargeState="5" experimentalMassToCharge="1201.0"
              rank="1" passThreshold="true" peptide_ref="PEP1">
            <PeptideEvidenceRef peptideEvidence_ref="PE1"/>
          </SpectrumIdentificationItem>
        </SpectrumIdentificationResult>
      </SpectrumIdentificationList>
    </AnalysisData>
  </DataCollection>
</MzIdentML>
"""

# A bottom-up file: a short peptide of a long protein.
MZID_BOTTOM_UP = MZID.replace('start="2" end="7" pre="M" post="K"', 'start="40" end="45" pre="A" post="G"')

# An intact proteoform: the peptide is the whole protein but for the excised Met.
_LONG = "MPKRKAEGDAEGDKAKVKDEPQRRSARLSAKPAPPKPEPKPKKAPAKKGEKVPKGKKGKADAGKDGNNPAENGDAKTDQAQKAEGAGDAK"
MZID_LONG = f"""<?xml version="1.0" encoding="UTF-8"?>
<MzIdentML xmlns="{_NS}" version="1.3.0">
  <SequenceCollection>
    <DBSequence id="DB1" accession="P02313" length="{len(_LONG)}"/>
    <Peptide id="PEP1"><PeptideSequence>{_LONG[1:]}</PeptideSequence></Peptide>
    <PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1"
        start="2" end="{len(_LONG)}" pre="M" post="K"/>
  </SequenceCollection>
  <DataCollection>
    <Inputs>
      <SpectraData id="SD1" location="file:///data/run01.mzML" name="run01">
        <FileFormat><cvParam cvRef="MS" accession="MS:1000584" name="mzML format"/></FileFormat>
        <SpectrumIDFormat><cvParam cvRef="MS" accession="MS:1000768" name="Thermo nativeID format"/></SpectrumIDFormat>
      </SpectraData>
    </Inputs>
    <AnalysisData>
      <SpectrumIdentificationList id="SIL1">
        <SpectrumIdentificationResult id="SIR1" spectrumID="scan=42" spectraData_ref="SD1">
          <SpectrumIdentificationItem id="SII1" chargeState="10" experimentalMassToCharge="950.5"
              rank="1" passThreshold="true" peptide_ref="PEP1">
            <PeptideEvidenceRef peptideEvidence_ref="PE1"/>
          </SpectrumIdentificationItem>
        </SpectrumIdentificationResult>
      </SpectrumIdentificationList>
    </AnalysisData>
  </DataCollection>
</MzIdentML>
"""


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _write_mzml(path, scans=(42, 43), peaks=((100.5, 10.0), (200.25, 20.0))):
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


def _convert(tmp_path, text, **kwargs):
    path = _write(tmp_path, "topdown.mzid", text)
    out = tmp_path / "out"
    MzIdentMLTopDownConverter().convert(path, out, "run", **kwargs)
    return out


def test_prsm_and_proteoform_views(tmp_path):
    """Two spectra of one proteoform become two PrSMs and one proteoform."""
    out = _convert(tmp_path, MZID)
    prsm = pq.read_table(out / "run.prsm.parquet")
    td = pq.read_table(out / "run.td_proteoform.parquet")
    assert prsm.num_rows == 2
    assert td.num_rows == 1

    row = prsm.to_pylist()[0]
    assert row["sequence"] == "PKRKAE"
    # The acetyl is not here; the dimethyl is, as a composition.
    assert row["modifications"] == [{"name": "Dimethyl", "accession": "UNIMOD:36", "positions": []}]
    assert row["peptidoform"] == "PKRK[UNIMOD:36]AE"
    assert row["mass_shifts"][0]["left_bp_pos"] == 4
    assert row["mass_shifts"][0]["right_bp_pos"] == 4
    assert row["mass_shifts"][0]["shift"] == pytest.approx(28.0313)

    # m/z, charge and the masses derived from them.
    assert row["charge"] == 5
    assert row["observed_mz"] == pytest.approx(1201.0)
    assert row["calculated_mz"] == pytest.approx(1200.99)
    assert row["precursor_mass"] == pytest.approx((1201.0 - 1.007276) * 5)
    assert row["proteoform_mass"] == pytest.approx((1200.99 - 1.007276) * 5)
    assert row["mass_error_ppm"] == pytest.approx(1e6 * (1201.0 - 1200.99) / 1200.99)
    assert row["pass_threshold"] is True

    # Protein, termini, run and spectrum.
    assert row["protein_accessions"] == ["P02313"]
    assert (row["protein_start"], row["protein_end"]) == (2, 7)
    assert (row["prev_amino_acid"], row["next_amino_acid"]) == ("M", "K")
    assert row["n_terminal_form"] == "NME"
    assert row["run_file_name"] == "run01"
    assert row["scan"] == [42]
    assert row["rt"] == pytest.approx(300.0)

    # Both spectra share the proteoform.
    assert len({entry["proteoform_id"] for entry in prsm.to_pylist()}) == 1
    proteoform = td.to_pylist()[0]
    assert proteoform["psm_count"] == 2
    assert proteoform["grouped_runs"] == ["run01"]
    assert proteoform["protein_accession"] == "P02313"


def test_unlocated_modification_is_a_composition_not_a_position(tmp_path):
    """A modification without ``location`` is kept in the composition and the cv_params, never placed."""
    out = _convert(tmp_path, MZID_ACETYL_UNLOCATED)
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]

    # N-terminal acetylation on an excised-Met proteoform is the N-terminal form.
    assert row["n_terminal_form"] == "NME_ACETYLATION"
    # The phospho has no position: it is an unknown-position prefix, not dropped.
    assert row["peptidoform"] == "[UNIMOD:21]?[UNIMOD:1]-PKRKAE"
    # The phospho has no position: composition only, and named in cv_params.
    assert row["modifications"] == [{"name": "Phospho", "accession": "UNIMOD:21", "positions": []}]
    assert row["mass_shifts"] is None
    assert {"cv_name": "mzid_unlocated_modification", "cv_value": "UNIMOD:21"} in row["cv_params"]
    # The N-terminal acetyl is the form, not a modification of the composition.
    assert all(entry["accession"] != "UNIMOD:1" for entry in row["modifications"])


def test_rank1_only(tmp_path):
    """``rank1_only`` keeps one SII per spectrum."""
    out = _convert(tmp_path, MZID, rank1_only=True)
    assert pq.read_table(out / "run.prsm.parquet").num_rows == 2  # both are rank 1


def test_looks_top_down(tmp_path):
    """The heuristic separates a top-down file from a bottom-up one."""
    from qpx.converters.mzidentml.document import MzidDocument, stream_results
    from qpx.converters.mzidentml.topdown import looks_top_down

    def check(text):
        document = MzidDocument()
        for _ in stream_results(_write(tmp_path, "x.mzid", text), document):
            return looks_top_down(document)
        return False

    assert check(MZID_LONG) is True
    assert check(MZID_BOTTOM_UP) is False


def test_cli_top_down(tmp_path):
    """``qpxc convert mzidentml --top-down`` writes the top-down views and the metadata."""
    from qpx.cli.main import qpx_main

    path = _write(tmp_path, "topdown.mzid", MZID)
    out = tmp_path / "out"
    result = CliRunner().invoke(
        qpx_main,
        ["convert", "mzidentml", "--mzid-path", str(path), "--top-down", "--output-folder", str(out), "--output-prefix", "run"],
    )
    assert result.exit_code == 0, result.output
    assert (out / "run.prsm.parquet").is_file()
    assert (out / "run.td_proteoform.parquet").is_file()
    assert (out / "run.dataset.parquet").is_file()
    assert not (out / "run.psm.parquet").exists()


def test_include_spectra_attaches_peaks(tmp_path):
    """``--include-spectra`` reads the mzML of each SpectraData location and attaches its peaks."""
    mzml = tmp_path / "mzml"
    mzml.mkdir()
    _write_mzml(mzml / "run01.mzML")
    path = _write(tmp_path, "topdown.mzid", MZID)
    out = tmp_path / "out"
    MzIdentMLTopDownConverter().convert(path, out, "run", include_spectra=True, mzml_dir=mzml)

    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    # The fixture's SpectraData location is file:///data/run01.mzML, which does not
    # exist here; --mzml-dir supplies the readable run01.mzML.
    assert rows[0]["mz_array"] == pytest.approx([100.5, 200.25])
    assert rows[0]["intensity_array"] == pytest.approx([10.0, 20.0])
    metadata = pq.ParquetFile(out / "run.prsm.parquet").metadata.metadata
    assert metadata[b"spectrum_content"] == b"all_peaks"


def test_include_spectra_matches_the_complete_native_id(tmp_path):
    """Two spectra share scan=475 in different frames; each PrSM gets the peaks of its own frame."""
    import pyopenms as oms

    mzml = tmp_path / "mzml"
    mzml.mkdir()
    experiment = oms.MSExperiment()
    for frame, mz in ((120, 100.5), (121, 300.75)):
        spectrum = oms.MSSpectrum()
        spectrum.setNativeID(f"frame={frame} scan=475")
        spectrum.setMSLevel(2)
        spectrum.set_peaks(([mz], [10.0]))
        experiment.addSpectrum(spectrum)
    oms.MzMLFile().store(str(mzml / "run01.mzML"), experiment)
    text = MZID.replace('spectrumID="scan=42"', 'spectrumID="frame=120 scan=475"').replace(
        'spectrumID="scan=43"', 'spectrumID="frame=121 scan=475"'
    )
    out = _convert(tmp_path, text, include_spectra=True, mzml_dir=mzml)

    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    assert {tuple(row["scan"]): row["mz_array"] for row in rows} == {(120, 475): [100.5], (121, 475): [300.75]}
    assert pq.ParquetFile(out / "run.prsm.parquet").metadata.metadata[b"scan_format"] == b"nativeId"


def test_two_sii_of_one_spectrum_get_distinct_prsm_ids(tmp_path):
    """Two charge hypotheses of one peptide in one spectrum are two PrSMs, not a duplicate key."""
    second = (
        '<SpectrumIdentificationItem id="SII1b" chargeState="6" experimentalMassToCharge="1000.8" '
        'calculatedMassToCharge="1000.79" rank="1" passThreshold="true" peptide_ref="PEP1">'
        '<PeptideEvidenceRef peptideEvidence_ref="PE1"/>'
        "</SpectrumIdentificationItem>"
    )
    text = MZID.replace("</SpectrumIdentificationItem>", "</SpectrumIdentificationItem>" + chr(10) + "          " + second, 1)
    out = _convert(tmp_path, text)
    rows = [row for row in pq.read_table(out / "run.prsm.parquet").to_pylist() if row["scan"] == [42]]
    assert len(rows) == 2
    assert len({row["prsm_id"] for row in rows}) == 2


def test_terminus_sentinels_become_null(tmp_path):
    """mzIdentML ``-`` (terminus) and ``?`` (unknown) are not residues."""
    text = MZID.replace('pre="M" post="K"', 'pre="-" post="?"')
    out = _convert(tmp_path, text)
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]
    assert row["prev_amino_acid"] is None
    assert row["next_amino_acid"] is None


def test_every_peptide_evidence_is_kept(tmp_path):
    """All PeptideEvidence accessions are listed; the scalar protein is deterministic."""
    text = (
        MZID.replace(
            '<DBSequence id="DB1" accession="sp|P02313|HMGN2_BOVIN" length="90" searchDatabase_ref="SDB1"/>',
            '<DBSequence id="DB1" accession="sp|P02313|HMGN2_BOVIN" length="90" searchDatabase_ref="SDB1"/>\n'
            '    <DBSequence id="DB2" accession="P99999" length="90" searchDatabase_ref="SDB1"/>',
        )
        .replace(
            '<PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1" start="2" end="7" pre="M" post="K" isDecoy="false"/>',
            '<PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1" start="2" end="7" pre="M" post="K" isDecoy="false"/>\n'
            '    <PeptideEvidence id="PE2" peptide_ref="PEP1" dBSequence_ref="DB2" start="2" end="7" pre="M" post="K" isDecoy="false"/>',
        )
        .replace(
            '<PeptideEvidenceRef peptideEvidence_ref="PE1"/>',
            '<PeptideEvidenceRef peptideEvidence_ref="PE1"/><PeptideEvidenceRef peptideEvidence_ref="PE2"/>',
            1,
        )
    )
    out = _convert(tmp_path, text)
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    row = next(entry for entry in rows if entry["scan"] == [42])
    assert row["protein_accessions"] == ["P02313", "P99999"]
    td = pq.read_table(out / "run.td_proteoform.parquet")
    assert td.num_rows == 1  # both spectra map to the same proteoform
    assert td.column("protein_accession").to_pylist() == ["P02313"]
