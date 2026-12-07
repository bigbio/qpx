"""Top-down mzIdentML conversion tests: SII/Peptide/PeptideEvidence to prsm and proteoform_composition."""

from __future__ import annotations

import sys

import pyarrow as pa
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
          <SpectrumIdentificationItem id="SII1" chargeState="5" experimentalMassToCharge="152.1005"
              calculatedMassToCharge="152.1003" rank="1" passThreshold="true" peptide_ref="PEP1">
            <PeptideEvidenceRef peptideEvidence_ref="PE1"/>
          </SpectrumIdentificationItem>
        </SpectrumIdentificationResult>
        <SpectrumIdentificationResult id="SIR2" spectrumID="scan=43" spectraData_ref="SD1">
          <SpectrumIdentificationItem id="SII2" chargeState="5" experimentalMassToCharge="152.1005"
              calculatedMassToCharge="152.1003" rank="1" passThreshold="true" peptide_ref="PEP1">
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
    tmp_path.mkdir(parents=True, exist_ok=True)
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


def test_a_peptide_evidence_without_termini_leaves_the_composition_null(tmp_path):
    """Unknown termini make the PrSM unlinked rather than a made-up span."""
    text = MZID.replace('start="2" end="7" ', "")
    out = _convert(tmp_path, text)
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    assert {row["termini_determined"] for row in rows} == {False}
    assert {row["protein_start"] for row in rows} == {None}
    assert {row["proteoform_composition_id"] for row in rows} == {None}
    assert not (out / "run.proteoform_composition.parquet").exists()


def test_prsm_and_proteoform_views(tmp_path):
    """Two spectra of one proteoform become two PrSMs and one proteoform."""
    out = _convert(tmp_path, MZID)
    prsm = pq.read_table(out / "run.prsm.parquet")
    td = pq.read_table(out / "run.proteoform_composition.parquet")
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
    assert row["observed_mz"] == pytest.approx(152.1005)
    assert row["calculated_mz"] == pytest.approx(152.1003)
    assert row["precursor_mass"] == pytest.approx((152.1005 - 1.007276) * 5)
    assert row["proteoform_mass"] == pytest.approx((152.1003 - 1.007276) * 5)
    # The specification defines the error from the adjusted precursor mass, which mzIdentML does not state.
    assert row["mass_error_ppm"] is None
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
    assert len({entry["proteoform_composition_id"] for entry in prsm.to_pylist()}) == 1
    proteoform = td.to_pylist()[0]
    assert proteoform["psm_count"] == 2
    assert proteoform["grouped_runs"] == ["run01"]
    assert proteoform["protein_accession"] == "P02313"
    assert proteoform["proteoform_mass"] == pytest.approx((152.1003 - 1.007276) * 5)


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
    assert (out / "run.proteoform_composition.parquet").is_file()
    assert (out / "run.dataset.parquet").is_file()
    assert not (out / "run.psm.parquet").exists()


@pytest.mark.skipif(sys.platform != "linux", reason="glibc malloc arenas")
def test_cli_top_down_under_a_memory_limit_keeps_malloc_to_two_arenas(tmp_path, monkeypatch):
    """Top-down has no peak estimate to check --max-memory against, so it keeps to two arenas from the start."""
    from types import SimpleNamespace

    from qpx.cli.main import qpx_main
    from qpx.core import memory

    calls = []
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(memory.ctypes, "CDLL", lambda _name: SimpleNamespace(mallopt=lambda *option: calls.append(option)))
    path = _write(tmp_path, "topdown.mzid", MZID)
    result = CliRunner().invoke(
        qpx_main,
        ["convert", "mzidentml", "--mzid-path", str(path), "--top-down", "--output-folder", str(tmp_path / "out")]
        + ["--max-memory", "64GB"],
    )
    assert result.exit_code == 0, result.output
    assert (-8, 2) in calls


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


def _validation_issues(out, **options):
    """The issues of a strict validation of the dataset in *out*, as (view, check) pairs."""
    import qpx

    with qpx.open_dataset(str(out)) as ds:
        results = ds.validate(strict=True, **options)
    return {(view, issue.check) for view, result in results.items() for issue in result.issues if issue.severity != "info"}


def test_the_conversion_passes_conformance(tmp_path):
    """The converted views pass every check of ``qpxc validate --conformance``, the m/z checks included."""
    out = _convert(tmp_path, MZID)
    assert _validation_issues(out, semantic=True, check_identity=True) == set()


def test_a_scan_outside_the_declared_format_is_reported(tmp_path):
    """A PrSM scan is checked against the scan_format its footer declares, as a PSM scan is."""
    out = _convert(tmp_path, MZID)
    path = out / "run.prsm.parquet"
    table = pq.read_table(path)
    assert table.schema.metadata[b"scan_format"] == b"scan"
    scans = pa.array([[1, 2]] * table.num_rows, table.schema.field("scan").type)
    pq.write_table(table.set_column(table.schema.get_field_index("scan"), "scan", scans), path)
    assert ("prsm", "scan_format") in _validation_issues(out)


def test_two_sii_of_one_spectrum_get_distinct_prsm_ids(tmp_path):
    """Two charge hypotheses of one peptide in one spectrum are two PrSMs, not a duplicate key."""
    second = (
        '<SpectrumIdentificationItem id="SII1b" chargeState="6" experimentalMassToCharge="126.9183" '
        'calculatedMassToCharge="126.9182" rank="1" passThreshold="true" peptide_ref="PEP1">'
        '<PeptideEvidenceRef peptideEvidence_ref="PE1"/>'
        "</SpectrumIdentificationItem>"
    )
    text = MZID.replace("</SpectrumIdentificationItem>", "</SpectrumIdentificationItem>" + chr(10) + "          " + second, 1)
    out = _convert(tmp_path, text)
    rows = [row for row in pq.read_table(out / "run.prsm.parquet").to_pylist() if row["scan"] == [42]]
    assert len(rows) == 2
    assert len({row["prsm_id"] for row in rows}) == 2
    # charge is part of the PrSM composite, so the two rows are two identities.
    assert _validation_issues(out, semantic=True) == set()


def test_the_mass_source_follows_the_precursor_mass(tmp_path):
    """The source says how the observed mass was found, so a missing theoretical m/z does not clear it."""
    out = _convert(tmp_path, MZID.replace('calculatedMassToCharge="152.1003" ', ""))
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    assert {row["proteoform_mass"] for row in rows} == {None}
    assert {row["proteoform_mass_source"] for row in rows} == {"precursor"}
    assert pq.read_table(out / "run.proteoform_composition.parquet")["proteoform_mass"].to_pylist() == [None]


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
    td = pq.read_table(out / "run.proteoform_composition.parquet")
    assert td.num_rows == 1  # both spectra map to the same proteoform
    assert td.column("protein_accession").to_pylist() == ["P02313"]


def _with_decoy_evidence(text, refs):
    """*text* with a decoy protein that also explains PEP1 from residue 1, the SII naming the evidence in *refs* order."""
    return (
        text.replace(
            '<DBSequence id="DB1" accession="sp|P02313|HMGN2_BOVIN" length="90" searchDatabase_ref="SDB1"/>',
            '<DBSequence id="DB1" accession="sp|P02313|HMGN2_BOVIN" length="90" searchDatabase_ref="SDB1"/>\n'
            '    <DBSequence id="DB2" accession="DECOY_P02313" length="90" searchDatabase_ref="SDB1"/>',
        )
        .replace(
            '<PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1" start="2" end="7" pre="M" post="K" isDecoy="false"/>',
            '<PeptideEvidence id="PE1" peptide_ref="PEP1" dBSequence_ref="DB1" start="2" end="7" pre="M" post="K" isDecoy="false"/>\n'
            '    <PeptideEvidence id="PE2" peptide_ref="PEP1" dBSequence_ref="DB2" start="1" end="6" pre="-" post="K" isDecoy="true"/>',
        )
        .replace(
            '<PeptideEvidenceRef peptideEvidence_ref="PE1"/>',
            "".join(f'<PeptideEvidenceRef peptideEvidence_ref="{ref}"/>' for ref in refs),
        )
    )


@pytest.mark.parametrize("refs", [("PE1", "PE2"), ("PE2", "PE1")])
def test_a_target_and_a_decoy_protein_make_a_target_proteoform(tmp_path, refs):
    """The PrSM and its proteoform take the target protein, its termini and form, whatever the evidence order."""
    out = _convert(tmp_path, _with_decoy_evidence(MZID, refs))
    prsm = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]
    td = pq.read_table(out / "run.proteoform_composition.parquet").to_pylist()
    assert prsm["protein_accessions"] == ["DECOY_P02313", "P02313"]
    assert (prsm["is_decoy"], prsm["protein_start"], prsm["n_terminal_form"]) == (False, 2, "NME")
    assert [(row["protein_accession"], row["is_decoy"], row["protein_start"], row["n_terminal_form"]) for row in td] == [
        ("P02313", False, 2, "NME")
    ]


def _substituted_mzid(substitution):
    """MZID with *substitution* on PEP1 and the m/z of the substituted proteoform, A->V adding 28.0313 Da at charge 5."""
    return (
        MZID.replace("</Modification>", "</Modification>" + substitution, 1)
        .replace('experimentalMassToCharge="152.1005"', 'experimentalMassToCharge="157.7068"')
        .replace('calculatedMassToCharge="152.1003"', 'calculatedMassToCharge="157.7066"')
    )


def test_a_located_substitution_is_applied_to_the_sequence(tmp_path):
    """mzIdentML gives the unsubstituted sequence; the PrSM has the residue the proteoform has."""
    substitution = (
        '<SubstitutionModification originalResidue="A" replacementResidue="V" location="5" monoisotopicMassDelta="28.0313"/>'
    )
    out = _convert(tmp_path, _substituted_mzid(substitution))
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]
    assert row["sequence"] == "PKRKVE"
    assert row["peptidoform"] == "PKRK[UNIMOD:36]VE"
    assert {"cv_name": "mzid_substitution", "cv_value": "A5V"} in row["cv_params"]
    assert pq.read_table(out / "run.proteoform_composition.parquet").column("sequence").to_pylist() == ["PKRKVE"]
    assert _validation_issues(out, semantic=True, check_identity=True) == set()


def test_an_unlocated_substitution_is_part_of_the_composition(tmp_path):
    """A substitution without a location cannot be applied, but it still tells the proteoform apart."""
    plain = pq.read_table(_convert(tmp_path / "plain", MZID) / "run.prsm.parquet").to_pylist()[0]
    substitution = '<SubstitutionModification originalResidue="A" replacementResidue="V"/>'
    out = _convert(tmp_path / "substituted", _substituted_mzid(substitution))
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]
    assert row["sequence"] == "PKRKAE"
    # Its mass is an unknown-position shift, so the peptidoform states the mass the spectrum was matched to.
    assert row["peptidoform"] == "[+28.0313]?PKRK[UNIMOD:36]AE"
    assert row["modification_signature"] == "A->V;UNIMOD:36"
    assert {"cv_name": "mzid_unlocated_substitution", "cv_value": "A->V"} in row["cv_params"]
    assert row["proteoform_composition_id"] != plain["proteoform_composition_id"]
    assert _validation_issues(out, semantic=True, check_identity=True) == set()


@pytest.mark.parametrize(("delta", "prefix"), [("", ""), (' monoisotopicMassDelta="12.0000"', "[+12.0000]?")])
def test_an_unlocated_substitution_to_an_unknown_residue_takes_the_file_mass(tmp_path, delta, prefix):
    """A change to X has only the file's mass delta to put in the peptidoform; it is part of the composition either way."""
    substitution = f'<SubstitutionModification originalResidue="A" replacementResidue="X"{delta}/>'
    row = pq.read_table(
        _convert(tmp_path, MZID.replace("</Modification>", "</Modification>" + substitution, 1)) / "run.prsm.parquet"
    ).to_pylist()[0]
    assert row["peptidoform"] == f"{prefix}PKRK[UNIMOD:36]AE"
    assert row["modification_signature"] == "A->X;UNIMOD:36"


@pytest.mark.parametrize("given", ['start="2"', 'end="7"'])
def test_one_end_of_the_span_gives_the_other(tmp_path, given):
    """A PeptideEvidence with only start or only end spans the proteoform's length from it."""
    out = _convert(tmp_path, MZID.replace('start="2" end="7"', given))
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]
    assert (row["protein_start"], row["protein_end"], row["n_terminal_form"]) == (2, 7, "NME")


def test_a_time_unit_given_by_accession_is_converted(tmp_path):
    """A scan start time in minutes named by unitAccession alone is converted to seconds."""
    out = _convert(tmp_path, MZID.replace('unitName="minute"', 'unitCvRef="UO" unitAccession="UO:0000031"'))
    assert pq.read_table(out / "run.prsm.parquet").column("rt")[0].as_py() == pytest.approx(300.0)


def test_a_modification_without_a_mass_takes_its_unimod_mass(tmp_path):
    """A Modification without monoisotopicMassDelta shifts by the mass of its Unimod entry, not by 0."""
    out = _convert(
        tmp_path, MZID.replace('<Modification location="4" monoisotopicMassDelta="28.0313">', '<Modification location="4">')
    )
    row = pq.read_table(out / "run.prsm.parquet").to_pylist()[0]
    assert row["mass_shifts"][0]["shift"] == pytest.approx(28.0313, abs=1e-3)
    assert row["mass_shifts"][0]["alterations"][0]["mass"] == pytest.approx(28.0313, abs=1e-3)


def test_an_mgf_index_is_not_looked_up_in_the_mzml(tmp_path):
    """An index= of a run whose SpectraData is an MGF is a position in the MGF, so no mzML peaks are attached."""
    mzml = tmp_path / "mzml"
    mzml.mkdir()
    _write_mzml(mzml / "run01.mzML")
    text = (
        MZID.replace("file:///data/run01.mzML", "file:///data/run01.mgf")
        .replace('accession="MS:1000584" name="mzML format"', 'accession="MS:1001062" name="Mascot MGF format"')
        .replace('spectrumID="scan=42"', 'spectrumID="index=0"')
        .replace('spectrumID="scan=43"', 'spectrumID="index=1"')
    )
    out = _convert(tmp_path, text, include_spectra=True, mzml_dir=mzml)
    assert pq.read_table(out / "run.prsm.parquet").column("mz_array").to_pylist() == [None, None]


def test_an_mgf_location_is_not_read_as_mzml(tmp_path):
    """A SpectraData MGF that exists is not opened as mzML; the run's mzML in --mzml-dir gives the peaks."""
    mzml = tmp_path / "mzml"
    mzml.mkdir()
    _write_mzml(mzml / "run01.mzML")
    mgf = tmp_path / "run01.mgf"
    mgf.write_text("BEGIN IONS\nTITLE=scan=42\nPEPMASS=152.1\n100.5 10.0\nEND IONS\n", encoding="utf-8")
    out = _convert(tmp_path, MZID.replace("file:///data/run01.mzML", mgf.as_uri()), include_spectra=True, mzml_dir=mzml)
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    assert rows[0]["mz_array"] == pytest.approx([100.5, 200.25])


def test_a_migrated_dataset_keeps_its_proteoform_links(tmp_path):
    """qpxc migrate keeps prsm.proteoform_composition_id, which names a proteoform_composition row it does not renumber."""
    from qpx.transforms.migrate import migrate_dataset

    out = _convert(tmp_path, MZID)
    before = pq.read_table(out / "run.prsm.parquet").column("proteoform_composition_id").to_pylist()
    migrate_dataset(out, tmp_path / "migrated")
    assert pq.read_table(tmp_path / "migrated" / "run.prsm.parquet").column("proteoform_composition_id").to_pylist() == before
    assert _validation_issues(tmp_path / "migrated") == set()


def test_a_namespaced_merge_of_one_proteoform_in_two_datasets(tmp_path):
    """Two datasets that each identify one proteoform merge into a valid dataset that keeps the spectrum footers."""
    import qpx

    sources = [
        qpx.open_dataset(str(_convert(tmp_path / name, text)))
        for name, text in (("a", MZID), ("b", MZID.replace("run01", "run02")))
    ]
    with qpx.DatasetCollection(sources) as collection:
        collection.merge(tmp_path / "merged", on_collision="namespace")
    for source in sources:
        source.close()
    merged = next((tmp_path / "merged").glob("*.prsm.parquet"))
    assert pq.ParquetFile(merged).metadata.metadata[b"scan_format"] == b"scan"
    assert pq.read_table(next((tmp_path / "merged").glob("*.proteoform_composition.parquet"))).num_rows == 2
    assert _validation_issues(tmp_path / "merged") == set()


def test_match_level_qvalue_fills_the_typed_column(tmp_path):
    """A PSM-level q-value fills `qvalue`, which `Prsm.confident()` filters on; PEP and proteoform-level terms do not."""
    cv_params = (
        '<cvParam cvRef="MS" accession="MS:1002354" name="PSM-level q-value" value="0.001"/>'
        '<cvParam cvRef="MS" accession="MS:1001493" name="percolator:PEP" value="0.5"/>'
        '<cvParam cvRef="MS" accession="MS:1003129" name="proteoform-level Q-value" value="0.9"/>'
    )
    text = MZID.replace(
        '<PeptideEvidenceRef peptideEvidence_ref="PE1"/>',
        '<PeptideEvidenceRef peptideEvidence_ref="PE1"/>' + cv_params,
        1,
    )
    out = _convert(tmp_path, text)
    rows = pq.read_table(out / "run.prsm.parquet").to_pylist()
    matching = next(row for row in rows if row["scan"] == [42])
    assert matching["qvalue"] == pytest.approx(0.001)

    import qpx

    ds = qpx.open_dataset(str(out))
    try:
        assert ds.prsm.confident(0.01).count() == 1  # only the scan with the q-value
    finally:
        ds.close()
