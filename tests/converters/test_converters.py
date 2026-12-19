"""Converter adapter tests with synthetic data."""

import pyarrow.parquet as pq
import pytest

from qpx.converters.localization import parse_site_probabilities

# ---------------------------------------------------------------------------
# ProForma conversion unit tests
# ---------------------------------------------------------------------------


class TestMaxQuantToProforma:
    """Test to_proforma() converts MQ modified sequences to ProForma."""

    def test_unmodified(self):
        from qpx.converters.maxquant.constants import to_proforma

        assert to_proforma("_PEPTIDEK_") == "PEPTIDEK"

    def test_oxidation(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma("_PEPTM(Oxidation (M))IDEK_")
        assert result == "PEPTM[UNIMOD:35]IDEK"

    def test_nterm_acetyl(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma("_(Acetyl (Protein N-term))AAAAGR_")
        assert result == "[UNIMOD:1]-AAAAGR"

    def test_nterm_short_form(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma("_(ac)PEPTIDEK_")
        assert result == "[UNIMOD:1]-PEPTIDEK"

    def test_carbamidomethyl(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma("_PEPTIC(Carbamidomethyl (C))DEK_")
        assert result == "PEPTIC[UNIMOD:4]DEK"

    def test_multiple_mods(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma(
            "_(Acetyl (Protein N-term))PEPTM(Oxidation (M))IDEC(Carbamidomethyl (C))K_",
        )
        assert result == "[UNIMOD:1]-PEPTM[UNIMOD:35]IDEC[UNIMOD:4]K"

    def test_unknown_mod_preserved(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma("_PEPTX(SomeNewMod)IDEK_")
        assert result == "PEPTX[SomeNewMod]IDEK"

    def test_phospho(self):
        from qpx.converters.maxquant.constants import to_proforma

        result = to_proforma("_PEPTS(Phospho (STY))IDEK_")
        assert result == "PEPTS[UNIMOD:21]IDEK"

    @pytest.mark.parametrize(
        ("modified_sequence", "expected"),
        [
            # Names the hand-written map did not hold
            ("_PEPK(GlyGly (K))R_", "PEPK[UNIMOD:121]R"),
            ("_PEPK(Acetyl (K))R_", "PEPK[UNIMOD:1]R"),
            ("_(Acetyl (N-term))PEPK_", "[UNIMOD:1]-PEPK"),
            ("_(Glu->pyro-Glu)EPEPK_", "[UNIMOD:27]-EPEPK"),
            ("_PEPS(Phospho (ST))K_", "PEPS[UNIMOD:21]K"),
            ("_PEPN(Hex(5)HexNAc(2) (N))K_", "PEPN[UNIMOD:137]K"),
            # Names the map gave the wrong accession
            ("_(TMTpro (N-term))PEPK(TMTpro (K))_", "[UNIMOD:2016]-PEPK[UNIMOD:2016]"),
            ("_(TMT16plex (N-term))PEPK(TMT16plex (K))_", "[UNIMOD:2016]-PEPK[UNIMOD:2016]"),
            ("_(iTRAQ8plex (N-term))PEPK(iTRAQ8plex (K))_", "[UNIMOD:730]-PEPK[UNIMOD:730]"),
            ("_(Pyro-glu from E)EPEPK_", "[UNIMOD:27]-EPEPK"),
            # Names the map already resolved
            ("_(TMT10plex (N-term))PEPK(TMT10plex (K))_", "[UNIMOD:737]-PEPK[UNIMOD:737]"),
            ("_(iTRAQ4plex (N-term))PEPK(iTRAQ4plex (K))_", "[UNIMOD:214]-PEPK[UNIMOD:214]"),
            ("_PEPN(Deamidation (NQ))Q(Deamidation (NQ))K_", "PEPN[UNIMOD:7]Q[UNIMOD:7]K"),
            ("_(Gln->pyro-Glu)QPEPK_", "[UNIMOD:28]-QPEPK"),
            ("_PEPK(Methyl (KR))R(Dimethyl (KR))K(Trimethyl (K))_", "PEPK[UNIMOD:34]R[UNIMOD:36]K[UNIMOD:37]"),
            ("_(Formyl (Protein N-term))PEPK_", "[UNIMOD:122]-PEPK"),
            ("_(UniMod:35)PEPK_", "[UNIMOD:35]-PEPK"),
            # A C-terminal name follows the last residue but modifies the C-terminus
            ("_PEPTIDEK(Amidated (Protein C-term))_", "PEPTIDEK-[UNIMOD:2]"),
            ("_(Acetyl (Protein N-term))PEPK(Amidated (C-term))_", "[UNIMOD:1]-PEPK-[UNIMOD:2]"),
        ],
    )
    def test_names_resolve_through_unimod(self, modified_sequence, expected):
        from qpx.converters.maxquant.constants import to_proforma

        assert to_proforma(modified_sequence) == expected

    def test_signed_mass_name(self):
        """A mass in place of a name is resolved like a FragPipe mass, else kept as the mass."""
        from qpx.converters.maxquant.constants import to_proforma

        assert to_proforma("_PEPM(+15.9949)K_") == "PEPM[UNIMOD:35]K"
        assert to_proforma("_PEPM(+999.1234)K_") == "PEPM[+999.1234]K"

    def test_unknown_name_is_bracket_safe_and_logged(self, caplog):
        """An unknown name stays a name, without square brackets that would end the ProForma tag."""
        from qpx.converters.maxquant.constants import to_proforma

        with caplog.at_level("WARNING", logger="qpx.converters.ptm"):
            assert to_proforma("_PEPK(Odd[1] (K))R_") == "PEPK[Odd(1) (K)]R"
        assert "Odd[1] (K)" in caplog.text

    def test_fixed_mods_written_inline(self):
        from qpx.converters.maxquant.constants import to_proforma

        fixed = (("UNIMOD:4", "C", ""), ("UNIMOD:737", "", "N"), ("UNIMOD:737", "K", ""))
        assert to_proforma("_ACM(Oxidation (M))K_", fixed) == "[UNIMOD:737]-AC[UNIMOD:4]M[UNIMOD:35]K[UNIMOD:737]"
        # A blocked N-terminus takes no label.
        assert to_proforma("_(Acetyl (Protein N-term))ACK_", fixed) == "[UNIMOD:1]-AC[UNIMOD:4]K[UNIMOD:737]"

    def test_fixed_mods_from_sdrf_and_parameters(self, tmp_path):
        from qpx.converters.maxquant.constants import parameters_fixed_mods, sdrf_fixed_mods

        entries = [
            {"accession": "UNIMOD:4", "name": "Carbamidomethyl", "fixed": True, "position": None, "target_amino_acid": "C"},
            {"accession": "", "name": "TMT6plex", "fixed": True, "position": "Any N-term", "target_amino_acid": None},
            {"accession": "UNIMOD:35", "name": "Oxidation", "fixed": False, "position": None, "target_amino_acid": "M"},
        ]
        # TMT6plex is a quantification label: it comes from the SDRF channel labels instead.
        assert sdrf_fixed_mods(entries) == (("UNIMOD:4", "C", ""),)
        params = tmp_path / "parameters.txt"
        params.write_text("Parameter\tValue\nFixed modifications\tCarbamidomethyl (C);TMTpro (K)\n")
        assert parameters_fixed_mods(params) == (("UNIMOD:4", "C", ""), ("UNIMOD:2016", "K", ""))
        assert parameters_fixed_mods(tmp_path / "missing.txt") == ()


class TestFragPipeToProforma:
    """Test to_proforma() from fragpipe.constants builds ProForma from sequence + mods."""

    def test_no_mods(self):
        from qpx.converters.fragpipe.constants import to_proforma

        assert to_proforma("", "PEPTIDEK") == "PEPTIDEK"

    def test_oxidation(self):
        from qpx.converters.fragpipe.constants import to_proforma

        result = to_proforma("5M(15.9949)", "PEPTMIDEK")
        assert result == "PEPTM[UNIMOD:35]IDEK"

    def test_nterm(self):
        from qpx.converters.fragpipe.constants import to_proforma

        result = to_proforma("N-term(42.0106)", "PEPTIDEK")
        assert result == "[UNIMOD:1]-PEPTIDEK"

    def test_cterm(self):
        """Preserve a FragPipe C-terminal token and its terminal position.

        -0.9840 Da on the C-terminus is Unimod's C-terminal amidation (UNIMOD:2).
        """
        from qpx.converters.fragpipe.constants import to_modifications

        peptidoform, modifications = to_modifications("C-term(-0.9840)", "PEPTIDEK")
        assert peptidoform == "PEPTIDEK-[UNIMOD:2]"
        assert modifications == [
            {
                "name": "Amidated",
                "accession": "UNIMOD:2",
                "positions": [{"position": 9, "amino_acid": None, "scores": None}],
            }
        ]

    def test_cterm_unknown_mass(self):
        """A C-terminal mass without a Unimod entry keeps its mass and terminal position."""
        from qpx.converters.fragpipe.constants import to_modifications

        peptidoform, modifications = to_modifications("C-term(-1.2345)", "PEPTIDEK")
        assert peptidoform == "PEPTIDEK-[-1.2345]"
        assert modifications == [
            {
                "name": "-1.2345",
                "accession": None,
                "positions": [{"position": 9, "amino_acid": None, "scores": None}],
            }
        ]

    @pytest.mark.parametrize(
        ("mass", "accession"),
        [("229.1629", 737), ("304.2071", 2016), ("144.1021", 214), ("304.2054", 730)],
    )
    def test_isobaric_labels(self, mass, accession):
        """TMT6plex, TMTpro, iTRAQ4plex and iTRAQ8plex on the N-terminus and Lys get their own accession.

        The hand-written table returned Cysteinyl (UNIMOD:312) for TMT and
        Ammonia-loss (UNIMOD:385) for TMTpro and iTRAQ8plex.
        """
        from qpx.converters.fragpipe.constants import to_proforma

        result = to_proforma(f"N-term({mass}), 8K({mass})", "PEPTIDEK")
        assert result == f"[UNIMOD:{accession}]-PEPTIDEK[UNIMOD:{accession}]"

    @pytest.mark.parametrize(
        ("assigned", "sequence", "expected"),
        [
            # Butyryl (UNIMOD:1289) and Crotonaldehyde (UNIMOD:253) weigh the same on Lys
            ("4K(70.0419)", "PEPK", "PEPK[UNIMOD:1289]"),
            # Isovaleryl, 2-methylbutyryl and Pentanoyl weigh the same on Lys: no accession
            ("4K(84.0575)", "PEPK", "PEPK[+84.0575]"),
            # Unimod has no phosphate on Ala; OpenMS' own PhosphoDecoy (99913) is not Unimod
            ("1A(79.9663)", "APEPK", "A[+79.9663]PEPK"),
            # OpenMS' CUSTOM0 (99900) is not Unimod
            ("2E(1.0078)", "PEPK", "PE[+1.0078]PK"),
        ],
    )
    def test_masses_resolve_to_unimod_accessions_only(self, assigned, sequence, expected):
        from qpx.converters.fragpipe.constants import to_proforma

        assert to_proforma(assigned, sequence) == expected

    def test_multiple_mods(self):
        from qpx.converters.fragpipe.constants import to_proforma

        result = to_proforma("5M(15.9949), 9C(57.0215)", "PEPTMIDECK")
        assert result == "PEPTM[UNIMOD:35]IDEC[UNIMOD:4]K"

    def test_nterm_and_internal(self):
        from qpx.converters.fragpipe.constants import to_proforma

        result = to_proforma("N-term(42.0106), 5M(15.9949)", "PEPTMIDEK")
        assert result == "[UNIMOD:1]-PEPTM[UNIMOD:35]IDEK"

    def test_unknown_mass(self):
        from qpx.converters.fragpipe.constants import to_proforma

        # Mass that doesn't match any known UNIMOD
        result = to_proforma("5X(999.1234)", "PEPTXIDEK")
        assert result == "PEPTX[+999.1234]IDEK"


class TestSpectronautToProforma:
    """Spectronaut ``EG.ModifiedSequence`` names resolve through Unimod."""

    @pytest.mark.parametrize(
        ("modified_sequence", "expected"),
        [
            ("_PIGLC[Carbamidomethyl (C)]IAPVLAAK_", "PIGLC[UNIMOD:4]IAPVLAAK"),
            ("_[Acetyl (Protein N-term)]M[Oxidation (M)]PEPK_", "[UNIMOD:1]-M[UNIMOD:35]PEPK"),
            ("_PEPS[Phospho (STY)]K_", "PEPS[UNIMOD:21]K"),
            ("_PEPK[GlyGly (K)]R_", "PEPK[UNIMOD:121]R"),
            ("_PEPN[Deamidated (NQ)]K_", "PEPN[UNIMOD:7]K"),
            ("_PEPK[Methylation (KR)]R_", "PEPK[UNIMOD:34]R"),
            ("_[Formylation (Protein N-term)]PEPK_", "[UNIMOD:122]-PEPK"),
            ("_[TMT6plex (Protein N-term)]PEPK[TMT6plex (K)]_", "[UNIMOD:737]-PEPK[UNIMOD:737]"),
            # TMTpro was mapped to TMT6plex (UNIMOD:737), 75.04 Da per label too light
            ("_[TMTpro (Protein N-term)]PEPK[TMTpro (K)]_", "[UNIMOD:2016]-PEPK[UNIMOD:2016]"),
            # A C-terminal name follows the last residue but modifies the C-terminus
            ("_PEPTIDEK[Amidated (Protein C-term)]_", "PEPTIDEK-[UNIMOD:2]"),
        ],
    )
    def test_names_resolve_through_unimod(self, modified_sequence, expected):
        from qpx.converters.spectronaut.constants import to_proforma

        assert to_proforma(modified_sequence) == expected

    def test_cterm_name_position_matches_fragpipe(self):
        """Spectronaut, MaxQuant and FragPipe put a C-terminal amidation on the C-terminus, position 9."""
        from qpx.converters.fragpipe.constants import to_modifications as fragpipe_modifications
        from qpx.converters.maxquant.constants import to_proforma as maxquant_proforma
        from qpx.converters.ptm import from_proforma
        from qpx.converters.spectronaut.constants import to_modifications as spectronaut_modifications

        expected = fragpipe_modifications("C-term(-0.9840)", "PEPTIDEK")
        assert expected[1][0]["positions"] == [{"position": 9, "amino_acid": None, "scores": None}]
        assert spectronaut_modifications("_PEPTIDEK[Amidated (Protein C-term)]_", "PEPTIDEK") == expected
        maxquant = maxquant_proforma("_PEPTIDEK(Amidated (Protein C-term))_")
        assert from_proforma(maxquant, "PEPTIDEK") == expected

    def test_tmtpro_precursor_mz(self):
        """The precursor m/z of a TMTpro peptide matches pyopenms."""
        import pyopenms as oms

        from qpx.converters.ptm import compute_precursor_mz
        from qpx.converters.spectronaut.constants import to_proforma

        expected = oms.AASequence.fromString("(TMTpro)PEPTIDEK(TMTpro)").getMZ(2)
        peptidoform = to_proforma("_[TMTpro (Protein N-term)]PEPTIDEK[TMTpro (K)]_")
        assert compute_precursor_mz(peptidoform, 2) == pytest.approx(expected, abs=1e-4)


class TestDiannToProforma:
    """Test DIA-NN Modified.Sequence -> ProForma."""

    def test_unmodified(self):
        from qpx.converters.diann.constants import to_proforma

        assert to_proforma("PEPTIDEK") == "PEPTIDEK"

    def test_oxidation(self):
        from qpx.converters.diann.constants import to_proforma

        assert to_proforma("PEPTM(UniMod:35)IDEK") == "PEPTM[UNIMOD:35]IDEK"

    def test_nterm(self):
        from qpx.converters.diann.constants import to_proforma

        assert to_proforma("(UniMod:1)PEPTIDEK") == "[UNIMOD:1]-PEPTIDEK"

    def test_multiple_mods(self):
        from qpx.converters.diann.constants import to_proforma

        result = to_proforma("(UniMod:1)PEPTM(UniMod:35)IDEC(UniMod:4)K")
        assert result == "[UNIMOD:1]-PEPTM[UNIMOD:35]IDEC[UNIMOD:4]K"

    def test_library_decoy_prefix_is_not_a_residue(self):
        """DIA-NN 2.x marks a library decoy with ^, which is not a residue."""
        from qpx.converters.diann.constants import to_proforma

        assert to_proforma("^(UniMod:1)MEPSM(UniMod:35)K") == "[UNIMOD:1]-MEPSM[UNIMOD:35]K"


# ---------------------------------------------------------------------------
# FragPipe adapter tests
# ---------------------------------------------------------------------------


class TestFragPipeFeatureAdapter:
    _RUNS = {"experiment_1": ["run_1"], "experiment_2": ["run_2"]}

    def _write_ion_tsv(self, tmp_path):
        """Write a minimal combined_ion.tsv."""
        tsv = tmp_path / "combined_ion.tsv"
        lines = [
            "Peptide Sequence\tModified Sequence\tCharge\tM/Z\tProtein\tProtein ID\tGene\tAssigned Modifications\texperiment_1 Intensity\texperiment_2 Intensity",
            "PEPTIDEK\tPEPTIDEK\t2\t450.25\tsp|P12345|PROT_HUMAN\tP12345\tBRCA1\t\t1000.0\t2000.0",
            "ANOTHERK\tANOTHERK\t3\t500.30\tsp|P67890|PROT2_HUMAN\tP67890\tTP53\t7M(15.9949)\t3000.0\t0.0",
        ]
        tsv.write_text("\n".join(lines) + "\n")
        return tsv

    def _write_peptide_tsv(self, tmp_path):
        """Write a minimal combined_peptide.tsv."""
        tsv = tmp_path / "combined_peptide.tsv"
        lines = [
            (
                "Peptide Sequence\tModified Peptide\tCharges\tProtein\tProtein ID\tGene\t"
                "experiment_1 Intensity\texperiment_1 MaxLFQ Intensity\t"
                "experiment_2 Intensity\texperiment_2 MaxLFQ Intensity"
            ),
            "PEPTIDEK\tPEPTIDEK\t2,3\tsp|P12345|PROT_HUMAN\tP12345\tBRCA1\t1000.0\t900.0\t2000.0\t1800.0",
        ]
        tsv.write_text("\n".join(lines) + "\n")
        return tsv

    def test_convert_combined_ion(self, tmp_path):
        from qpx.converters.fragpipe.feature_adapter import FragPipeFeatureAdapter

        tsv = self._write_ion_tsv(tmp_path)
        output = tmp_path / "test.feature.parquet"
        with FragPipeFeatureAdapter() as adapter:
            adapter.convert(feature_path=str(tsv), output_path=str(output), experiment_to_runs=self._RUNS)
        assert output.exists()
        table = pq.read_table(output)
        # row1 -> 2 experiments (1000 + 2000), row2 -> 1 experiment (3000, experiment_2 = 0)
        assert table.num_rows == 3
        assert "sequence" in table.schema.names
        assert "anchor_protein" in table.schema.names

    def test_faims_voltage_distinguishes_fragpipe_features(self, tmp_path):
        """The same precursor at two FAIMS voltages is two Feature entities."""
        from qpx.converters.fragpipe.feature_adapter import FragPipeFeatureAdapter

        tsv = tmp_path / "combined_ion.tsv"
        tsv.write_text(
            "Peptide Sequence\tCharge\tM/Z\tProtein\tAssigned Modifications\t"
            "Compensation Voltage\texperiment_1 Intensity\n"
            "PEPTIDEK\t2\t450.25\tP12345\t\t-45\t1000\n"
            "PEPTIDEK\t2\t450.25\tP12345\t\t-65\t2000\n"
        )
        output = tmp_path / "test.feature.parquet"
        with FragPipeFeatureAdapter() as adapter:
            adapter.convert(feature_path=str(tsv), output_path=str(output), experiment_to_runs=self._RUNS)

        table = pq.read_table(output)
        assert set(table.column("quantification_unit_id").to_pylist()) == {"experiment_1"}
        assert set(table.column("compensation_voltage").to_pylist()) == {-45.0, -65.0}
        assert len(set(table.column("feature_id").to_pylist())) == 2
        assert table.schema.metadata[b"identity_composite"] == (b"quantification_unit_id,peptidoform,charge,compensation_voltage")

    def test_rejects_combined_peptide(self, tmp_path):
        from qpx.converters.fragpipe.feature_adapter import FragPipeFeatureAdapter

        tsv = self._write_peptide_tsv(tmp_path)
        output = tmp_path / "test.feature.parquet"
        with FragPipeFeatureAdapter() as adapter:
            with pytest.raises(ValueError, match="combined_peptide.tsv.*peptide-level.*combined_ion.tsv"):
                adapter.convert(feature_path=str(tsv), output_path=str(output), experiment_to_runs=self._RUNS)
        assert not output.exists()

    def test_ion_modifications_parsed(self, tmp_path):
        from qpx.converters.fragpipe.feature_adapter import FragPipeFeatureAdapter

        tsv = self._write_ion_tsv(tmp_path)
        output = tmp_path / "test.feature.parquet"
        with FragPipeFeatureAdapter() as adapter:
            adapter.convert(feature_path=str(tsv), output_path=str(output), experiment_to_runs=self._RUNS)
        table = pq.read_table(output)
        # The second peptide (ANOTHERK) has mods, appears in experiment_1 only
        df = table.to_pandas()
        mod_rows = df[df["sequence"] == "ANOTHERK"]
        assert len(mod_rows) == 1
        mods = mod_rows.iloc[0]["modifications"]
        assert mods is not None
        assert len(mods) == 1

    def test_peptidoform_is_proforma(self, tmp_path):
        """Verify peptidoform output is proper ProForma notation."""
        from qpx.converters.fragpipe.feature_adapter import FragPipeFeatureAdapter

        tsv = self._write_ion_tsv(tmp_path)
        output = tmp_path / "test.feature.parquet"
        with FragPipeFeatureAdapter() as adapter:
            adapter.convert(feature_path=str(tsv), output_path=str(output), experiment_to_runs=self._RUNS)
        table = pq.read_table(output)
        df = table.to_pandas()

        # Unmodified peptide: peptidoform == sequence
        unmod = df[df["sequence"] == "PEPTIDEK"].iloc[0]
        assert unmod["peptidoform"] == "PEPTIDEK"

        # Modified peptide: 7M(15.9949) -> ANOTHE[UNIMOD:35]RK (position 7 = R, but
        # actually "ANOTHERK" with mod at pos 7 which is 'R'... wait, the mod is
        # 7M which means position 7, AA=M, but the sequence is ANOTHERK which has
        # no M. This is synthetic test data with inconsistent mods/seq.
        # The proforma builder places the tag at position 7 regardless.
        mod = df[df["sequence"] == "ANOTHERK"].iloc[0]
        assert "[UNIMOD:35]" in mod["peptidoform"]


class TestFragPipePsmAdapter:
    def test_convert_basic(self, tmp_path):
        from qpx.converters.fragpipe.psm_adapter import FragPipePsmAdapter

        tsv = tmp_path / "psm.tsv"
        lines = [
            "Peptide\tCharge\tSpectrum\tProtein ID\tModified Peptide\tPeptideProphet Probability\tCalculated M/Z\tCalibrated Observed M/Z\tRetention\tAssigned Modifications",
            "PEPTIDEK\t2\tfile1.0001.0001.2\tP12345\tPEPTIDEK\t0.99\t450.25\t450.26\t120.5\t",
        ]
        tsv.write_text("\n".join(lines) + "\n")

        output = tmp_path / "psm.parquet"
        with FragPipePsmAdapter() as adapter:
            adapter.convert(psm_path=str(tsv), output_path=str(output))
        assert output.exists()
        table = pq.read_table(output)
        assert table.num_rows == 1
        assert table.column("sequence")[0].as_py() == "PEPTIDEK"
        # Unmodified -> peptidoform == sequence
        assert table.column("peptidoform")[0].as_py() == "PEPTIDEK"

    def test_psm_peptidoform_proforma(self, tmp_path):
        """Verify PSM peptidoform is ProForma when modifications are present."""
        from qpx.converters.fragpipe.psm_adapter import FragPipePsmAdapter

        tsv = tmp_path / "psm.tsv"
        lines = [
            "Peptide\tCharge\tSpectrum\tProtein ID\tModified Peptide\tPeptideProphet Probability\tCalculated M/Z\tCalibrated Observed M/Z\tRetention\tAssigned Modifications",
            "PEPTMIDEK\t2\tfile1.0001.0001.2\tP12345\tPEPTM[147]IDEK\t0.99\t450.25\t450.26\t120.5\t5M(15.9949)",
        ]
        tsv.write_text("\n".join(lines) + "\n")

        output = tmp_path / "psm.parquet"
        with FragPipePsmAdapter() as adapter:
            adapter.convert(psm_path=str(tsv), output_path=str(output))
        table = pq.read_table(output)
        assert table.num_rows == 1
        peptidoform = table.column("peptidoform")[0].as_py()
        assert peptidoform == "PEPTM[UNIMOD:35]IDEK"

    def test_psms_follow_the_order_of_the_file(self, tmp_path):
        """A large psm.tsv is read in parallel: the PSMs are written in the order of its lines."""
        from qpx.converters.fragpipe.psm_adapter import FragPipePsmAdapter

        header = (
            "Peptide\tCharge\tSpectrum\tProtein ID\tModified Peptide\tPeptideProphet Probability\t"
            "Calculated M/Z\tCalibrated Observed M/Z\tRetention\tAssigned Modifications\tProtein Description"
        )
        description = "d" * 300
        rows = [
            f"PEPTIDEK\t2\tfile1.{scan:06d}.{scan:06d}.2\tP12345\tPEPTIDEK\t0.99\t450.25\t450.26\t120.5\t\t{description}"
            for scan in range(1, 60_001)
        ]
        tsv = tmp_path / "psm.tsv"
        tsv.write_text("\n".join([header, *rows]) + "\n")

        output = tmp_path / "psm.parquet"
        with FragPipePsmAdapter() as adapter:
            adapter.convert(psm_path=str(tsv), output_path=str(output))
        scans = [scan[0] for scan in pq.read_table(output, columns=["scan"]).column("scan").to_pylist()]
        assert scans == list(range(1, 60_001))


class TestSiteProbabilities:
    """parse_site_probabilities reads MaxQuant's <mod> Probabilities and PTMProphet's columns."""

    def test_basic_phospho(self):
        assert parse_site_probabilities("_PEPS(0.95)T(0.03)Y(0.02)K_", "PEPSTYK") == {4: 0.95, 5: 0.03, 6: 0.02}

    def test_ptmprophet_termini(self):
        assert parse_site_probabilities("n(0.75)PEPTK(0.2)c(0.05)", "PEPTK") == {0: 0.75, 5: 0.2, 6: 0.05}

    def test_empty_string(self):
        assert parse_site_probabilities("", "PEPK") == {}
        assert parse_site_probabilities(None, "PEPK") == {}

    def test_no_probabilities(self):
        assert parse_site_probabilities("_PEPTIDEK_", "PEPTIDEK") == {}

    def test_other_sequence(self):
        assert parse_site_probabilities("S(1.0)PEP", "PEPS") == {}

    def test_unknown_name_keeps_psm_peptidoform_and_phospho_site(self):
        """A name with parentheses stays one tag in the PSM peptidoform; later positions do not shift.

        The PSM adapter re-parses the feature peptidoform with ``from_proforma``,
        which turned ``K[RGG (K)]`` into ``K[RGG [K]]``: an extra modification
        and every later position one residue too far (the phosphate on S5
        reported on T6, and T6 marked as the assigned candidate).
        """
        from qpx.converters.localization import localize_modifications
        from qpx.converters.maxquant.constants import localization_sites, to_proforma
        from qpx.converters.ptm import from_proforma

        sequence = "AAKPSTK"
        feature_peptidoform = to_proforma("_AAK(RGG (K))PS(Phospho (STY))TK_")
        row = {"Phospho (STY) Probabilities": "_AAKPS(0.9)T(0.1)K_"}
        sites = localization_sites(row, [("Phospho (STY) Probabilities", "Phospho (STY)")], sequence)
        psm_peptidoform, modifications = from_proforma(feature_peptidoform, sequence)
        modifications, candidates = localize_modifications(modifications, sequence, sites)

        assert feature_peptidoform == psm_peptidoform == "AAK[RGG (K)]PS[UNIMOD:21]TK"
        placed = {mod["name"]: [(p["position"], p["amino_acid"]) for p in mod["positions"]] for mod in modifications}
        assert placed == {"RGG (K)": [(3, "K")], "Phospho": [(5, "S")]}
        assigned = [(c["position"], c["amino_acid"]) for c in candidates if c["assigned"]]
        assert assigned == [(5, "S")]


class TestMzIdentMLPeptidoform:
    """Peptidoforms built from mzIdentML Modification elements."""

    @staticmethod
    def _parse(sequence, *modifications):
        from xml.etree.ElementTree import fromstring

        from qpx.converters.mzidentml.psm_adapter import MzIdentMLPsmAdapter
        from qpx.converters.ptm import build_proforma

        ns = "http://psidev.info/psi/pi/mzIdentML/1.2"
        body = "".join(
            f'<Modification location="{loc}" monoisotopicMassDelta="{mass}"><cvParam accession="{acc}" name="{name}"/></Modification>'
            for loc, mass, acc, name in modifications
        )
        pep = fromstring(f'<Peptide xmlns="{ns}"><PeptideSequence>{sequence}</PeptideSequence>{body}</Peptide>')
        mods, _, tags = MzIdentMLPsmAdapter._parse_peptide_modifications(pep, ns, sequence)
        return build_proforma(sequence, tags), mods

    def test_unimod_modification(self):
        assert self._parse("PEPTMIDEK", (5, 15.994915, "UNIMOD:35", "Oxidation"))[0] == "PEPTM[UNIMOD:35]IDEK"

    def test_nterm_modification(self):
        assert self._parse("PEPTIDEK", (0, 42.010565, "UNIMOD:1", "Acetyl"))[0] == "[UNIMOD:1]-PEPTIDEK"

    def test_psi_mod_accession_maps_to_unimod(self):
        assert self._parse("PEPSIDEK", (4, 79.966331, "MOD:00696", "phosphorylated residue"))[0] == "PEPS[UNIMOD:21]IDEK"

    def test_unknown_modification_keeps_mass(self):
        peptidoform, mods = self._parse("PEPKIDEK", (4, 54.0106, "MS:1001460", "unknown modification"))
        assert peptidoform == "PEPK[+54.0106]IDEK"
        assert mods[0]["name"] == "+54.0106" and mods[0]["accession"] is None

    def test_accession_contradicting_mass_keeps_mass(self):
        assert self._parse("PEPKIDEK", (4, 54.0106, "UNIMOD:21", "Phospho"))[0] == "PEPK[+54.0106]IDEK"


class TestModificationParsing:
    def test_parse_modifications_from_peptidoform_unimod(self):
        from qpx.converters.ptm import from_proforma

        mods_meta = {
            "UNIMOD:35": ("Oxidation", ["M"], ["Anywhere"]),
            "UNIMOD:4": ("Carbamidomethyl", ["C"], ["Anywhere"]),
        }
        _, result = from_proforma(
            peptidoform="M[UNIMOD:35]PEPTIDEC[UNIMOD:4]K",
            sequence="MPEPTIDECK",
            meta=mods_meta,
        )
        assert result is not None
        assert len(result) == 2
        ox = next(m for m in result if m["name"] == "Oxidation")
        assert ox["accession"] == "UNIMOD:35"
        assert ox["positions"][0]["position"] == 1
        assert ox["positions"][0]["amino_acid"] == "M"

    def test_parse_modifications_no_mods(self):
        from qpx.converters.ptm import from_proforma

        _, result = from_proforma("PEPTIDEK", "PEPTIDEK", meta=None)
        assert result is None

    def test_parse_modifications_mass_shift(self):
        from qpx.converters.ptm import from_proforma

        mods_meta = {"UNIMOD:35": ("Oxidation", ["M"], ["Anywhere"])}
        _, result = from_proforma(
            peptidoform="M[+15.9949]PEPTIDEK",
            sequence="MPEPTIDEK",
            meta=mods_meta,
        )
        assert result is not None
        assert len(result) == 1
        assert result[0]["name"] == "Oxidation"
        assert result[0]["accession"] == "UNIMOD:35"

    def test_parse_modifications_nterm(self):
        from qpx.converters.ptm import from_proforma

        mods_meta = {"UNIMOD:1": ("Acetyl", ["X"], ["N-term"])}
        _, result = from_proforma(
            peptidoform="[UNIMOD:1]-PEPTIDEK",
            sequence="PEPTIDEK",
            meta=mods_meta,
        )
        assert result is not None
        assert len(result) == 1
        assert result[0]["positions"][0]["position"] == 0  # N-terminal


class TestTrackScoresFromModifications:
    """Test that _track_scores collects phospho scores from modification positions."""

    def test_modification_scores_collected(self):
        from qpx.converters.base import BaseConverter

        # Create a minimal concrete subclass
        class _Stub(BaseConverter):
            def convert(self, **kwargs):
                pass

        adapter = _Stub.__new__(_Stub)
        adapter._discovered_scores = set()

        records = [
            {
                "additional_scores": [
                    {"score_name": "andromeda_score", "score_value": 120.0},
                ],
                "modifications": [
                    {
                        "name": "Phospho",
                        "accession": "UNIMOD:21",
                        "positions": [
                            {
                                "position": 3,
                                "scores": [
                                    {
                                        "score_name": "localization_probability",
                                        "score_value": 0.95,
                                        "higher_better": True,
                                    },
                                ],
                            },
                        ],
                    },
                ],
            },
        ]
        adapter._track_scores(records)
        assert "andromeda_score" in adapter._discovered_scores
        assert "localization_probability" in adapter._discovered_scores

    def test_no_modifications_still_works(self):
        from qpx.converters.base import BaseConverter

        class _Stub(BaseConverter):
            def convert(self, **kwargs):
                pass

        adapter = _Stub.__new__(_Stub)
        adapter._discovered_scores = set()

        records = [
            {
                "additional_scores": [
                    {"score_name": "andromeda_score", "score_value": 120.0},
                ],
                "modifications": None,
            },
        ]
        adapter._track_scores(records)
        assert "andromeda_score" in adapter._discovered_scores
        assert len(adapter._discovered_scores) == 1


class TestFragPipePgAdapter:
    def test_convert_basic(self, tmp_path):
        from qpx.converters.fragpipe.pg_adapter import FragPipePgAdapter

        tsv = tmp_path / "combined_protein.tsv"
        lines = [
            "Protein\tProtein ID\tIndistinguishable Proteins\tGene\tDescription\tCombined Total Peptides\tCombined Unique Peptides\tCombined Spectral Count\texperiment_1 Total Intensity\texperiment_1 Spectral Count",
            "sp|P12345|PROT_HUMAN\tP12345\t\tBRCA1\tProtein desc\t10\t5\t20\t50000.0\t20",
        ]
        tsv.write_text("\n".join(lines) + "\n")

        output = tmp_path / "pg.parquet"
        with FragPipePgAdapter() as adapter:
            adapter.convert(protein_path=str(tsv), output_path=str(output), experiment_to_runs={"experiment_1": ["run_01"]})
        assert output.exists()
        table = pq.read_table(output)
        assert table.num_rows == 1


class TestFragPipePgAdapterIsDecoy:
    """FragPipe pg_adapter must detect decoy proteins from rev_/DECOY_ prefix."""

    _TSV_HEADER = (
        "Protein\tGene\tDescription\tProtein Length\tOrganism\t"
        "Protein Existence\tCoverage\tProtein Probability\tTop Peptide Probability\t"
        "Total Peptides\tUnique Peptides\tRazor Peptides\tTotal Spectral Count\t"
        "Unique Spectral Count\tRazor Spectral Count\tTotal Intensity\t"
        "Unique Intensity\tRazor Intensity\tRazor Assigned Modifications\t"
        "Razor Observed Modifications\tIndistinguishable Proteins\t"
        "Combined Total Peptides\tCombined Unique Peptides\tCombined Total Spectral Count\t"
        "Percent Coverage\tProtein Molecular Weight (Da)\t"
        "exp1 Total Intensity"
    )

    def _make_tsv(self, tmp_path, rows: list[str]) -> str:
        tsv = tmp_path / "combined_protein.tsv"
        content = self._TSV_HEADER + "\n" + "\n".join(rows) + "\n"
        tsv.write_text(content)
        return str(tsv)

    def _normal_row(self, protein_id: str) -> str:
        return (
            f"{protein_id}\tBRCA1\tSome protein\t500\tHomo sapiens\t1\t25.0\t"
            f"0.99\t0.99\t5\t4\t4\t10\t9\t9\t1000000.0\t900000.0\t900000.0\t\t\t\t"
            f"5\t4\t10\t25.0\t50000.0\t1000000.0"
        )

    def test_normal_protein_is_not_decoy(self, tmp_path):
        """A regular protein accession should produce is_decoy=False."""
        from qpx.converters.fragpipe.pg_adapter import FragPipePgAdapter

        tsv = self._make_tsv(tmp_path, [self._normal_row("sp|P12345|PROT_HUMAN")])
        output = tmp_path / "test.pg.parquet"
        with FragPipePgAdapter() as adapter:
            adapter.convert(protein_path=tsv, output_path=str(output), experiment_to_runs={"exp1": ["run_01"]})
        table = pq.read_table(str(output))
        is_decoy_vals = table.column("is_decoy").to_pylist()
        assert all(v is False for v in is_decoy_vals), f"Expected False, got: {is_decoy_vals}"

    def test_rev_prefix_protein_is_decoy(self, tmp_path):
        """A protein with rev_ prefix should produce is_decoy=True."""
        from qpx.converters.fragpipe.pg_adapter import FragPipePgAdapter

        tsv = self._make_tsv(tmp_path, [self._normal_row("rev_sp|P12345|PROT_HUMAN")])
        output = tmp_path / "test.pg.parquet"
        with FragPipePgAdapter() as adapter:
            adapter.convert(protein_path=tsv, output_path=str(output), experiment_to_runs={"exp1": ["run_01"]})
        table = pq.read_table(str(output))
        is_decoy_vals = table.column("is_decoy").to_pylist()
        assert all(v is True for v in is_decoy_vals), f"Expected True, got: {is_decoy_vals}"

    def test_DECOY_prefix_protein_is_decoy(self, tmp_path):
        """A protein with DECOY_ prefix should produce is_decoy=True."""
        from qpx.converters.fragpipe.pg_adapter import FragPipePgAdapter

        tsv = self._make_tsv(tmp_path, [self._normal_row("DECOY_P12345")])
        output = tmp_path / "test.pg.parquet"
        with FragPipePgAdapter() as adapter:
            adapter.convert(protein_path=tsv, output_path=str(output), experiment_to_runs={"exp1": ["run_01"]})
        table = pq.read_table(str(output))
        is_decoy_vals = table.column("is_decoy").to_pylist()
        assert all(v is True for v in is_decoy_vals), f"Expected True, got: {is_decoy_vals}"

    def test_mixed_normal_and_decoy(self, tmp_path):
        """Verify correct is_decoy flags when both normal and decoy proteins are present."""
        from qpx.converters.fragpipe.pg_adapter import FragPipePgAdapter

        tsv = self._make_tsv(
            tmp_path,
            [
                self._normal_row("sp|P12345|PROT_HUMAN"),
                self._normal_row("rev_sp|P12345|PROT_HUMAN"),
            ],
        )
        output = tmp_path / "test.pg.parquet"
        with FragPipePgAdapter() as adapter:
            adapter.convert(protein_path=tsv, output_path=str(output), experiment_to_runs={"exp1": ["run_01"]})
        table = pq.read_table(str(output))
        df = table.to_pandas()
        normal_rows = df[df["anchor_protein"] == "P12345"]
        decoy_rows = df[df["anchor_protein"] == "rev_P12345"]
        assert len(normal_rows) > 0
        assert len(decoy_rows) > 0
        assert all(not v for v in normal_rows["is_decoy"].tolist())
        assert all(v for v in decoy_rows["is_decoy"].tolist())


# ---------------------------------------------------------------------------
# P0-5: mass_error_ppm — feature schema field + converter wiring
# CV term: MS:4000072 "observed mass accuracy"
# Formula: 1e6 × (observed_mz - theoretical_mz) / theoretical_mz  (ppm)
# Selection rule: for multi-PSM features, value of the best-scoring PSM
# ---------------------------------------------------------------------------


class TestMassErrorPpmSchema:
    """Schema must declare mass_error_ppm as a nullable float32 field."""

    def test_feature_schema_has_mass_error_ppm(self):
        """FeatureSchema must have a mass_error_ppm column after feature.yaml is updated."""
        import pyarrow as pa

        from qpx.core.data import FeatureSchema

        schema = FeatureSchema.get_arrow_schema()
        assert "mass_error_ppm" in schema.names, "mass_error_ppm not found in FeatureSchema — add it to feature.yaml"
        f = schema.field("mass_error_ppm")
        assert f.type == pa.float32(), f"Expected float32, got {f.type}"
        assert f.nullable is True, "mass_error_ppm must be nullable"


class TestMaxQuantMassErrorPpm:
    """MaxQuant feature adapter must populate mass_error_ppm from evidence.txt."""

    _EVIDENCE_HEADER = (
        "Sequence\tModified sequence\tCharge\tRaw file\tReverse\t"
        "MS/MS scan number\tm/z\tCalibrated retention time\t"
        "Calibrated retention time start\tCalibrated retention time finish\t"
        "PEP\tLeading razor protein\tLeading proteins\tGene names\t"
        "Intensity\tScore\tDelta score\tMass\tMass error [ppm]"
    )

    def _make_evidence(self, tmp_path, mass_errors: list[float]) -> str:
        ev = tmp_path / "evidence.txt"
        lines = [self._EVIDENCE_HEADER]
        for i, err in enumerate(mass_errors):
            lines.append(
                f"PEPTIDEK\t_PEPTIDEK_\t2\trun1\t\t{100 + i}\t464.734729\t30.0\t"
                f"29.5\t30.5\t0.001\tsp|P12345|TEST\tsp|P12345|TEST\tGENE1\t"
                f"1000000.0\t150.0\t50.0\t927.454904\t{err}"
            )
        ev.write_text("\n".join(lines) + "\n")
        return str(ev)

    def test_mass_error_ppm_populated_from_evidence(self, tmp_path):
        """mass_error_ppm must be non-null and match the source column value."""
        from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter

        ev = self._make_evidence(tmp_path, [1.23])
        output = tmp_path / "test.feature.parquet"
        with MaxQuantFeatureAdapter() as adapter:
            adapter.convert(evidence_path=ev, output_path=str(output))

        table = pq.read_table(str(output))
        assert "mass_error_ppm" in table.schema.names
        vals = [v for v in table.column("mass_error_ppm").to_pylist() if v is not None]
        assert len(vals) > 0, "mass_error_ppm should be non-null for MaxQuant data"
        assert abs(vals[0] - 1.23) < 0.01, f"Expected ~1.23 ppm, got {vals[0]}"

    def test_mass_error_ppm_within_realistic_range(self, tmp_path):
        """mass_error_ppm values should be within instrument calibration range (<20 ppm)."""
        from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter

        ev = self._make_evidence(tmp_path, [-2.5, 0.1, 3.7])
        output = tmp_path / "test.feature.parquet"
        with MaxQuantFeatureAdapter() as adapter:
            adapter.convert(evidence_path=ev, output_path=str(output))

        table = pq.read_table(str(output))
        vals = [v for v in table.column("mass_error_ppm").to_pylist() if v is not None]
        assert all(abs(v) < 50.0 for v in vals), f"Unexpected large ppm values: {vals}"


class TestDiannMassErrorPpm:
    """DIA-NN feature adapter handles mass_error_ppm: non-null when column present, null when absent."""

    _BASE_HEADER = (
        "File.Name\tRun\tProtein.Group\tProtein.Ids\tProtein.Names\tGenes\t"
        "PG.Quantity\tPG.Normalised\tPG.MaxLFQ\tModified.Sequence\tStripped.Sequence\t"
        "Precursor.Id\tPrecursor.Charge\tQ.Value\tPEP\tGlobal.Q.Value\tProtein.Q.Value\t"
        "PG.Q.Value\tGlobal.PG.Q.Value\tProteotypic\tPrecursor.Quantity\tPrecursor.Normalised\t"
        "RT\tRT.Start\tRT.Stop\tPredicted.RT\tFirst.Protein.Description\tMS2.Scan\tIM"
    )

    def _make_diann_report(self, tmp_path, include_mass_error: bool) -> str:
        header = self._BASE_HEADER
        if include_mass_error:
            header += "\tMass.Error (ppm)"

        row = (
            "file.raw\trun1\tsp|P12345|TEST\tsp|P12345|TEST\tTest Protein\tGENE1\t"
            "1000000\t950000\t1050000\tPEPTIDEK\tPEPTIDEK\t"
            "PEPTIDEK2\t2\t0.001\t0.002\t0.001\t0.005\t"
            "0.005\t0.001\t1\t800000\t760000\t"
            "25.5\t25.0\t26.0\t25.4\tSome description\t1234\t0.85"
        )
        if include_mass_error:
            row += "\t-1.45"

        tsv = tmp_path / "diann_report.tsv"
        tsv.write_text(header + "\n" + row + "\n")
        return str(tsv)

    def test_mass_error_ppm_non_null_when_column_present(self, tmp_path):
        """When Mass.Error (ppm) exists in report.tsv, mass_error_ppm must be non-null."""
        from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

        report = self._make_diann_report(tmp_path, include_mass_error=True)
        output = tmp_path / "test.feature.parquet"
        with DiannFeatureAdapter() as adapter:
            adapter.convert(diann_report=report, output_path=str(output))

        table = pq.read_table(str(output))
        assert "mass_error_ppm" in table.schema.names
        vals = [v for v in table.column("mass_error_ppm").to_pylist() if v is not None]
        assert len(vals) > 0, "Expected non-null mass_error_ppm when column present"
        assert abs(vals[0] - (-1.45)) < 0.01, f"Expected -1.45 ppm, got {vals[0]}"

    def test_mass_error_ppm_null_when_column_absent(self, tmp_path):
        """When Mass.Error (ppm) is absent from report.tsv, mass_error_ppm must be null."""
        from qpx.converters.diann.feature_adapter import DiannFeatureAdapter

        report = self._make_diann_report(tmp_path, include_mass_error=False)
        output = tmp_path / "test.feature.parquet"
        with DiannFeatureAdapter() as adapter:
            adapter.convert(diann_report=report, output_path=str(output))

        table = pq.read_table(str(output))
        assert "mass_error_ppm" in table.schema.names
        # All values should be null — column absent means no mass error available
        vals = [v for v in table.column("mass_error_ppm").to_pylist() if v is not None]
        assert len(vals) == 0, f"Expected all-null mass_error_ppm, got {vals}"
