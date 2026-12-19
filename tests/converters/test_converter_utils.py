"""Unit tests for converter utility methods added in recent commits.

Tests cover:
- MaxQuantPgAdapter._extract_protein_names / _extract_gene_names
- MaxQuantFeatureAdapter._detect_pg_columns / _build_pg_lookup / _lookup_pg_entry
"""

import pandas as pd
import pytest

from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter
from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter
from qpx.converters.utils import canonical_accession, group_unique, parse_uniprot_id, protein_groups_of
from qpx.core.files import run_file_stem


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ("run.part.1.raw", "run.part.1"),
        ("file:///data/run.part.1.mzML.gz", "run.part.1"),
        ("file:///data/run.part.1.mzXML", "run.part.1"),
        (r"C:\data\run.part.1.wiff", "run.part.1"),
        ("run.part.1.dia", "run.part.1"),
        ("/data/run.part.1.mgf.gz", "run.part.1"),
        ("run.part.1", "run.part.1"),
        ("A549_R1_S2-A1_1_10090.d", "A549_R1_S2-A1_1_10090"),
        ("A549_R1_S2-A1_1_10090.d.zip", "A549_R1_S2-A1_1_10090"),
        ("/data/run.part.1.d.tar.gz", "run.part.1"),
        ("run.part.1.d.tgz", "run.part.1"),
        ("run.part.1.zip", "run.part.1.zip"),
    ],
)
def test_run_file_stem_preserves_meaningful_dots(value, expected):
    assert run_file_stem(value) == expected


# ---------------------------------------------------------------------------
# MaxQuantPgAdapter._extract_gene_names
# ---------------------------------------------------------------------------


class TestExtractGeneNames:
    """Validate GN= tag extraction from FASTA headers."""

    def test_single_gene(self):
        result = MaxQuantPgAdapter._extract_gene_names("sp|P12345|PROT_HUMAN Protein X OS=Homo sapiens GN=TP53 PE=1 SV=1")
        if result != ["TP53"]:
            raise AssertionError(f"Unexpected result: {result!r}")

    def test_multiple_headers(self):
        result = MaxQuantPgAdapter._extract_gene_names("sp|P12345|X GN=TP53 PE=1;sp|Q99999|Y GN=BRCA1 PE=1")
        if result != ["TP53", "BRCA1"]:
            raise AssertionError(f"Unexpected result: {result!r}")

    def test_no_gene_name(self):
        result = MaxQuantPgAdapter._extract_gene_names("sp|P12345|PROT_HUMAN Protein X OS=Homo sapiens PE=1 SV=1")
        if result is not None:
            raise AssertionError(f"Expected None, got {result!r}")

    def test_duplicate_gene_names(self):
        result = MaxQuantPgAdapter._extract_gene_names("sp|P12345|X GN=TP53 PE=1;sp|Q99999|Y GN=TP53 PE=1")
        if result != ["TP53"]:
            raise AssertionError(f"Unexpected result: {result!r}")

    def test_empty_string(self):
        result = MaxQuantPgAdapter._extract_gene_names("")
        if result is not None:
            raise AssertionError(f"Expected None, got {result!r}")


# ---------------------------------------------------------------------------
# MaxQuantFeatureAdapter._detect_pg_columns
# ---------------------------------------------------------------------------


class TestDetectPgColumns:
    """Validate column detection in proteinGroups DataFrame."""

    def test_standard_columns(self):
        df = pd.DataFrame({"Protein IDs": ["P1"], "Q-value": [0.01], "Gene names": ["TP53"]})
        acc, qval, gene = MaxQuantFeatureAdapter._detect_pg_columns(df)
        if acc != "Protein IDs":
            raise AssertionError(f"Expected 'Protein IDs', got {acc!r}")
        if qval != "Q-value":
            raise AssertionError(f"Expected 'Q-value', got {qval!r}")
        if gene != "Gene names":
            raise AssertionError(f"Expected 'Gene names', got {gene!r}")

    def test_alternative_columns(self):
        df = pd.DataFrame({"Majority protein IDs": ["P1"], "q-value": [0.01], "Gene Names": ["TP53"]})
        acc, qval, gene = MaxQuantFeatureAdapter._detect_pg_columns(df)
        # Majority protein IDs is a subset of the members, so it does not stand in for Protein IDs
        if acc is not None:
            raise AssertionError(f"Expected None, got {acc!r}")
        if qval != "q-value":
            raise AssertionError(f"Expected 'q-value', got {qval!r}")
        if gene != "Gene Names":
            raise AssertionError(f"Expected 'Gene Names', got {gene!r}")

    def test_missing_columns(self):
        df = pd.DataFrame({"some_col": [1]})
        acc, qval, gene = MaxQuantFeatureAdapter._detect_pg_columns(df)
        if acc is not None:
            raise AssertionError(f"Expected None for acc, got {acc!r}")
        if qval is not None:
            raise AssertionError(f"Expected None for qval, got {qval!r}")
        if gene is not None:
            raise AssertionError(f"Expected None for gene, got {gene!r}")


# ---------------------------------------------------------------------------
# MaxQuantFeatureAdapter._build_pg_lookup / _lookup_pg_entry
# ---------------------------------------------------------------------------


class TestBuildPgLookup:
    """Validate membership-keyed protein-group q-value/gene maps."""

    def _build(self, df, qval_col="Q-value", gene_col="Gene names"):
        with MaxQuantFeatureAdapter() as adapter:
            return adapter._build_pg_lookup(df, "Protein IDs", qval_col, gene_col)

    def test_group_keyed_qvalue(self):
        df = pd.DataFrame({"Protein IDs": ["P1;P2", "P3"], "Q-value": [0.01, 0.05], "Gene names": [None, None]})
        maps = self._build(df)
        by_group = maps["by_group"]
        if by_group[frozenset({"P1", "P2"})]["qvalue"] != 0.01:
            raise AssertionError(f"Unexpected group qvalue: {by_group[frozenset({'P1', 'P2'})]!r}")
        if by_group[frozenset({"P3"})]["qvalue"] != 0.05:
            raise AssertionError(f"Unexpected group qvalue: {by_group[frozenset({'P3'})]!r}")

    def test_ambiguous_accession_excluded_from_leader_fallback(self):
        # P1 appears in two distinct groups → must NOT be in by_accession.
        df = pd.DataFrame(
            {
                "Protein IDs": ["P1;P2", "P1;P3"],
                "Q-value": [0.01, 0.20],
                "Gene names": ["GENEA", "GENEB"],
            }
        )
        maps = self._build(df)
        if "P1" in maps["by_accession"]:
            raise AssertionError("Ambiguous accession P1 must be excluded from the leader fallback")
        # P2 and P3 are unique to one group each.
        if maps["by_accession"]["P2"]["qvalue"] != 0.01:
            raise AssertionError(f"Unexpected P2 qvalue: {maps['by_accession']['P2']!r}")
        if maps["by_accession"]["P3"]["qvalue"] != 0.20:
            raise AssertionError(f"Unexpected P3 qvalue: {maps['by_accession']['P3']!r}")

    def test_no_qval_col(self):
        df = pd.DataFrame({"Protein IDs": ["P1"], "Gene names": [None]})
        maps = self._build(df, qval_col=None)
        if maps["by_group"][frozenset({"P1"})]["qvalue"] is not None:
            raise AssertionError("Expected None qvalue when no q-value column present")

    def test_genes_from_gene_column(self):
        df = pd.DataFrame({"Protein IDs": ["P1;P2"], "Q-value": [0.01], "Gene names": ["TP53;BRCA1"]})
        maps = self._build(df)
        genes = maps["by_group"][frozenset({"P1", "P2"})]["genes"]
        if genes != ["TP53", "BRCA1"]:
            raise AssertionError(f"Unexpected genes: {genes!r}")

    def test_genes_fasta_fallback(self):
        df = pd.DataFrame(
            {
                "Protein IDs": ["P1"],
                "Q-value": [0.01],
                "Gene names": [None],
                "Fasta headers": ["sp|P1|X GN=TP53 PE=1"],
            }
        )
        maps = self._build(df)
        genes = maps["by_group"][frozenset({"P1"})]["genes"]
        if genes != ["TP53"]:
            raise AssertionError(f"Unexpected genes: {genes!r}")


class TestLookupPgMetadata:
    """Validate feature-side lookup keyed on full membership, leader as fallback."""

    def test_full_membership_wins_over_leader(self):
        # Razor accession P1 is shared by two groups with different q-values.
        # A feature whose membership is {P1,P3} must get the {P1,P3} group's
        # q-value/genes, not the first group's, even though P1 is the leader.
        df = pd.DataFrame(
            {
                "Protein IDs": ["P1;P2", "P1;P3"],
                "Q-value": [0.01, 0.20],
                "Gene names": ["GENEA", "GENEB"],
            }
        )
        with MaxQuantFeatureAdapter() as adapter:
            maps = adapter._build_pg_lookup(df, "Protein IDs", "Q-value", "Gene names")
            entry = adapter._lookup_pg_entry(maps, ["P1", "P3"], "P1")
        qvalue, genes = entry["qvalue"], entry["genes"]
        if qvalue != 0.20:
            raise AssertionError(f"Expected 0.20 for the {{P1,P3}} membership, got {qvalue!r}")
        if genes != ["GENEB"]:
            raise AssertionError(f"Expected ['GENEB'] for the {{P1,P3}} membership, got {genes!r}")

    def test_leader_fallback_only_when_unambiguous(self):
        df = pd.DataFrame(
            {
                "Protein IDs": ["P1;P2", "P3;P4"],
                "Q-value": [0.01, 0.05],
                "Gene names": ["GENEA", "GENEB"],
            }
        )
        with MaxQuantFeatureAdapter() as adapter:
            maps = adapter._build_pg_lookup(df, "Protein IDs", "Q-value", "Gene names")
            # Membership doesn't match any group, but leader P3 is unambiguous.
            entry = adapter._lookup_pg_entry(maps, ["P3"], "P3")
        qvalue, genes = entry["qvalue"], entry["genes"]
        if qvalue != 0.05 or genes != ["GENEB"]:
            raise AssertionError(f"Expected unambiguous leader fallback, got {(qvalue, genes)!r}")


# ---------------------------------------------------------------------------
# UniProt accession helpers (shared parser)
# ---------------------------------------------------------------------------


class TestParseUniprotId:
    """``db|ACCESSION|NAME`` -> ``(accession, name)`` with graceful fallbacks."""

    @pytest.mark.parametrize(
        ("entry", "expected"),
        [
            ("sp|P12345|PROT_HUMAN", ("P12345", "PROT_HUMAN")),
            ("tr|A0A3B3IS91|X_HUMAN", ("A0A3B3IS91", "X_HUMAN")),
            ("A|B", ("B", "B")),  # 2 fields: accession doubles as name
            ("P12345", ("P12345", "P12345")),  # no pipes: entry is both
            ("A|", ("", "")),  # trailing empty field preserved
            ("db|X|Y|Z", ("X", "Y")),  # >3 fields: first two used
        ],
    )
    def test_parse(self, entry, expected):
        assert parse_uniprot_id(entry) == expected


class TestStripUniprotPrefix:
    """Only ``sp|``/``tr|`` ids of a UniProtKB accession are stripped; everything else is verbatim."""

    @pytest.mark.parametrize(
        ("entry", "expected"),
        [
            ("sp|P55011|S12A2_HUMAN", "P55011"),
            ("tr|A0A3B3IS91|X_HUMAN", "A0A3B3IS91"),
            ("sp|P04637-2|P53_HUMAN", "P04637-2"),
            ("P55011", "P55011"),  # bare accession untouched
            ("CON__P1", "CON__P1"),  # contaminant prefix, no sp|/tr| -> verbatim
            ("REV__sp|P55011|N", "REV__P55011"),  # the decoy marker stays on the bare accession
            ("XXX_sp|P04066|FUCO_HUMAN", "XXX_P04066"),  # the MS-GF+ and andes decoy marker
            ("CONTAM_sp|CONTAM_P02768|N", "CONTAM_P02768"),  # the marker is not doubled
            ("sp|Cont_Q7SIH1|A2MG_BOVIN", "Cont_Q7SIH1"),  # the quantms contaminant marker
            ("contam_sp|P60712|ACTB_BOVIN", "contam_P60712"),  # the FragPipe contaminant marker
            ("sp|MYPROT1|X_HUMAN", "sp|MYPROT1|X_HUMAN"),  # not a UniProtKB accession -> verbatim
            ("tr|A9ET61|A9ET61_SORC5_rev", "tr|A9ET61|A9ET61_SORC5_rev"),  # a decoy suffix keeps it apart from the target
            ("CONTAM_sp|CONTAM_P1|N", "CONTAM_sp|CONTAM_P1|N"),
            ("xyz|abc", "xyz|abc"),  # pipe but not a UniProt db prefix -> verbatim
            ("", ""),
        ],
    )
    def test_strip(self, entry, expected):
        assert canonical_accession(entry) == expected


def test_uniprot_entry_name_only_for_three_field_ids():
    from qpx.converters.utils import uniprot_entry_name

    assert uniprot_entry_name("sp|P12345|PROT_HUMAN") == "PROT_HUMAN"
    assert uniprot_entry_name("sp|CONTAM_P19001|CONTAM_K1C19_MOUSE") == "CONTAM_K1C19_MOUSE"
    assert uniprot_entry_name("P12345") is None
    assert uniprot_entry_name("sp|P12345") is None
    assert uniprot_entry_name("sp|P12345|") is None


@pytest.mark.parametrize(
    ("accession", "expected"),
    [
        ("Cont_Q7SIH1", True),
        ("cont_p05783", True),
        ("CONT_Q7SIH1", True),
        ("sp|Cont_Q7SIH1|A2MG_BOVIN", True),
        ("Sp|cOnT_P05783|K1C18_HUMAN", True),
        ("tr|Cont_Q7SIH1|A2MG_BOVIN", True),
        ("TR|CONT_P05783|K1C18_HUMAN", True),
        ("sp|CONTAM_P19001|CONTAM_K1C19_MOUSE", True),
        ("CONTAM_P02769", True),
        ("contam_p02769", True),
        ("P12345_CONTAM", True),
        ("sp|P19001|CONTAM_K1C19_MOUSE", True),
        (None, False),
        (pd.NA, False),
        ("", False),
        ("P12345", False),
        ("sp|P12345|PROT_HUMAN", False),
        ("CONTROL", False),
        ("CONTQ7SIH1", False),
        ("P_CONT_Q7SIH1", False),
        ("sp|P12345|CONT_DOMAIN", False),
        ("tr|P_CONT_Q7SIH1|PROT_HUMAN", False),
    ],
)
def test_is_contaminant_accession(accession, expected):
    """Recognize quantms contaminant markers without matching unrelated CONT text."""
    from qpx.converters.utils import is_contaminant_accession

    assert is_contaminant_accession(accession) is expected


@pytest.mark.parametrize(
    ("mapped", "members", "expected"),
    [
        (["P1", "P2"], ["P1", "P2"], False),  # its proteins are exactly its group, but P2 is also in [P2, P3]
        (["P1"], ["P1", "P2"], True),
        (["P1", "P9"], ["P1", "P2"], True),  # P9 is in no group
        (["P4"], ["P4"], False),  # a one-protein group that shares P4 with [P4, P5]
        (None, ["P1", "P2"], None),
        (["P1"], [], None),
    ],
)
def test_group_unique_keeps_groups_that_share_a_protein_apart(mapped, members, expected):
    """A protein in the peptide's group and in another group makes the peptide not specific to its group."""
    groups_of = protein_groups_of([["P1", "P2"], ["P2", "P3"], ["P4"], ["P4", "P5"]])
    assert group_unique(mapped, members, groups_of) is expected
