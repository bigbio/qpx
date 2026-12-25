"""Shared base adapter for CDAP converters.

Centralises helpers reused across :class:`CdapPsmAdapter`,
:class:`CdapFeatureAdapter`, and :class:`CdapPgAdapter`:

    * Loading every ``*.psm`` file inside a study directory into one DuckDB
      table while tolerating per-file optional-column differences.
    * Reporter-ion channel auto-detection from a study's column header.
    * Parsing CDAP's ``ACC(pre=X,post=Y);...`` protein notation.
"""

from __future__ import annotations

import math
import re
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.base import BaseConverter
from qpx.converters.cdap.constants import (
    CHANNEL_DEFS,
    DECOY_PREFIX,
)
from qpx.converters.cdap.peptidoform import cdap_to_proforma, strip_label_tags
from qpx.converters.columnar import BatchColumns, by_distinct, taken
from qpx.converters.ptm import compute_precursor_mz, from_proforma
from qpx.core.files import run_file_stem
from qpx.core.sql import literal_path, sql_build, validate_table

# CDAP protein cell format: ``ACC(pre=X,post=Y)`` -- pre/post are flanking
# residues used for digestion/peptide-position context.  The accession can
# contain pipes, dots, and underscores so we capture greedy up to the opening
# parenthesis (Ensembl entries use ``ENSP|ENST|ENSG|SYMBOL``).
_PROTEIN_TOKEN_RE = re.compile(r"^(.+?)\(pre=([^,]+),post=([^)]+)\)$")

# Channel header detection: token must start with one of the known prefixes.
_CHANNEL_PREFIX_RE = re.compile(r"^(?:TMT\d+|TMTXX|iTRAQ)")

# The fields that the peptide and charge of a PSM or feature give, in the order CdapBaseAdapter._peptide gives them.
PEPTIDE_FIELDS = ("sequence", "peptidoform", "modifications", "charge", "calculated_mz")


class CdapBaseAdapter(BaseConverter):
    """Base adapter with CDAP-specific loading and parsing utilities."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        # A study's PSMs are loaded, and written, in the order of its files and of their lines.
        self._conn.execute("SET preserve_insertion_order=true")
        # Per-conversion memos: a study repeats each peptide over many rows and
        # has more distinct peptides than the shared parser caches hold.
        self._identities: dict[str, tuple[str, str, object] | None] = {}
        self._precursor_mzs: dict[tuple[str, int], float | None] = {}

    # ------------------------------------------------------------------
    # Loading: many *.psm files -> single DuckDB table
    # ------------------------------------------------------------------

    def _load_psm_directory(self, psm_dir: str, table_name: str = "psm") -> int:
        """Load every ``*.psm`` file in *psm_dir* into a DuckDB table.

        Uses ``union_by_name=true`` so studies with optional columns
        (``PhosphoRSPeptide``, ``nPhospho``, ``FullyLocalized``) merge cleanly
        with files that omit them.  Returns the loaded row count.

        When a shared DuckDB connection is used, the table may already exist
        from a prior adapter; in that case we skip the reload and just log.
        """
        tbl = validate_table(table_name)
        count_sql = sql_build("SELECT COUNT(*) FROM $tbl", tbl=tbl)

        if self._table_exists(table_name):
            count = self._conn.execute(count_sql).fetchall()[0][0]
            self.logger.info("Reusing %d CDAP PSM rows already in '%s'", count, table_name)
            return count

        psm_dir = str(Path(psm_dir).resolve())
        pattern = f"{literal_path(psm_dir)}/*.psm"
        self._conn.execute(
            sql_build(
                "CREATE OR REPLACE TABLE $tbl AS "
                "SELECT * FROM read_csv($1, delim='\\t', header=true, "
                "auto_detect=true, null_padding=true, union_by_name=true, "
                "ignore_errors=false, sample_size=-1)",
                tbl=tbl,
            ),
            [pattern],
        )
        count = self._conn.execute(count_sql).fetchall()[0][0]
        self.logger.info("Loaded %d CDAP PSM rows from %s", count, psm_dir)
        return count

    # ------------------------------------------------------------------
    # Channel auto-detection from a study's column header
    # ------------------------------------------------------------------

    def _detect_channels(self, columns: Iterable[str]) -> tuple[list[str], str]:
        """Identify reporter-ion data channels present in *columns*.

        Returns a ``(channel_columns, experiment_type)`` tuple where
        ``experiment_type`` is one of ``"TMT10"``, ``"TMT11"``, ``"TMT18"``,
        ``"iTRAQ4"``, or ``"LFQ"`` (no reporter channels detected).
        """
        col_set = set(columns)
        # Walk the known channel definitions in mass-ascending order so that
        # the returned list preserves the canonical layout that downstream
        # consumers (SDRF resolution, intensity aggregation) rely on.
        for prefix, channel_list in CHANNEL_DEFS.items():
            present = [c for c in channel_list if c in col_set]
            if present and prefix != "TMTXX":
                # If a TMT11 study has TMTXX-132N/C as well, append them.
                if prefix == "TMT11":
                    present.extend(c for c in CHANNEL_DEFS["TMTXX"] if c in col_set)
                return present, prefix
        return [], "LFQ"

    # ------------------------------------------------------------------
    # Value parsers (protein)
    # ------------------------------------------------------------------

    @staticmethod
    @lru_cache(maxsize=100_000)
    def _parse_protein_text(text: str) -> tuple[list[dict], bool]:
        """Parse a non-empty CDAP protein cell into ``(records, is_decoy)``.

        Bounded LRU cache: the same protein cell string recurs across many PSMs
        in a study, but the cache must stay bounded so long-lived / multi-study
        runs do not accumulate memory without limit.
        """
        records: list[dict] = []
        decoy_flags: list[bool] = []
        for token in text.split(";"):
            token = token.strip()
            if not token:
                continue
            match = _PROTEIN_TOKEN_RE.match(token)
            if match:
                accession, pre, post = match.group(1), match.group(2), match.group(3)
            else:
                # Fall back to the raw token (no flanking residue annotation).
                accession, pre, post = token, None, None
            decoy_flags.append(accession.startswith(DECOY_PREFIX))
            records.append({"accession": accession, "pre": pre, "post": post})

        is_decoy = bool(records) and all(decoy_flags)
        return records, is_decoy

    @classmethod
    def parse_protein_cell(cls, cell: object) -> tuple[list[dict], bool]:
        """Parse CDAP ``Protein`` cell into protein records + decoy flag.

        Returns ``(records, is_decoy)`` where ``records`` is a list of
        ``{"accession": str, "pre": str|None, "post": str|None}`` and
        ``is_decoy`` is True only when *every* listed accession carries the
        :data:`DECOY_PREFIX`.  Parsing of non-empty cells is memoised via a
        bounded LRU cache (see :meth:`_parse_protein_text`).
        """
        if cell is None:
            return [], False
        text = str(cell).strip()
        if not text:
            return [], False
        return cls._parse_protein_text(text)

    @staticmethod
    def strip_run_extension(filename: object) -> str:
        """Return the run stem without its acquisition-file suffix."""
        return "" if filename is None else run_file_stem(filename)

    # ------------------------------------------------------------------
    # Shared peptide identity parsing
    # ------------------------------------------------------------------

    def _parse_peptide_identity(self, row: dict) -> tuple[str, str, object] | None:
        """Parse peptide_raw from *row*, returning (sequence, peptidoform, modifications).

        Returns ``None`` if the row should be skipped (empty/invalid peptide).
        Each distinct peptide string is parsed once per conversion.
        """
        peptide_raw = row.get("peptide_raw")
        if not isinstance(peptide_raw, str) or not peptide_raw:
            return None
        if peptide_raw not in self._identities:
            sequence = strip_label_tags(peptide_raw)
            if not sequence:
                self._identities[peptide_raw] = None
            else:
                peptidoform = cdap_to_proforma(peptide_raw)
                _, modifications = from_proforma(peptidoform, sequence) if peptidoform else (peptidoform, None)
                self._identities[peptide_raw] = (sequence, peptidoform, modifications)
        return self._identities[peptide_raw]

    def _peptide(self, row: dict) -> Optional[tuple]:
        """The PEPTIDE_FIELDS of a row's ``peptide_raw`` and ``charge``; None without a peptide."""
        identity = self._parse_peptide_identity(row)
        if identity is None:
            return None
        charge = int_or_zero(row.get("charge"))
        # ``calculated_mz`` is a THEORETICAL mass. When the peptidoform carries
        # an unparseable token (e.g. a name without a known mass), keep it NULL
        # rather than falling back to a measured precursor m/z, which would
        # silently corrupt the theoretical-mass semantics (bigbio/qpx#250).
        calculated_mz = self._calculated_mz(identity[1], charge)
        return (*identity, charge, None if calculated_mz is None else float(calculated_mz))

    def _peptide_columns(self, batch: pa.RecordBatch, schema: pa.Schema, row_label: str) -> Optional[BatchColumns]:
        """The columns on *schema* of the rows of *batch* with a peptide, holding its PEPTIDE_FIELDS; None when no row has one.

        The columns keep those rows as their ``batch``.
        """
        found = self._kept_rows(batch, [(["peptide_raw", "charge"], self._peptide)], row_label)
        if found is None:
            return None
        batch, [(peptides, peptide_values)] = found
        columns = BatchColumns(batch, schema)
        for position, field in enumerate(PEPTIDE_FIELDS):
            columns[field] = taken([value[position] for value in peptide_values], peptides, columns.types[field])
        self._track_scores([{"modifications": value[2]} for value in peptide_values])
        return columns

    def _calculated_mz(self, peptidoform: str, charge: int) -> float | None:
        """Theoretical precursor m/z, computed once per (peptidoform, charge) per conversion."""
        if not peptidoform or not charge:
            return None
        key = (peptidoform, charge)
        if key not in self._precursor_mzs:
            self._precursor_mzs[key] = compute_precursor_mz(peptidoform, charge)
        return self._precursor_mzs[key]


def int_or_zero(value) -> int:
    """Return *value* as int if valid, otherwise ``0``."""
    if value is None:
        return 0
    try:
        f = float(value)
    except (TypeError, ValueError):
        return 0
    if math.isnan(f):
        return 0
    return int(f)


def scan_lists(batch: pa.RecordBatch, name: str, kind: pa.ListType) -> pa.Array:
    """``[scan]`` for each row whose *name* column holds a scan number other than 0, else an empty list.

    A number is read as :func:`int_or_zero` reads it.
    """
    column = batch.column(name)
    if pa.types.is_integer(column.type):
        values = pc.fill_null(column, 0).to_numpy(zero_copy_only=False)
    else:
        scans, numbers = by_distinct(batch, [name], lambda row: int_or_zero(row[name]))
        values = np.array(numbers, dtype=np.int64)[scans]
    scanned = values != 0
    offsets = pa.array(np.concatenate([[0], np.cumsum(scanned)]), type=pa.int32())
    return pa.ListArray.from_arrays(offsets, pa.array(values[scanned]).cast(kind.value_type), type=kind)
