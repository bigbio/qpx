"""Feature data structure — quantified peptide features per MS run."""

from __future__ import annotations

from typing import TYPE_CHECKING

from qpx.core.convert import QueryResult
from qpx.core.data.base import BaseStructure
from qpx.core.data.loader import load_schema
from qpx.core.query import _escape_sql_string
from qpx.core.sample_sql import feature_sample_ctes
from qpx.core.sql import sql_build

FeatureSchema = load_schema("feature")

if TYPE_CHECKING:
    from qpx.dataset import Dataset


def pg_softlink(feature: str, pg: str) -> str:
    """The feature->pg softlink of Dataset.link_feature_pg() as a join condition on the aliases *feature* and *pg*.

    The same members, the feature's run among the pg row's grouped_runs, and a label the feature carries.
    """
    return (
        f"list_sort(list_distinct(list_transform({feature}.pg_accessions, lambda x: x.accession)))"
        f" = list_sort(list_distinct({pg}.pg_accessions))"
        f" AND list_contains({pg}.grouped_runs, {feature}.run_file_name)"
        f" AND len(list_filter({feature}.intensities, lambda i: i.label IS NOT DISTINCT FROM {pg}.label)) > 0"
    )


class Feature(BaseStructure):
    """Quantified peptide features per MS run."""

    _schema_class = FeatureSchema

    def join(self, other: BaseStructure, on: str | None = None) -> Feature:
        """Join; without *on*, a pg view joins on the feature->pg softlink."""
        if on is None and other.view_name() == "pg":
            return self._join_where(other, pg_softlink("a", "b"))
        return super().join(other, on=on)

    @classmethod
    def from_file(cls, path, **engine_kwargs) -> Feature:
        """Open a standalone feature.parquet file, guarding the pre-1.0 ``channel`` layout."""
        from qpx.version import check_feature_file_compatible

        check_feature_file_compatible(path)
        return super().from_file(path, **engine_kwargs)

    def unique_proteins(self) -> list[str]:
        """Get all unique anchor proteins."""
        stmt = sql_build("SELECT DISTINCT anchor_protein FROM $src", src=self._query.source)
        result = self._engine.execute(stmt)
        return [row[0] for row in result.fetchall()]

    def by_protein(self, protein: str) -> Feature:
        """Filter features by anchor protein: those of every group the protein leads."""
        return self.filter(f"anchor_protein = '{_escape_sql_string(protein)}'")

    def by_group(self, accessions: list[str]) -> Feature:
        """Filter to the features of the protein group whose membership is exactly ``accessions``, in any order."""
        members = ", ".join(f"'{_escape_sql_string(accession)}'" for accession in accessions)
        return self.filter(
            f"list_sort(list_distinct(list_transform(pg_accessions, lambda x: x.accession))) = list_sort(list_distinct([{members}]))"
        )

    def by_run(self, run_file_name: str) -> Feature:
        """Filter features by run file."""
        return self.filter(f"run_file_name = '{_escape_sql_string(run_file_name)}'")

    def confident(self, max_qvalue: float = 0.01) -> Feature:
        """Filter to target features at or below a run-level precursor q-value, else their peptide q-value."""
        qvalues = ", ".join(self._column_or_null(name) for name in ("precursor_qvalue", "peptide_qvalue"))
        return self.filter(f"is_decoy = false AND COALESCE({qvalues}) <= {float(max_qvalue)}")

    def peptide_intensities(self) -> QueryResult:
        """
        Flatten intensities: one row per (peptide, label, intensity).
        Useful for downstream analysis and plotting.
        """
        # UNNEST stays in the select list: a filter on a lateral UNNEST, as QueryResult.filter() adds, runs several times slower.
        stmt = sql_build(
            """SELECT sequence, peptidoform, charge, anchor_protein,
               run_file_name, i.label, i.intensity
        FROM (
            SELECT sequence, peptidoform, charge, anchor_protein, run_file_name, UNNEST(intensities) AS i
            FROM $src
        )""",
            src=self._query.source,
        )
        return QueryResult(self._engine.connection, stmt)

    def intensities_wide(self, labels: list[str] | None = None) -> QueryResult:
        """One row per feature with one intensity column per label; *labels* picks the columns, default all."""
        if labels is None:
            stmt = sql_build(
                "SELECT DISTINCT i.label FROM (SELECT UNNEST(intensities) AS i FROM $src) WHERE i.label IS NOT NULL ORDER BY 1",
                src=self._query.source,
            )
            labels = [row[0] for row in self._engine.execute(stmt).fetchall()]
        columns = "".join(
            f""", MAX(i.intensity) FILTER (WHERE i.label = '{_escape_sql_string(label)}') AS "{label.replace('"', '""')}\""""
            for label in labels
        )
        stmt = sql_build(
            "SELECT feature_id, peptidoform, charge, anchor_protein, run_file_name$columns "
            "FROM (SELECT feature_id, peptidoform, charge, anchor_protein, run_file_name, UNNEST(intensities) AS i FROM $src) "
            "GROUP BY feature_id, peptidoform, charge, anchor_protein, run_file_name",
            src=self._query.source,
            columns=columns,
        )
        return QueryResult(self._engine.connection, stmt)

    def for_quantification(self, dataset: Dataset) -> QueryResult:
        """
        Return feature intensities in long format with sample metadata,
        ready for downstream quantification tools.

        Returns one row per (peptidoform, charge, protein, sample, label)
        with columns: sequence, peptidoform, charge, anchor_protein,
        sample_accession, label, intensity, run_file_name,
        biological_replicate, fraction.
        """
        # fraction is an optional run column: an absent one reads as null.
        fraction = self._engine.optional_columns("run", "r", ("fraction",))
        ctes = feature_sample_ctes(
            ("sequence", "peptidoform", "charge", "anchor_protein"),
            source=self._query.source,
            run_extra=(", " + fraction, ", fraction"),
        )
        stmt = (
            ctes
            + """
        SELECT sequence, peptidoform, charge, anchor_protein,
               sample_accession, sample_label AS label, intensity,
               run_file_name, biological_replicate, fraction
        FROM feature_samples"""
        )
        return QueryResult(self._engine.connection, stmt)
