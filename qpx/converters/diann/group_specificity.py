"""Whether a DIA-NN precursor is specific to its protein group, for feature.is_group_unique."""

from __future__ import annotations

from qpx.core.sql import sql_build, validate_identifier

# Whether each Protein.Group and Protein.Ids of the report makes a peptide specific to its group:
# no protein it maps to (Protein.Ids) belongs to another group the converted rows report.
# The groups are those of the target rows of every run, as the pg view's target groups.
_GROUP_SPECIFICITY_SQL = """
    CREATE OR REPLACE TABLE group_specificity AS
    WITH pairs AS (
        SELECT DISTINCT r.$pg_col AS pg, r.$ids_col AS ids
        FROM report r
        WHERE r.$pg_col IS NOT NULL
          $row_filter
    ),
    members AS (
        SELECT DISTINCT pg, trim(unnest(string_split(pg, ';'))) AS acc FROM pairs
    ),
    grouped AS (
        SELECT DISTINCT acc FROM members WHERE acc <> ''
    ),
    mapped AS (
        SELECT pg, ids, trim(unnest(string_split(ids, ';'))) AS acc FROM pairs WHERE ids IS NOT NULL
    )
    SELECT p.pg, p.ids, NOT bool_or(g.acc IS NOT NULL AND m.acc IS NULL) AS is_group_unique
    FROM mapped p
    LEFT JOIN grouped g ON g.acc = p.acc
    LEFT JOIN members m ON m.pg = p.pg AND m.acc = p.acc
    WHERE p.acc <> ''
    GROUP BY p.pg, p.ids
    """


def _ids_column(resolved: dict, report_cols: set[str]) -> str | None:
    """The report's ``Protein.Ids`` column, None without it."""
    ids_col = resolved.get("mp_accessions")
    return ids_col if ids_col in report_cols else None


def build_group_specificity_sql(resolved: dict, report_cols: set[str], row_filter: str) -> str | None:
    """The statement registering ``group_specificity`` over the report rows *row_filter* keeps; None without ``Protein.Ids``."""
    ids_col = _ids_column(resolved, report_cols)
    if ids_col is None:
        return None
    return sql_build(
        _GROUP_SPECIFICITY_SQL,
        pg_col=validate_identifier(resolved["pg_accessions"]),
        ids_col=validate_identifier(ids_col),
        row_filter=row_filter,
    )


def group_unique_select(resolved: dict, report_cols: set[str], members: str, decoy: str) -> str:
    """The ``is_group_unique`` select of a report row ``r`` whose group members are *members*.

    Null without ``Protein.Ids``, for a blank group and for a decoy, which maps to its parent's
    target proteins rather than to its ``DECOY_`` group.
    """
    if _ids_column(resolved, report_cols) is None:
        return "NULL::BOOLEAN AS is_group_unique"
    return f"CASE WHEN NOT {decoy} AND len({members}) > 0 THEN gs.is_group_unique END AS is_group_unique"


def group_join_sql(resolved: dict, report_cols: set[str]) -> str:
    """The join of ``group_specificity`` into a report query, empty without ``Protein.Ids``."""
    ids_col = _ids_column(resolved, report_cols)
    if ids_col is None:
        return ""
    return sql_build(
        "LEFT JOIN group_specificity gs ON gs.pg = r.$pg_col AND gs.ids = r.$ids_col",
        pg_col=validate_identifier(resolved["pg_accessions"]),
        ids_col=validate_identifier(ids_col),
    )
