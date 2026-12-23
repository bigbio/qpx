"""Whether a DIA-NN precursor is specific to its protein group."""

from __future__ import annotations

from qpx.core.sql import sql_build, validate_identifier

# Whether each Protein.Group and Protein.Ids of the report makes a peptide specific to its group:
# no protein it maps to (Protein.Ids) belongs to another group the converted rows report.
# The groups are those of the target rows of every run, as the pg view's target groups, each keyed
# by its sorted members as the pg view writes it, so spellings of one group are one group. A protein
# is in another group when it is in more groups than its own membership of this one accounts for,
# so groups that share a protein stay apart.
_GROUP_SPECIFICITY_SQL = """
    CREATE OR REPLACE TABLE group_specificity AS
    WITH pairs AS (
        SELECT DISTINCT r.$pg_col AS pg, r.$ids_col AS ids,
            list_sort(list_distinct(list_filter(list_transform(string_split(r.$pg_col, ';'), lambda x: trim(x)),
                lambda x: x <> ''))) AS grp
        FROM report r
        WHERE r.$pg_col IS NOT NULL
          $row_filter
    ),
    members AS (
        SELECT DISTINCT grp, unnest(grp) AS acc FROM pairs
    ),
    groups_of AS (
        SELECT acc, count(*) AS n FROM members GROUP BY acc
    ),
    mapped AS (
        SELECT pg, ids, grp, trim(unnest(string_split(ids, ';'))) AS acc FROM pairs WHERE ids IS NOT NULL
    )
    SELECT p.pg, p.ids, NOT bool_or(coalesce(g.n, 0) > (m.acc IS NOT NULL)::INTEGER) AS is_group_unique
    FROM mapped p
    LEFT JOIN groups_of g ON g.acc = p.acc
    LEFT JOIN members m ON m.grp = p.grp AND m.acc = p.acc
    WHERE p.acc <> ''
    GROUP BY p.pg, p.ids
    """


def _ids_column(resolved: dict, report_cols: set[str]) -> str | None:
    """The report's ``Protein.Ids`` column, None without it."""
    ids_col = resolved.get("mp_accessions")
    return ids_col if ids_col in report_cols else None


def _mapped_column(resolved: dict, report_cols: set[str]) -> str:
    """``Protein.Ids``, else ``Protein.Group``: a peptide maps at least to the members of its group."""
    return _ids_column(resolved, report_cols) or resolved["pg_accessions"]


def build_group_specificity_sql(resolved: dict, report_cols: set[str], row_filter: str) -> str:
    """The statement registering ``group_specificity`` over the report rows *row_filter* keeps."""
    return sql_build(
        _GROUP_SPECIFICITY_SQL,
        pg_col=validate_identifier(resolved["pg_accessions"]),
        ids_col=validate_identifier(_mapped_column(resolved, report_cols)),
        row_filter=row_filter,
    )


def group_unique_select(resolved: dict, report_cols: set[str], members: str, decoy: str) -> str:
    """The target row's group specificity, limited to proven sharing without ``Protein.Ids``."""
    shared = " AND gs.is_group_unique IS FALSE" if _ids_column(resolved, report_cols) is None else ""
    return f"CASE WHEN NOT {decoy} AND len({members}) > 0{shared} THEN gs.is_group_unique END AS is_group_unique"


def specificity_selects(resolved: dict, report_cols: set[str], members: str, decoy: str) -> list[str]:
    """The ``unique`` and ``is_group_unique`` selects of a report row ``r`` whose group members are *members*.

    ``unique`` is a one-protein group of a peptide that maps to no other protein and to no protein of another
    group; without ``Protein.Ids``, it is false for a group of several proteins or one that another group holds,
    and otherwise unknown. ``Protein.Ids`` lists every protein the peptide maps to; DIA-NN's Proteotypic flag
    depends on the protein-grouping level (genes by default), so it stays a cv_param. A decoy maps to its parent's
    target proteins rather than to its ``DECOY_`` group, so the target groups do not decide its ``unique``, and its
    ``is_group_unique`` is null, as for a blank group. Without ``Protein.Ids``, a member shared with another
    converted target group proves ``is_group_unique`` false. Otherwise it is null.
    """
    single = f"len({members}) = 1 AND ({decoy} OR coalesce(gs.is_group_unique, true))"
    group_unique = group_unique_select(resolved, report_cols, members, decoy)
    ids_col = _ids_column(resolved, report_cols)
    if ids_col is None:
        shared = f"len({members}) > 1 OR NOT ({decoy} OR coalesce(gs.is_group_unique, true))"
        return [f'CASE WHEN len({members}) > 0 AND ({shared}) THEN false END AS "unique"', group_unique]
    ids = f"list_distinct(list_filter(list_transform(string_split(r.\"{ids_col}\", ';'), lambda x: trim(x)), lambda x: x <> ''))"
    single += f" AND len({ids}) = 1"
    return [
        f'CASE WHEN len({members}) > 0 THEN {single} END AS "unique"',
        group_unique,
    ]


def group_join_sql(resolved: dict, report_cols: set[str]) -> str:
    """The join of ``group_specificity`` into a report query."""
    return sql_build(
        "LEFT JOIN group_specificity gs ON gs.pg = r.$pg_col AND gs.ids = r.$ids_col",
        pg_col=validate_identifier(resolved["pg_accessions"]),
        ids_col=validate_identifier(_mapped_column(resolved, report_cols)),
    )
