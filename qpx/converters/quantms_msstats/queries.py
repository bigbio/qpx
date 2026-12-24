"""SQL for normalized QuantMS MSstats rows."""

_NORMALIZED_SQL = """
            CREATE OR REPLACE TEMP TABLE _normalized AS
            -- Only the columns that are read, under names of their own: the input may have any other column.
            WITH msstats AS (
                SELECT $protein AS protein, $peptide AS peptide, $charge AS charge, $intensity AS intensity,
                       $run AS run, $reference AS reference, $channel AS channel, $rt AS rt
                FROM _msstats_input
            ),
            -- reference_name in a step of its own: beside run_name, which uses it, DuckDB works it out twice for every row.
            referenced AS (SELECT *, $reference_name AS reference_name FROM msstats),
            -- Beside a Reference, a number is the run's number in MSstats, not the name of a file such as 7.raw.
            names AS (
                SELECT *, CASE WHEN regexp_full_match(run, '$run_number') AND reference_name <> '' THEN NULL
                               ELSE $run_name END AS run_name
                FROM referenced
            ),
            -- The run of each name: of the name as it stands, else before an extension.
            named AS (
                SELECT i.*,
                       NULLIF(CASE WHEN rb.name IS NULL THEN rf.file ELSE rb.bare END, '') AS reference_file,
                       NULLIF(CASE WHEN ub.name IS NULL THEN uf.file ELSE ub.bare END, '') AS run_file
                FROM names i
                LEFT JOIN _run_names rb ON rb.name = i.reference_name
                LEFT JOIN _run_names rf ON rf.name = regexp_extract(i.reference_name, '$before_extension', 1)
                LEFT JOIN _run_names ub ON ub.name = i.run_name
                LEFT JOIN _run_names uf ON uf.name = regexp_extract(i.run_name, '$before_extension', 1)
            )
            SELECT trim(m.protein) AS protein_raw,
                   trim(m.peptide) AS peptide_raw,
                   p.sequence,
                   p.peptidoform,
                   TRY_CAST(m.charge AS SMALLINT) AS charge,
                   COALESCE(m.reference_file, m.run_file) AS run_file_name,
                   m.reference_file,
                   m.run_file,
                   TRY_CAST(m.intensity AS FLOAT) AS intensity,
                   TRY_CAST(m.rt AS FLOAT) AS rt,
                   TRY_CAST(regexp_extract(m.reference, '(?i)scan=([0-9]+)', 1) AS INTEGER) AS scan_number,
                   m.reference AS reference_raw,
                   $label_expr AS intensity_label,
                   $order_expr AS channel_order,
                   count(DISTINCT g.protein_group) OVER (PARTITION BY p.sequence) = 1
                     AND g.protein_count = 1 AS is_unique,
                   -- A peptide under several protein groups, told apart by their accessions however ProteinName
                   -- writes them, is shared; one group's name does not say whether the peptide maps to proteins
                   -- of other groups, so it leaves the flag unknown.
                   CASE WHEN count(DISTINCT g.protein_group)
                     OVER (PARTITION BY p.sequence) > 1 THEN false END AS is_group_unique
            FROM named m
            LEFT JOIN _peptide_lookup p ON p.peptide_raw = trim(m.peptide)
            LEFT JOIN _protein_lookup g ON g.protein_raw = trim(m.protein)
            $channel_join
            """
