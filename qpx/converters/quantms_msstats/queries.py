"""SQL for normalized QuantMS MSstats rows."""

_NORMALIZED_SQL = """
            CREATE OR REPLACE TEMP TABLE _normalized AS
            SELECT trim(CAST(m.$protein AS VARCHAR)) AS protein_raw,
                   trim(CAST(m.$peptide AS VARCHAR)) AS peptide_raw,
                   p.sequence,
                   p.peptidoform,
                   TRY_CAST(m.$charge AS SMALLINT) AS charge,
                   COALESCE(rr.run_file_name, ru.run_file_name) AS run_file_name,
                   rr.run_file_name AS reference_file,
                   ru.run_file_name AS run_file,
                   TRY_CAST(m.$intensity AS FLOAT) AS intensity,
                   $rt_expr AS rt,
                   $scan_expr AS scan_number,
                   $reference_expr AS reference_raw,
                   $label_expr AS intensity_label,
                   $order_expr AS channel_order,
                   count(DISTINCT g.protein_group) OVER (PARTITION BY p.sequence) = 1
                     AND g.protein_count = 1 AS is_unique,
                   -- A peptide under several protein groups, told apart by their accessions however ProteinName
                   -- writes them, is shared; one group's name does not say whether the peptide maps to proteins
                   -- of other groups, so it leaves the flag unknown.
                   CASE WHEN count(DISTINCT g.protein_group)
                     OVER (PARTITION BY p.sequence) > 1 THEN false END AS is_group_unique
            FROM _msstats_input m
            LEFT JOIN _run_aliases rr ON rr.alias_key = $reference_key
            LEFT JOIN _run_aliases ru ON ru.alias_key = $run_key
            LEFT JOIN _peptide_lookup p
              ON p.peptide_raw = trim(CAST(m.$peptide AS VARCHAR))
            LEFT JOIN _protein_lookup g
              ON g.protein_raw = trim(CAST(m.$protein AS VARCHAR))
            $channel_join
            """
