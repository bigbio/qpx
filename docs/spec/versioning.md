# Versioning

QPX uses a simple versioning scheme to track specification changes and ensure that tools can correctly interpret files produced by different versions of the format.

## Version Format

QPX versions follow a **`{major}.{minor}`** format -- for example, **1.0**.

This is a two-component scheme without patch numbers. The version applies to the entire QPX specification, not to individual views.

## Rules

- **Major releases** (`X.0`): Reserved for large-scale, backward-incompatible restructuring of the data model once the format is declared stable.
- **Minor updates** (`1.X`): The active line of development while the format stabilises. Minor updates normally add backward-compatible fields, views, or metadata keys, but **may also carry backward-incompatible changes** (removing or renaming a field, changing a field type) during the pre-2.0 stabilisation period. Every such change is called out in the [changelog](#changelog) below, and tools should check the `qpx_version` in the file footer and consult the changelog rather than assuming minor updates are always compatible.

!!! warning "Pre-2.0 stabilisation"
    While QPX is on the `1.x` line the specification is still stabilising, so a
    minor release may change the data model in a backward-incompatible way. Pin
    the `qpx_version` you target and read the changelog before upgrading. Once the
    format is declared stable the strict "minor = additive only" rule takes over
    and breaking changes move to a major (`2.0`) release.

!!! note
    QPX does not use patch versions. Bug fixes to the specification text that do not change the data model are tracked in the documentation changelog but do not increment the version number.

## Version in Files

All serialized QPX views (PSM, Feature, PG, MZ, and the other Parquet and AnnData files) include a `qpx_version` field in their file-level metadata identifying which version of the QPX specification generated the file. In Parquet files it is a key-value pair in the file footer; in AnnData (`.h5ad`) and MuData (`.h5mu`) files it is stored under `uns`. Files written by the qpx 1.0.x releases carry the package version instead, such as `1.0.2`; readers compare the first two components only, so such a file is specification 1.0. Peptide- and protein-level summaries are derived [API views](views.md) computed on demand from these files, not standalone serialized files.

```python
import pyarrow.parquet as pq

# Writing a file with version metadata
metadata = {"qpx_version": "1.5"}
```

!!! tip "Reading the version from a file"
    ```python
    import pyarrow.parquet as pq

    parquet_file = pq.ParquetFile("experiment.psm.parquet")
    schema_metadata = parquet_file.schema_arrow.metadata
    qpx_version = schema_metadata.get(b"qpx_version", b"unknown").decode()
    print(f"QPX version: {qpx_version}")
    ```

## Current Version

The current QPX specification version is **1.5**.

qpx 1.4.0 writes specification 1.4, which includes the changes of 1.3; no release writes specification 1.3 alone. qpx 1.3.0 writes specification 1.2.

This version defines the core serialized views (`psm`, `feature`, `pg`, `mz`), the top-down views (`prsm` and `proteoform_composition`), the derived [API views](views.md) computed on demand, the expression views (Absolute, Differential), and the metadata views (`dataset`, `sample`, `run`, `ontology`, `provenance`). See the [view overview](index.md) for the full list.

### Changelog

- **1.5** (backward-compatible): `feature` adds the optional `is_group_unique`,
  true when the peptide maps to no protein of another protein group of the
  dataset. `unique` is true only for a group of one protein, so it cannot tell a
  peptide specific to a group of several proteins from a shared one;
  `is_group_unique` can. It is null where the producer's output shows neither
  every protein the peptide maps to nor that the peptide belongs to its group alone,
  unless a protein it is known to map to belongs to another group. `unique` now means specific to one protein: the
  peptide maps to that protein alone, which forms its group and no other group
  holds, and it is null where the producer's output does not show which proteins
  the peptide maps to and neither its group nor the proteins it is known to map to
  rule specificity out. Nothing is removed or retyped, so 1.4 files are
  valid 1.5 files, but their `unique` keeps the 1.4 definition, under which converters did not check
  whether another group also holds the one protein of a group. `qpxc migrate` does not recompute it but
  [states the definition](#unique-in-rewritten-files) in the footer; convert the producer's output again for
  the 1.5 value.
- **1.4** (backward-compatible): adds the [prsm](prsm.md) and
  [proteoform_composition](proteoform-composition.md) views for top-down proteomics, and the
  `alteration` and `mass_shift` shared struct types they use. A `prsm` row
  reports one proteoform-spectrum match; a `proteoform_composition` row reports one
  intact proteoform per quantification unit, with a proteoform-level q-value.
  `prsm.proteoform_composition_id` names the `proteoform_composition` row of the
  PrSM's run and label, derived from the proteoform's composition (protein,
  termini and modifications) and quantification unit (`grouped_runs`, `label`),
  so localisation ranges — in `mass_shifts` — do not split a proteoform while
  disjoint run groups and channels stay one row per unit. A `prsm` row's own
  identity is its run, scan, `peptidoform` and charge, as `psm`, so co-isolated
  positional isomers are separate rows. `prsm` also carries the precursor m/z
  (`observed_mz`, `calculated_mz`), the deconvoluted mass and its confidence
  (`precursor_mass_qscore`, `precursor_snr`, `proteoform_mass_source`), the
  five-level `proteoform_level`, `modification_candidates`, and
  `termini_determined` with nullable termini (`protein_start`/`protein_end`,
  `precursor_mass`); `mass_shift.fragment_count` states the fragment support of
  a localisation. The optional `mz_array`/`intensity_array` of the spectrum
  (declared by the `spectrum_content` footer) and the optional
  `charge_array`/`ion_type_array` of its annotated fragments stay available.
  `pg` adds the optional `anchor_run`, the first run of `grouped_runs`, which
  the writer fills. `sample` adds optional `<characteristic>_accession` columns
  (`organism_accession`, `cell_line_accession`, …) with the SDRF `AC=`
  accessions. A characteristic holds the term's name where conversions
  before 1.4 kept `NT=…;AC=…` as the SDRF gave it. Readers that parse the old
  string must read the name and accession from the two columns. The
  `cellosaurus_accession` extension column becomes `cell_line_accession`
  ([Migrating](#migrating-without-re-converting)). Nothing is removed or
  retyped, so 1.3 files are valid 1.4 files.
- **1.3** (backward-incompatible for identities):
    - **New views.** The [protein](protein.md) view holds sequence database
      annotations by accession. The [xic](xic.md) view holds extracted-ion
      chromatogram traces.
    - **Canonical peptidoform.** Every producer writes the
      [canonical form](peptidoform.md#canonical-form): fixed modifications and
      labels inline, `UNIMOD:n` accessions in upper case, and signed
      four-decimal mass shifts instead of `CHEMMOD:`. `calculated_mz` is the
      theoretical m/z of that peptidoform. `feature_id` and `psm_id` hash the
      peptidoform, so they change wherever a 1.2 producer left fixed
      modifications out (MaxQuant) or spelled a modification differently.
      A mass shift of unknown position is written `[+129.0804]?PEPTIDE`.
      Re-convert from the source files.
    - **Missing values.** An `intensities` entry may have a null `intensity`:
      the feature was identified in that label but not quantified
      ([Intensities](intensities.md#missing-values)). `psm.observed_mz` is
      nullable. `feature.unique` has one definition: a peptide of a one-protein
      group that maps to no other group.
    - **Scan values.** A `scan` value that is not an acquisition scan number
      must be declared with [`scan_format`](scan.md#the-scan_format-metadata-field).
    - **Cross-links.** `xl_type` adds `noncovalent`, whose `donor_position` is
      null. `donor_position` and `acceptor_position` are the sites on the alpha
      peptide and its partner.
    - **Search results.** `psm.pass_threshold` is an optional boolean.
    - **MS1 labels.** SILAC, dimethyl and mTRAQ multiplets have a normative
      encoding ([MS1 labels](intensities.md#ms1-labels-silac-dimethyl-mtraq)):
      one feature row per multiplet, with the lightest partner's peptidoform
      and one `intensities` entry per channel label, the optional
      `feature.identified_labels` and `psm.label`, labelled PSM peptidoforms,
      and `ratio_<num>_<den>` ratios on the numerator label.
    - **Value ranges.** The YAML schemas declare `minimum` and `maximum` for
      q-values and posterior error probabilities (0 to 1), sequence coverage
      (0 to 100) and primary intensities (at least 0); NaN and infinite values
      are outside every range.
    - **Identity composites.** One identity composite value names one row
      identity, also for producer-supplied ids.
    - **Row identity.** The PSM composite is `[run_file_name, scan, peptidoform,
      charge]`, the order agreed in #229, so every derived `psm_id` changes and
      equals the id OpenMS writes for the same row. The hash is specified with
      test vectors, and footers state `identity_hash_version` and `identity_source`
      ([Row Identity](identity.md)). `dataset.analysis_id` is new.
    - **Struct lists.** Selected converters store `additional_scores` and
      `cv_params` as fixed structs. The footer key `qpx.struct_lists` declares
      their layouts, which QPX uses to restore the logical lists
      ([Struct lists](serialization.md#struct-lists)).
    - **Fragment view.** The optional [fragment](fragment.md) view holds the
      fragment-level quantities of DIA tools. A row has no id of its own: its
      key is `feature_id`, `label`, `ion_type`, `fragment_charge`,
      `neutral_loss` and `fragment_index`.
- **1.2** (backward-compatible): adds the [site](site.md) and
  [proteoform](proteoform.md) views, the optional `modification_candidates` column
  of the PSM and Feature views ([Modifications](modifications.md)) and the optional
  `sequence_edits` column of the pepmap view ([Sequence Edits](sequence-edits.md)).
  Run, MZ and PSM files may leave out the columns the specification does not
  require, and `mz.ion_injection_time` may be null. Nothing is removed or retyped,
  so 1.1 files are valid 1.2 files.
- **1.1.6** (on-disk spec version stays `1.1`, backward-incompatible for `mz`):
  `mz.scan` changes from `int32` to `list<int32>`, like `psm.scan` and
  `feature.scan`. Re-convert mz files.
- **1.1.2** (on-disk spec version stays `1.1`): two related fixes to identity
  handling.
    - **PG identity now keys on full group membership** (backward-incompatible for
      `pg_id` values): the PG schema-default `identity_composite` changed from
      `[anchor_protein, grouped_runs, label]` to
      `[pg_accessions, grouped_runs, label]`. Keying on only the group **leader**
      (`anchor_protein`) gave two genuinely distinct protein groups that share a
      leading protein the **same** `pg_id`, and split a single group with
      inconsistent per-precursor annotations into duplicate-identity rows. The
      identity now hashes the full `pg_accessions` membership (order-independently,
      like `grouped_runs`), so distinct groups get distinct ids. `anchor_protein`
      remains a descriptive field.
    - **Duplicate primary keys on the write/convert path are now a warning, not a
      hard error.** While the format stabilises, writers and converters persist
      source data as-produced and log a warning on a duplicate identity id rather
      than crashing (a duplicate usually signals a converter identity bug worth
      investigating). A **NULL primary key remains a fatal error**, and
      `qpxc validate` (the audit/CI path, which always validates strictly) and
      `Dataset.validate(strict=True)` still report a duplicate primary key as an
      **error**; `Dataset.validate()` reports it as a warning.
    - **No in-place migration.** These changes affect derived `pg_id` values and
      identity handling; regenerate qpx files by **re-converting from the original
      source files** — there is no on-disk migration.
    - This release changed `pg_id` under the same `qpx_version`, which only the
      footer's `identity_composite` reveals. Later changes to the derivation move
      the specification version ([Row Identity](identity.md#changes-to-the-derivation)).
- **1.1** (backward-incompatible, pre-2.0 stabilisation): the PG view now keys on
  `grouped_runs` (`list<string>`) instead of the scalar `run_file_name`. A
  protein-group quantity applies to the set of raw files (fractions) aggregated
  into one quantification unit, not a single file; the sample is resolved via
  `(any file in grouped_runs, label) -> run.samples[]`. This removes and retypes
  a field, so files written by 1.1 are **not** readable by strict 1.0 tooling —
  shipped as a minor under the pre-2.0 stabilisation rule above. The PG
  `intensities` list (`list<struct<label,intensity>>`) is also **flattened** into
  scalar `label` + `intensity` columns — one row per label. `label` participates
  in the schema-default identity composite `[anchor_protein, grouped_runs,
  label]`; `label`/`intensity` are null for identification-only groups. This
  removes and retypes columns, so pg files must be regenerated under >= 1.1.
- **1.1** (backward-incompatible): Feature, PSM, and PG now use mandatory opaque
  `feature_id`, `psm_id`, and `pg_id` columns as their primary keys. A producer ID
  is preserved when supplied; otherwise QPX derives the ID from the
  footer-declared `identity_composite`. The schema-default Feature composite
  changes from `[sequence, charge, run_file_name, anchor_protein]` to
  `[peptidoform, charge, run_file_name, rt]`, and the PSM composite changes from
  `[sequence, charge, run_file_name, scan]` to `[peptidoform, charge,
  run_file_name, scan]`. Converters may declare a different producer-specific
  Feature composite. Regenerate Feature, PSM, and PG files under >= 1.1.
- **1.1** (values and files): QPX 1.1.0 also changed these, without a changelog
  entry at the time. `run.samples[].label` and `intensities[].label` are the
  canonical names of the [vocabulary](intensities.md#label-vocabulary). The MuData
  `obs` index of isobaric and plexDIA data is `observation_id` (run and channel),
  where it was `run_file_name`, and `.h5mu` files state `qpx_version` and
  `writer_version` in `uns`, which 1.0 files lack.
- **1.1** (OpenMS bridge): OpenMS and QPX share the *fraction_group* concept — a
  group of fraction raw files that together quantify one protein, which is exactly
  what `grouped_runs` encodes. Rather than change OpenMS's Arrow schema, the QPX
  OpenMS converter stamps each pg (and feature) row with a `fraction_group`
  cv_param carrying OpenMS's fraction_group number (read from the consensusXML
  experimental design), so the grouping is preserved across both sides via a
  shared cv term. No OpenMS schema change is required.
- **1.0**: initial specification.

## `unique` in Rewritten Files

The meaning of `feature.unique` changed twice:

| Specification | `unique` is true when |
|---|---|
| 1.0 to 1.2 | the peptide maps to a single protein group |
| 1.3 and 1.4 | the peptide's group has exactly one protein, and the producer did not assign the peptide to it from several groups; converters did not check whether another group also holds the protein |
| 1.5 | the peptide maps to exactly one protein, which alone forms its group and no other group holds |

A command that rewrites a feature file stamps it with the current `qpx_version` but keeps its `unique` values. The footer key `qpx.unique_definition` then names the specification version the original file states, such as `1.4`, or `1.0` if it states none, and a later rewrite keeps the key. A feature file without the key follows the definition of its own `qpx_version`, except that the files of QPX 1.3.0 state 1.2 and already follow the 1.3 definition.

```python
footer = pq.read_metadata("experiment.feature.parquet").metadata or {}
definition = footer.get(b"qpx.unique_definition", footer.get(b"qpx_version", b"1.0")).decode()
```

The key is written by `qpxc migrate`, `qpxc transform`, [`merge()`](views.md#physical-merge), which writes rows of different definitions or identity composites to separate files, `save_structure()`, and `write_partitioned()` of a table that has the footer of its file, as `pq.read_table()` returns it. `save_structure()` takes the definition from that footer too, and from the files of the view in the dataset for other rows. The table that `pq.read_table()` returns for several files has the footer of the first alone, so read files of different definitions one by one. `FeatureWriter`, and `write_partitioned()` of a table without that footer, as `to_arrow()` returns it, take the rows for new ones. A tool that rewrites older rows with them has to give the key itself: `writer.add_footer_metadata({b"qpx.unique_definition": b"1.4"})` before the first rows, or `file_metadata` of `write_partitioned()`. A key added after rows were written is in the Parquet footer, but not in the metadata of the table that `pq.read_table()` returns.

A feature file that andes wrote gets no key, because its `unique` is decided anew. `qpxc convert andes` has the evidence for it; `qpxc migrate` has not, and leaves it null for a feature with a protein group.

## Migrating Without Re-converting

Re-converting from the source files is the better route: it also picks up converter fixes. Where only QPX files survive, `qpxc migrate --dataset OLD --output-folder NEW` rewrites the dataset under the current specification, by these rules:

- **`pg` from 1.0.** Wrap `run_file_name` in a one-element `grouped_runs`, flatten `intensities` to one row per label with `label` and `intensity`, and derive `pg_id` from `pg_accessions, grouped_runs, label`. This reproduced all `pg_id` values of a re-converted file.
- **`feature_id` and `psm_id`.** Hash the persisted values in canonical peptidoform spelling, using the producer's [identity composite](identity.md#composites). DIA-NN uses the current `peptidoform, charge, run_file_name, is_decoy, is_library_decoy` composite even when an old footer declares only the first three fields; the old `^` prefix is removed from the peptidoform and recovered as `is_library_decoy`, separately from `is_decoy`. Other producers keep their declared feature composite. PSM ids are derived again except for files whose `creator` is `mzidentml`, whose ids cannot be reproduced from the stored columns.
- **`feature.unique`.** The values are kept, except those of andes' own files, and the footer states [the definition they follow](#unique-in-rewritten-files).
- **Links between views.** `psm.feature_id` and `fragment.feature_id` take the new `feature_id` of their feature, `site.pg_id` and `proteoform.pg_id` the new `pg_id`, and their `best_psm_id` the new `psm_id`. `xic.feature_ids` and `xic.feature_scores[].feature_id` take the new `feature_id` too. This matters most for a relayouted dataset, whose ids 1, 2, 3, … are derived again.
- **Labels in 1.0.2 files.** DIA-NN wrote `raw` and CDAP wrote `precursor_area` as label-free feature labels. These were non-conformant output, not an older vocabulary: rewrite both to `LFQ`.
- **m/z sentinels.** `observed_mz` and `calculated_mz` of `0.0` meant not reported and become null.
- **`mz.scan`.** Wrap an `int32` in a one-element list.
- **Accessions.** Before the ids are derived, UniProt headers in the accession columns of `qpxc transform normalize-accessions` and in `feature.pg_positions` become the bare accessions a conversion writes: `sp|P12345|NAME_HUMAN` becomes `P12345`, `REV__sp|Q00402|NUM1_YEAST` becomes `REV__Q00402`, and an id whose decoy marker is a suffix stays whole. A null `pg.pg_names` takes the entry names of the headers.
- **Modifications and sequence.** A modification without an accession gets the UNIMOD accession of its name and residue; one named by its accession gets the UNIMOD title. `sequence` is the peptidoform without its modifications. quantms 1.0.2 TMT features spelled modification names into it, and their `missed_cleavages`, counted on that spelling, become null. The mzTab dot before N-terminal tags, `.[Acetyl]PEPTIDE`, becomes `[UNIMOD:1]-PEPTIDE`. Writer 1.2.1.dev5 wrote an empty accession as `''`, which becomes null before the lookup, and the `scores` of a position as one struct, which becomes a one-element list, or null when its `score_name` is empty.
- **Repeated ids.** Of the rows that repeat a `feature_id` or `psm_id`, the first in the file is kept; of repeated features whose group is in the pg view, the first whose `pg_global_qvalue` equals the `global_qvalue` of that group. quantms 1.0.2 joined a feature to every q-value of its first protein. The log states how many rows were dropped.
- **A label listed twice.** A feature whose `intensities` list a label more than once holds several channels in one row; it is dropped, and a `psm.feature_id` that named it becomes null.
- **DIA-NN features.** The `additional_intensities` named `maxlfq` and `precursor_normalised` become `pg_maxlfq` and `normalize_intensity`. Before specification 1.3, `observed_mz` held the theoretical `Precursor.Mz` and `mass_error_ppm` a rounding step; both become null. DIA-NN reports 0 for data without ion mobility: an `ion_mobility`, `ion_mobility_start` or `ion_mobility_stop` of 0 becomes null, and a `cv_params` entry `iim`, `predicted_im` or `predicted_iim` of 0 is dropped. The entry `precursor_quantification_score` repeated the score `diann_quantity_quality` as a single-precision string; it is dropped where it equals the score. QPX 1.0.2 kept `Q.Value` as the score `qvalue`; it moves to a null `precursor_qvalue`, and the ontology row of `precursor_qvalue` takes the source column of the score's row.
- **DIA-NN pg.** The score `pg_qvalue`, `qvalue` in QPX 1.0.2, repeated the `pg_qvalue` column; it is dropped where it equals the column. Dropped from every row, the score `qvalue` leaves the source column of its ontology row to the row of `pg_qvalue`.
- **quantms pg.** The quantms converter of QPX 1.0 wrote the mzTab `protein_coverage`, a fraction of 1, as `sequence_coverage`, and 0 in every row of files whose mzTab gave none. In a pg file whose `creator` is `quantms`, written before specification 1.3, `sequence_coverage` becomes a percentage and 0 becomes null.
- **`feature.irt`.** DIA-NN `iRT` and Spectronaut `EG.iRTEmpirical` were kept as the `cv_params` entries `irt` and `empirical_irt`. Their value fills a null `irt`, and the entries are dropped, as in a conversion.
- **`psm.compensation_voltage`.** FragPipe's `Compensation Voltage` was kept as the psm `cv_params` entry `compensation_voltage`. Its value fills a null `compensation_voltage`, and the entry is dropped, as in a conversion.
- **MSNet psm.** Files without a footer in the layout `scripts/convert_msnet.py` reads, with an `int32` `scan`, a `cv_params` struct and a `global_qvalue` on every row, take the columns it writes: `precursor_charge`, `exp_mass_to_charge`, `cal_mass_to_charge`, `retention_time` and `reference_file_name` become `charge`, `observed_mz`, `calculated_mz`, `rt` and `run_file_name`; `mass_error_ppm` is computed from the two m/z values at single precision, as the script does; `global_qvalue` becomes the first additional score; the `cv_params` struct becomes a list of its non-null fields, `scan` a one-element list and a modification position an integer. In every MSNet psm, `consensus_support` becomes the additional score `consensus_support`, a null `is_decoy` becomes `false`, since MSNet holds targets only, and a `cv_params` entry without a value is dropped.
- **Run names.** Old converters spelled some run names of psm files apart from run.parquet: with the `_consensus_fdr_filter.idXML` suffix of a quantms idXML, without the `_CID` or `_HCD` suffix of a dataset split by dissociation method, or without a `%`. When each such name of a psm file matches one run that the file does not name already, the names take the spelling of run.parquet; otherwise they are kept, and the log states how many are not in run.parquet.
- **Sample terms.** Conversions before specification 1.4 kept a term as the SDRF gave it, such as `NT=Homo sapiens;AC=NCBITaxon:9606`. Its name fills the characteristic and its accession the companion column, as in a conversion; a characteristic outside the schema gets a `<name>_accession` column, and a factor value stays as it is. The old `cellosaurus_accession` column becomes `cell_line_accession` for a sample with one cell line, since it does not pair accessions with names.
- **Columns outside the schema.** sample and run keep theirs, such as SDRF characteristics, as strings. Other columns are dropped with a warning.

A migration cannot recover source values the old file left out, such as fixed modifications missing from a MaxQuant peptidoform. Older Spectronaut files keep the scores that repeat a column, `qvalue` and `pg_qvalue` on feature and `pg_qvalue` and `pg_qvalue_runwise` on pg; re-convert to drop them. `.h5ad` and `.h5mu` files are not migrated; rebuild them from the migrated views. On a DIA-NN dataset written by QPX 1.0.2, every `feature_id` and `pg_id` of the migrated files equals those of a new conversion of the same report. A FragPipe pg file whose `combined_protein.tsv` had no FDR or q-value column holds `1 − Protein Probability` as `pg_qvalue`, and an mzIdentML psm file can hold the PSM-level p-value (MS:1002352) as `posterior_error_probability`; a migration keeps them, so re-convert. A migration gives the ontology rows of the columns and built-in scores QPX defines the term a new conversion writes, also a row that had no accession, such as an old Proteome Discoverer `psm.qvalue` or a DIA-NN or Spectronaut `pg_global_qvalue` row, and a column without a row gets one. The row of the FragPipe `pg_qvalue` above, whose source column is `Protein Probability`, has no accession. An openms-consensus feature file holds the m/z of the consensus feature as `observed_mz`, also where it is theoretical; a migration keeps it, so re-convert.

## Software Provider

In addition to the specification version, every QPX file records the software behind it in two footer fields: `software_provider` names the software that wrote the file (`qpx` for the qpx writers, which also stamp their package version as `writer_version`), and `creator` names the tool whose output the data was converted from (`maxquant`, `diann`, `quantms`, ...):

```json
{
  "software_provider": "qpx",
  "writer_version": "1.4.0",
  "creator": "diann"
}
```

!!! info "Why track the software provider?"
    Tracking the generating software enables reproducibility and debugging. If a downstream analysis produces unexpected results, the software provider metadata allows users to determine which tool version created the input data and whether known issues apply.

Both fields are free-text strings in the Parquet metadata.

## Version Compatibility Matrix

| Reader Version | File Version | Compatible? | Notes |
|---------------|-------------|-------------|-------|
| 1.0 | 1.0 | Yes | Exact match |
| 1.1 | 1.1 | Yes | Exact match |
| 1.1 | 1.0 | No\* | 1.0 core files lack the mandatory identity-ID columns, and 1.0 PG uses scalar `run_file_name`; re-convert the dataset. |
| 1.0 | 1.1 | No | 1.1 adds mandatory identity-ID columns and replaces PG `run_file_name` with `grouped_runs`; a strict 1.0 reader cannot read it. |
| 1.3 | 1.2 | Yes\* | Existing 1.2 columns remain readable; 1.3 adds optional fields and views and changes identity and value conventions. Do not merge 1.2 and 1.3 files of one dataset |
| 1.5 | 1.4 | Yes | 1.5 adds the optional `feature.is_group_unique` and redefines [`feature.unique`](#unique-in-rewritten-files) |
| 1.4 | 1.5 | Yes | A 1.4 reader ignores `feature.is_group_unique`; `qpxc validate --conformance` of qpx 1.4.0 rejects it as a column outside its schema |
| 1.4 | 1.3 | Yes | 1.4 adds the top-down views, their shared types and optional pg and sample columns |
| 1.3 | 1.4 | Yes\* | A 1.3 reader ignores the top-down views and the new optional columns; sample characteristics hold names without `AC=` |
| 1.2 | 1.3 | Partly | New optional fields may be ignored, but struct-list files require a reader that understands `qpx.struct_lists`; identity and value conventions also differ |
| 1.2 | 1.1 | Yes | 1.2 only adds views and optional columns |
| 1.1 | 1.2 | Partly | A 1.1 reader ignores the new views and optional columns, but 1.1 validation reports run, MZ and PSM files that leave out columns 1.1 requires. |
| 2.0 | 1.0–1.5 | Maybe | Major version change; check migration guide |
| 1.x | 2.0 | No | Reader cannot handle a newer major version |

\* The 1.x line carries backward-incompatible changes during pre-2.0 stabilisation (see the Rules above), so even within `1.x` a reader must check `qpx_version` and the changelog — it is not safe to assume minor updates are compatible.

## See Also

- [Serialization](serialization.md) -- serialization formats and file-level metadata details
- [QPX Format Overview](index.md) -- overview of all QPX views and the current specification status
