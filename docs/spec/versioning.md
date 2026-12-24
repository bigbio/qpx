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

| Definition | Specification | `unique` is true when |
|---|---|---|
| `1.0` | 1.0 to 1.2 | the peptide maps to a single protein group |
| `1.3` | 1.3 and 1.4 | the peptide's group has exactly one protein, and the producer did not assign the peptide to it from several groups; converters did not check whether another group also holds the protein |
| `1.5` | 1.5 | the peptide maps to exactly one protein, which alone forms its group and no other group holds |

A command that rewrites a feature file stamps it with the current `qpx_version` but keeps its `unique` values. The footer key `qpx.unique_definition` then names the definition they follow, `1.0` or `1.3`, and a later rewrite keeps the key. A feature file without the key follows the definition of its own `qpx_version`, or that of 1.0 if it states none, except these:

| `creator` | Files | Definition |
|---|---|---|
| `cdap`, `openms-consensus`, `quantms`, `quantms-msstats`, `spectronaut` | those that state 1.0 to 1.2 | `1.3` |
| `maxquant` | those that state 1.2 and a `writer_version` of 1.3: QPX 1.3.0 | `1.3` |
| `diann` | those that state 1.4 and have no `is_library_decoy` in their `identity_composite`: QPX 1.4.0 rewrote an older file | `1.0` |

Any other file that QPX 1.4.0 or earlier rewrote can also follow an older definition than that of the version it states. `source_qpx_version` in the [provenance](provenance.md) view of a migrated dataset names the version it had before.

The key names the rule that a converter followed, not how much it knew. By the `1.3` definition a peptide of a group of several proteins is not `unique`, which does not mean that another group shares it. Some releases called other peptides `unique` too:

- QPX 1.1.3 assigned an OpenMS consensusXML peptide of several groups to the first of them, and called it `unique` if that group has one protein.
- QPX 1.3.0 copied the `PEP.IsProteotypic` of a Spectronaut report.
- QPX 1.3.0 declared specification 1.2. Its MaxQuant converter used the `1.3` rule when it could resolve `Protein group IDs`. Otherwise, it used `Leading proteins` and could not determine the group size.
- QPX 1.4.0 took a FragPipe or Proteome Discoverer peptide that maps to one protein as `unique`, whatever its group.

FragPipe files that state 1.0 to 1.2 list only the razor protein, so nearly every peptide in them is `unique`.

The key is written by `qpxc migrate`, `qpxc transform`, [`merge()`](views.md#physical-merge), which writes rows of different definitions or identity composites to separate files, `save_structure()`, and `write_partitioned()` of a table that has the footer of its file, as `pq.read_table()` returns it. `save_structure()` takes the definition from that footer too, and from the files of the view in the dataset for other rows. The table that `pq.read_table()` returns for several files has the footer of the first alone, so read files of different definitions one by one. `FeatureWriter`, and `write_partitioned()` of a table without that footer, as `to_arrow()` returns it, take the rows for new ones. A tool that rewrites older rows with them has to give the key itself: `writer.add_footer_metadata({b"qpx.unique_definition": b"1.3"})` before the first rows, or `file_metadata` of `write_partitioned()`. A key added after rows were written is in the Parquet footer, but not in the metadata of the table that `pq.read_table()` returns.

A feature file that andes wrote gets no key, because its `unique` is decided anew. `qpxc convert andes` has the evidence for it; `qpxc migrate` has not, and leaves it null for a feature with a protein group.

## Migrating Without Re-converting

Re-converting from the source files is the better route: it also picks up converter fixes. Where only QPX files survive, `qpxc migrate --dataset OLD --output-folder NEW` rewrites the dataset under the current specification, by these rules:

- **`pg` from 1.0.** Wrap `run_file_name` in a one-element `grouped_runs`, flatten `intensities` to one row per label with `label` and `intensity`, and derive `pg_id` from `pg_accessions, grouped_runs, label`. This reproduced all `pg_id` values of a re-converted file.
- **`feature_id` and `psm_id`.** Hash the persisted values in canonical peptidoform spelling, using the producer's [identity composite](identity.md#composites). DIA-NN uses the current `peptidoform, charge, run_file_name, is_decoy, is_library_decoy` composite even when an old footer declares only the first three fields; the old `^` prefix is removed from the peptidoform and recovered as `is_library_decoy`, separately from `is_decoy`. Other producers keep their declared feature composite. PSM ids are derived again except for files whose `creator` is `mzidentml`, whose ids cannot be reproduced from the stored columns. QPX 1.0 wrote none for those, so such a PSM takes the hash of its run and its position in the file. A FragPipe feature of QPX 1.0 names its experiment only as `run_file_name`, which also becomes its `quantification_unit_id`.
- **`feature.unique`.** The values are kept, except those of andes' own files, and the footer states [the definition they follow](#unique-in-rewritten-files).
- **Links between views.** `psm.feature_id` and `fragment.feature_id` take the new `feature_id` of their feature, `site.pg_id` and `proteoform.pg_id` the new `pg_id`, and their `best_psm_id` the new `psm_id`. `xic.feature_ids` and `xic.feature_scores[].feature_id` take the new `feature_id` too. This matters most for a relayouted dataset, whose ids 1, 2, 3, … are derived again.
- **Labels outside the vocabulary.** QPX 1.0.2 wrote `raw` for DIA-NN and `precursor_area` for CDAP as the label of label-free features; both become `LFQ`. Before QPX 1.4.0, CDAP channels had the names of the report columns, such as `TMT10-126` and `TMT11-131N`; they take those of the [vocabulary](intensities.md#label-vocabulary), `TMT126` and `TMT131N`.
- **m/z sentinels.** `observed_mz` and `calculated_mz` of `0.0` meant not reported and become null.
- **Quantities of 0.** Tools write 0 for a label they did not quantify. The `intensity` of such a feature entry or pg row becomes null, as a conversion writes it, and the pg row loses its `quantification_method`. A 0 among the additional intensities `ibaq`, `lfq`, `maxlfq`, `ms1_area`, `normalize_intensity` and `pg_maxlfq` is dropped; a count or a ratio of 0 is a value.
- **`mz`.** The `scan` has all numbers of the native id in `id`, such as `[120, 475]` for `frame=120 scan=475`. QPX before 1.1.6 wrote the one after `scan=` as an `int32`, and null for an id without it, such as those of SCIEX files. QPX 1.0 wrote no `run_file_name`, which comes from the `id` too. An `ion_injection_time` of 0, which QPX before 1.2.0 wrote where the source has none, becomes null.
- **`run.modification_parameters`.** QPX before 1.1.6 read a blank SDRF cell as a modification without a name and accession; it is dropped.
- **Accessions.** Before the ids are derived, UniProt headers in the accession columns of `qpxc transform normalize-accessions` and in `feature.pg_positions` become the bare accessions a conversion writes: `sp|P12345|NAME_HUMAN` becomes `P12345`, `REV__sp|Q00402|NUM1_YEAST` becomes `REV__Q00402`, and an id whose decoy marker is a suffix stays whole. A null `pg.pg_names` takes the entry names of the headers.
- **Modifications and sequence.** A modification without an accession gets the UNIMOD accession of its name and residue; one named by its accession gets the UNIMOD title. `sequence` is the peptidoform without its modifications. quantms 1.0.2 TMT features spelled modification names into it, and their `missed_cleavages`, counted on that spelling, become null. The mzTab dot before N-terminal tags, `.[Acetyl]PEPTIDE`, becomes `[UNIMOD:1]-PEPTIDE`. Writer 1.2.1.dev5 wrote an empty accession as `''`, which becomes null before the lookup, and the `scores` of a position as one struct, which becomes a one-element list, or null when its `score_name` is empty. QPX before 1.3.0 read a MaxQuant or Spectronaut name with parentheses, such as `GlyGly (K)`, as a modification `GlyGly [K` and a residue: `K[GlyGly [K]]` becomes `K[UNIMOD:121]`, and the sites after it move back by one position, without a score if the file has none for that residue. QPX 1.1.0 wrote no `modifications` for OpenMS consensusXML; they are those of the peptidoform. QPX 1.0 left the modification of a C-terminus out of the peptidoform of an mzIdentML PSM; it is added from `modifications`: `PEPTIDE` becomes `PEPTIDE-[UNIMOD:2]`. QPX before 1.3.0 had the mass of another modification for Cysteinyl, Ammonia-loss, iTRAQ4plex and iTRAQ8plex, so the `calculated_mz` of a DIA-NN or Spectronaut feature with one of them is computed again.
- **Repeated ids.** Of the rows that repeat a `feature_id` or `psm_id`, the first in the file is kept; of repeated features whose group is in the pg view, the first whose `pg_global_qvalue` equals the `global_qvalue` of that group. quantms 1.0.2 joined a feature to every q-value of its first protein. The log states how many rows were dropped.
- **A label listed twice.** A feature whose `intensities` list a label more than once holds several channels in one row; it is dropped, and a `psm.feature_id` that named it becomes null.
- **Decoys.** A PSM of a target and a decoy protein is a target, and so is such a feature. QPX before 1.4.0 took it for a decoy in mzIdentML, and QPX before 1.1.6 in OpenMS consensusXML files. An mzIdentML pg row with an accession that has a decoy marker, such as `REV_` or `-DECOY`, is a decoy; QPX before 1.4.0 knew three prefixes only. A DIA-NN pg row of decoy accessions is one too, which QPX 1.0 called a target. A decoy accession has one marker: CDAP decoys take the `XXX_` that QPX up to 1.4.0 removed, DIA-NN decoy features `DECOY_`, since QPX before 1.1.6 gave them the accessions of their targets, and the `DECOY_` that QPX 1.4.0 put before the marker of an mzIdentML accession is removed.
- **Contaminants.** A pg row of DIA-NN, FragPipe, OpenMS consensusXML or quantms with an accession that has a contaminant marker is a `contaminant`. Older conversions left the column null or missed some of the markers.
- **Direction of scores.** QPX before 1.4.0 stated that a higher value is better for every mzIdentML and quantms psm score it did not know, such as an e-value. `higher_better` becomes what a conversion states for the name, null for an unknown one.
- **DIA-NN features.** The `additional_intensities` named `maxlfq` and `precursor_normalised` become `pg_maxlfq` and `normalize_intensity`. DIA-NN reports 0 for data without ion mobility: an `ion_mobility`, `ion_mobility_start` or `ion_mobility_stop` of 0 becomes null, and a `cv_params` entry `iim`, `predicted_im` or `predicted_iim` of 0 is dropped. The entry `precursor_quantification_score` repeated the score `diann_quantity_quality` as a single-precision string; it is dropped where it equals the score. QPX 1.0.2 kept `Q.Value` as the score `qvalue`; it moves to `precursor_qvalue` if that is null or has the same value, and the ontology row of `precursor_qvalue` takes the source column of the score's row. So does the score `qvalue` of Spectronaut features, the `EG.Qvalue` that QPX kept before 1.4.0. Without the `^`, a library decoy gets a `calculated_mz` and its modification sites move back by one position, also in a file from which the `migrate` of QPX 1.4.0 removed the `^` only. The `mass_error_ppm` of a plexDIA multiplet that was not measured in its lightest channel held the mass of a label; an error of more than 100 ppm in a row with `channel_details` becomes null. A blank `anchor_protein`, which QPX before 1.1.2 wrote for a precursor without a protein, becomes null.
- **DIA-NN pg.** The score `pg_qvalue`, `qvalue` in QPX 1.0.2, repeated the `pg_qvalue` column; it is dropped where it equals the column. Dropped from every row, the score `qvalue` leaves the source column of its ontology row to the row of `pg_qvalue`. The additional intensity `lfq` of QPX 1.0 becomes `maxlfq`. The precursors without a protein, which QPX 1.0 wrote as a group with a blank accession, are left out.
- **quantms pg.** The quantms converter of QPX 1.0 wrote the mzTab `protein_coverage`, a fraction of 1, as `sequence_coverage`, and 0 in every row of files whose mzTab gave none. It repeated the fraction as the score `sequence_coverage_percent`. In a pg file whose `creator` is `quantms`, a `sequence_coverage` of up to 1 that equals that score becomes a percentage; the score is dropped where the two are equal, and 0 becomes null.
- **MaxQuant `feature.rt`.** Before QPX 1.4.0 it was the `Calibrated retention time`, which is `rt_aligned`. In a row with a `rt_start` and no `rt_aligned` it moves there, and `rt` becomes null, as the file does not hold the raw `Retention time`.
- **MaxQuant names.** The additional intensity `corrected_reporter_intensity` becomes `reporter_intensity_corrected`, and the site score `phospho_sty_probability` becomes `localization_probability`. The psm score `parent_ion_fraction` of 0, which MaxQuant writes for a scan without one, is dropped. `pg.feature_counts` repeated `peptide_counts` before QPX 1.4.0 and becomes null.
- **MaxQuant groups.** MaxQuant lists a reversed protein (`REV__`) in a target group when it holds the sequence of a peptide of the group. Conversions up to QPX 1.4.0 kept it. It leaves the `pg_accessions`, `pg_names` and `peptides` of a feature or pg row that is no decoy, unless the row names no other protein.
- **FragPipe pg.** QPX before 1.4.0 wrote the spectral counts as `feature_counts`, and the total also as the score `spectral_count`. They become the additional intensities `spectral_count` and `unique_spectral_count`, and `feature_counts` null. Its `pg_qvalue` was the `Protein Probability` of the report, and since QPX 1.1.2 1 minus it; the probability becomes the score `protein_probability`.
- **Unique peptides of FragPipe and Spectronaut groups.** Where a report does not give them, QPX up to 1.4.0 wrote 0. The `peptide_counts` of a pg file in which no group has a unique peptide become null; `peptides` keeps the total.
- **Spectronaut `EG.IsImputed`.** It was the feature `cv_params` entry `is_imputed`. The `identification_type` becomes `transferred` for an imputed feature, whose labels are then its `imputed_labels` and whose `id_run_file_name` becomes null, and `direct` for another.
- **mzIdentML psm.** QPX before 1.4.0 wrote `rank` and `pass_threshold` as `cv_params` entries, and only a rank above 1 and a threshold that was not passed. They become the score `rank` and the column `pass_threshold`, 1 and true for a row without the entries. A `posterior_error_probability` that equals the score `psm_level_p_value` (MS:1002352) is that p-value; the score `percolator_pep` takes its place, or null. A run that QPX 1.0 named by a Windows path keeps the last part of it.
- **OpenMS psm.** With a peptide-level FDR, which the score `peptide_qvalue` tells, `qvalue` was the q-value of the peptide on its best PSM and 1 on the others. It becomes null, and a score `qvalue` is dropped.
- **CDAP labels.** QPX before 1.3.0 gave the TMTpro label the accession of iTRAQ8plex, which CDAP does not use: `UNIMOD:730` becomes `UNIMOD:2016`. The `calculated_mz` is computed again, since that of a peptide with an iTRAQ4plex label was 162.11 Da per label too low.
- **`feature.irt`.** DIA-NN `iRT` and Spectronaut `EG.iRTEmpirical` were kept as the `cv_params` entries `irt` and `empirical_irt`. Their value fills a null `irt`, and the entries are dropped, as in a conversion.
- **`psm.compensation_voltage`.** FragPipe's `Compensation Voltage` was kept as the psm `cv_params` entry `compensation_voltage`. Its value fills a null `compensation_voltage`, and the entry is dropped, as in a conversion.
- **MSNet psm.** Files without a footer in the layout `scripts/convert_msnet.py` reads, with an `int32` `scan`, a `cv_params` struct and a `global_qvalue` on every row, take the columns it writes: `precursor_charge`, `exp_mass_to_charge`, `cal_mass_to_charge`, `retention_time` and `reference_file_name` become `charge`, `observed_mz`, `calculated_mz`, `rt` and `run_file_name`; `mass_error_ppm` is computed from the two m/z values at single precision, as the script does; `global_qvalue` becomes the first additional score; the `cv_params` struct becomes a list of its non-null fields, `scan` a one-element list and a modification position an integer. In every MSNet psm, `consensus_support` becomes the additional score `consensus_support`, a null `is_decoy` becomes `false`, since MSNet holds targets only, and a `cv_params` entry without a value is dropped.
- **Run names.** Old converters spelled some run names of psm files apart from run.parquet: with the `_consensus_fdr_filter.idXML` suffix of a quantms idXML, without the `_CID` or `_HCD` suffix of a dataset split by dissociation method, or without a `%`. When each such name of a psm file matches one run that the file does not name already, the names take the spelling of run.parquet; otherwise they are kept, and the log states how many are not in run.parquet. A run that only the run view names apart takes the name of its `file_name`, as in a conversion: the run view had the suffix `.d.zip`, `.d.tar`, `.d.tar.gz` or `.d.tgz` before QPX 1.1.5, and `.wiff2` or `.htrms` before 1.4.0, and QPX 1.0 cut the name at its first dot. Runs that would take the same name keep theirs, such as `A.d.zip` and `A.wiff2`, or `A_CID` and `A_HCD` of `A.raw`: a row of `A` can be of either. The log states the name.
- **Sample terms.** Conversions before specification 1.4 kept a term as the SDRF gave it, such as `NT=Homo sapiens;AC=NCBITaxon:9606`. Its name fills the characteristic and its accession the companion column, as in a conversion; a characteristic outside the schema gets a `<name>_accession` column, a term without a name, such as `SP=Yeast;CT=protein;AC=P00924;QY=10`, stays whole beside its accession, and a factor value stays as it is. The old `cellosaurus_accession` column becomes `cell_line_accession` for a sample with one cell line, since it does not pair accessions with names.
- **Columns outside the schema.** sample and run keep theirs, such as SDRF characteristics, as strings. Other columns are dropped with a warning.

### Theoretical `observed_mz`

Before QPX 1.4.0 several converters wrote the theoretical precursor m/z that a tool reports as `observed_mz`. A migration replaces it by the measured one where the file holds that, and else by null:

| `creator` | Rows with the theoretical m/z | Migrated to |
|---|---|---|
| `maxquant`, feature and psm | those whose `observed_mz` and `calculated_mz` agree within 0.15 ppm, but not with their `mass_error_ppm`, or that have none | `calculated_mz` × (1 + `mass_error_ppm` × 10⁻⁶) with the error kept, or null for both without an error |
| `spectronaut`, feature | those with an additional intensity `precmz_calibrated`, which holds `FG.PrecMzCalibrated`, and the others if the ontology view names `FG.PrecMz` as the source | the value of `precmz_calibrated`, which leaves the additional intensities, or null |
| `diann`, feature | all if the ontology view names `Precursor.Mz` as the source, or if fewer than half are at a measured distance from the `calculated_mz`, as below | null, as is the `mass_error_ppm` |
| `fragpipe`, feature | those whose `observed_mz` is the `calculated_mz` and that have no `mass_error_ppm`, as they have no PSM | null |
| `openms-consensus`, feature | those with a `mass_error_ppm` between −10⁻⁶ and 10⁻⁶, which OpenMS placed at the theoretical m/z, but no multiplet with `channel_details`; without an error, as QPX before 1.1.3 wrote none, label-free ones whose `observed_mz` is the `calculated_mz` | null for both |

The psm view of QPX 1.4.0 held the mass of the isobaric labels of a MaxQuant peptide twice. A migration takes it off an `observed_mz` that is closer to the `calculated_mz` without it, and computes the `mass_error_ppm` from the two.

The ontology row of `observed_mz` names the source of the new values. A [merge](views.md#physical-merge) of an older and a newer dataset has one ontology view, which names the columns of both:

- A Spectronaut row is then an older one if it has the score `qvalue`, which a newer conversion writes to `precursor_qvalue` only.
- For DIA-NN, all rows of a source dataset are older ones if fewer than half of them have an `observed_mz` between 0.15 and 100 ppm away from their `calculated_mz`. This also decides for a file without an ontology row of `observed_mz`.

Other Spectronaut rows keep their `observed_mz`, such as those without `precmz_calibrated` in a dataset without an ontology view.

A DIA-NN `observed_mz` that is farther away is the centre of an isolation window, which QPX 1.1.0 to 1.1.5 took with `--mzml-info-folder` for a report without `Precursor.Mz` (DIA-NN 1.8). The rows of plexDIA multiplets do not count: the m/z of a heavier partner is the mass of its label away.

`transform relayout` [rounds](serialization.md#rounded-measurements) the additional intensities and the mass errors. A rounded `precmz_calibrated` is too coarse to give the m/z, and so is a rounded MaxQuant error that includes the mass of isobaric labels: a migration writes null for that m/z and that error. The footer key `qpx.mantissa_bits` tells which columns were rounded. `save_structure()`, or a merge with a file that was not, leaves the key out. A value then counts as rounded if it has no more mantissa bits than a relayout keeps, and no `rt` or other single-precision value of its run has more.

### Limits

A migration cannot recover source values the old file left out, and it keeps the values below as the older converter wrote them. Re-convert the source files where they matter. The table has what concerns many rows of a file; the [changelog](https://github.com/bigbio/qpx/blob/main/CHANGELOG.md) has the other fixes of the converters.

| `creator` | QPX | What a migration keeps |
|---|---|---|
| any | before 1.4.0 | A label without a quantity has no entry in `intensities`. A `calculated_mz` that the converter could not compute is null. Every run has the `modification_parameters` of the first SDRF row. A decoy that the database marks at the end, such as `tr\|A9ET61\|A9ET61_SORC5_rev`, has the accession of its target. The `isolation_window_target` of `mz` is the m/z of the selected ion, and before QPX 1.1.6 its `total_ion_current` is the sum of the peak intensities. |
| | 1.0 | Data files whose names agree up to the first dot are one run in the run view. |
| `diann`, `maxquant` | 1.0.0, 1.0.1 | Retention times are in minutes. |
| `diann`, `openms-consensus`, `spectronaut` | up to 1.4.0 | The unique peptides and features in the counts of a pg row follow the definition of `unique` of that version, also for the decoys of DIA-NN, whose counts a conversion leaves null. |
| `diann` | 1.0 | `pg.intensity` is the value of the protein matrix, null without one. |
| | before 1.1.6 | `feature.scan` counts the MS2 spectra of the run (DIA-NN 1.8), or is that of another isolation window at the same time (timsTOF). In pg, the decoys that `--report-decoys` adds count for the group of their target, and the groups whose q-value exceeds `--qvalue-threshold` are missing. |
| `openms-consensus` | 1.1.0 | A feature names the first protein of its group alone, as `anchor_protein`, and a PSM names none. |
| | before 1.1.4 | A peptide of several protein groups belongs to the first of them, and is `unique` if that group has one protein. |
| | before 1.1.5 | Maps of merged identifications (nf-core/mhcquant) have each PSM once per run. The `scan` has one number of a native id with several, such as 475 for `frame=120 scan=475`. |
| | before 1.1.6 | A group has pg rows without an intensity for runs in which it has no PSM. With a peptide-level FDR, the `peptide_qvalue` of a feature can be 1. |
| | before 1.4.0 | The `observed_mz` of a label-free feature is that of all its runs together, also in a run without a measured one. `pg.intensity` is a sum over the unique peptides, also where OpenMS reported an abundance. With a peptide-level FDR, a PSM without the score `peptide_qvalue` has the `qvalue` 1 unless it is the best of its peptide. Without an SDRF, all runs are one quantification unit. MS1 labels are `LFQ`, the peptidoform of a heavy peptide lacks its label, and the `mass_error_ppm` holds the mass of it. |
| `spectronaut` | before 1.3.0 | TMTpro has the accession of TMT6plex, and a `calculated_mz` 75.04 Da per label too low. |
| | before 1.4.0 | The scores `pg_qvalue` on feature, and `pg_qvalue` and `pg_qvalue_runwise` on pg, repeat a column. |
| `maxquant` | 1.0 | `pg.grouped_runs` names the experiment. |
| | before 1.3.0 | The peptidoform lacks fixed modifications, and `feature.pg_accessions` holds the `Leading proteins`. TMTpro has the accession of iTRAQ8plex, iTRAQ8plex that of ammonia loss, and pyro-Glu from E that of iTRAQ4plex. TMT6 and iTRAQ reporter intensities can have the label of another channel. |
| | before 1.4.0 | The peptidoform lacks isobaric labels, so `mass_error_ppm` holds their mass. A row without a `calculated_mz` can have the theoretical `observed_mz`. The intensities of SILAC partners are one `LFQ`, and no peptidoform has a SILAC label. In a plex whose channels were not all used, an intensity can have the label of another channel. The peptide counts and coverage of a pg row are those of all experiments. |
| | 1.3.0, 1.4.0 | A feature of a target group in which MaxQuant lists a reversed protein is not `unique`. |
| | 1.4.0 | The `observed_mz` of a PSM with a fixed modification that neither the SDRF nor MaxQuant's files declare is too low by the mass of the modification. |
| | up to 1.4.0 | Nothing is a `contaminant` in a report of MaxQuant before 1.5. TMT6 labels in a table of ten or eleven channels have the intensities of others. |
| `fragpipe` | 1.0, migrated by QPX 1.4.0 | Of the features that a precursor has in several experiments, all but one are gone. Migrate the files of QPX 1.0 again. |
| | before 1.1.2 | A feature of an experiment of several runs has the PSM values of one of them. |
| | before 1.3.0 | TMT6plex has the accession of cysteinylation, TMTpro and iTRAQ8plex that of ammonia loss. |
| | before 1.4.0 | `run_file_name` of a feature is the experiment. Its `scan`, `observed_mz`, `mass_error_ppm` and `ion_mobility` are those of one of its PSMs, not of the best. Its peptidoform lacks the modifications that `combined_ion.tsv` leaves out of `Assigned Modifications`, while its `calculated_mz` has their mass; of two ions that have one peptidoform for this reason, the first is kept. A PSM lists its razor protein only, and the mass shift of an open search is part of its `mass_error_ppm`. TMT and iTRAQ data have the MS1 intensity alone, as `LFQ`. `pg.intensity` can be the MaxLFQ intensity, and the peptide counts of a pg row are those of all experiments. |
| | up to 1.4.0 | Features lack the `contam_` marker of a contaminant; the other views of QPX 1.4.0 do too. The PSMs of a run whose name has a dot, such as `A_1.5ug`, name the run `A_1`, and its features have no `scan` or posterior error probability. |
| `cdap` | before 1.4.0 | There is a pg row per fraction, not per plex. |
| | up to 1.4.0 | The intensities, counts and scores of a target group include the decoys of its proteins. A PSM or feature of a target and a decoy lists the decoy as a target, and such a feature is not `unique`. |
| `mzidentml` | 1.0 | `pg.grouped_runs` names the mzIdentML file. A peptidoform of pepmap lacks the modification of its C-terminus. |
| | before 1.4.0 | `psm.scan` is the position of the spectrum, from 0, where the file refers to it by `index=`, and has at most one number of a native id with several. `pass_threshold` and `is_decoy` are false where the file writes true as `1`. An unknown modification, or one to which Mascot gives the accession `UNIMOD:` without a number, has no mass. An identification that the file lists twice (xiFDR) is two PSMs. A cross-linked PSM lacks its partner's proteins and modifications, its `donor_position` and `acceptor_position` can be swapped, and its linker can be `unknown`. A localization score that names no site is on the first modification. A decoy without a marker that QPX knows, such as those of xiFDR and `P49314\|ROC2_NICPL-R`, has the accession of its target and is part of the target's group. `qpxc validate` reports such data. |
| `quantms` | 1.0 | A few rows with a `DECOY_` accession are targets, as in the mzTab. |
| `OpenMS` (`-out_qpx`) | OpenMS before 3.6.0 | Every PSM names the first run, and some are listed twice. |

`.h5ad` and `.h5mu` files are not migrated; rebuild them from the migrated views. On a DIA-NN dataset written by QPX 1.0.2, every `feature_id` and `pg_id` of the migrated files equals those of a new conversion of the same report, except the `pg_id` of a group that the report names by a UniProt header, such as `DECOY_sp|P12345|NAME_HUMAN`: a conversion derives it from the header. A migration gives the ontology rows of the columns and built-in scores QPX defines the term a new conversion writes, also a row that had no accession, such as an old Proteome Discoverer `psm.qvalue` or a DIA-NN or Spectronaut `pg_global_qvalue` row, and a column without a row gets one. The rows of Spectronaut's `PG.Qvalue` and FragPipe's `Protein Probability` become those of `global_qvalue` and `protein_probability`, and a row without a term loses its `ontology_version`.

Migrate a dataset before another command rewrites it, and the datasets of several producers before `merge()` joins them. A merged file whose sources differ in `creator` or `software_provider` states `qpx` there, and the rules for a producer, here and for `unique`, no longer apply to it. `merge()` warns of this if one of the files states an older specification, which a file that another command rewrote does not. `merge()`, `save_structure()` and `transform gene-map --dataset` also drop the columns outside the schema, from which a migration fills fields of andes' own files. `merge()` and `transform gene-map --dataset` of QPX 1.4.0 or earlier wrote `qpx` for the files of one producer too.

## Software Provider

In addition to the specification version, every QPX file records the software behind it in two footer fields: `software_provider` names the software that wrote the file (`qpx` for the qpx writers, which also stamp their package version as `writer_version`), and `creator` names the tool whose output the data was converted from (`maxquant`, `diann`, `quantms`, ...):

```json
{
  "software_provider": "qpx",
  "writer_version": "1.4.0",
  "creator": "diann"
}
```

`qpxc transform`, `merge()` and `save_structure()` keep the `software_provider` of a file that other software wrote, because its rows still have the fields as that software gave them. `qpxc migrate` brings them to those of the specification and states `qpx`.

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
