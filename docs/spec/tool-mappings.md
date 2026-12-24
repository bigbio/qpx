# Tool Field Mappings

!!! info "Reference for converter developers"
    This page is a reference for converter developers. For schema definitions, see the individual view pages: [PSM](psm.md), [Feature](feature.md), [Protein Group](pg.md), [XIC](xic.md).

This page documents how fields from different proteomics search engines and tools map to the corresponding QPX fields. Each section covers a specific QPX view and lists the source column name in each supported tool.

A dash (`---`) indicates that the tool does not provide a direct mapping for that field.

For conditional fields, derived values and reasons for nulls in DIA-NN and OpenMS
consensusXML, see [Field population](converter-coverage.md#field-population-dia-nn-and-openms-consensusxml).

## PSM Field Mappings

The PSM (Peptide Spectrum Match) view captures spectrum-level identification results. The table below shows how each QPX PSM field maps to columns in common proteomics tools.

| QPX Field | MaxQuant | DIA-NN | FragPipe |
| --- | --- | --- | --- |
| `sequence` | Sequence | Stripped.Sequence | Peptide |
| `peptidoform` | Modified sequence, plus the fixed modifications MaxQuant leaves out (SDRF, else parameters.txt or summary.txt; the isobaric label from the SDRF channel labels) and the SILAC label modifications of the `Labeling state` (summary.txt `Labels<n>`) | Modified.Sequence | Assigned Modifications, plus the mass shift they leave unexplained in the measured mass (`Calculated Peptide Mass` + `Delta Mass`) |
| `label` | Labeling state (SILAC) | --- | --- |
| `charge` | Charge | Precursor.Charge | Charge |
| `posterior_error_probability` | PEP | PEP | 1 − PeptideProphet Probability (Probability in FragPipe 22) |
| `is_decoy` | Reverse | --- | --- |
| `calculated_mz` | From the peptidoform (`Mass` when a modification has no known mass) | --- | Calculated M/Z |
| `observed_mz` | m/z × (1 + Mass error [ppm] × 10⁻⁶); msms.txt `m/z` is theoretical without isobaric labels, and its mass error includes them | --- | Observed M/Z |
| `protein_accessions` | Proteins | Protein.Group | Protein, Mapped Proteins |
| `run_file_name` | Raw file | Run | Spectrum File |
| `scan` | Scan number | --- | Scan |
| `rt` | Retention time | RT | Retention |

!!! note "PEP direction"
    `posterior_error_probability` is the probability that the PSM is incorrect — **lower values indicate higher confidence** (lower is better). All major tools (Percolator, MaxQuant) export PEP directly as P(incorrect). FragPipe exports PeptideProphet Probability (P(correct)), so PEP must be computed as `1 - probability`.

## Feature Field Mappings

The Feature view captures quantified peptide features with intensity data. Features aggregate information across scans and are the primary view for DIA and label-free quantification workflows.

| QPX Field | MaxQuant | DIA-NN | FragPipe | QuantMS MSstats |
| --- | --- | --- | --- | --- |
| `sequence` | Sequence | Stripped.Sequence | Peptide | PeptideSequence (unmodified) |
| `peptidoform` | Modified sequence, plus the fixed modifications MaxQuant leaves out (SDRF, else parameters.txt or summary.txt; the isobaric label from the SDRF channel labels) | Modified.Sequence | Assigned Modifications, plus the delta masses of Modified Sequence at sites they leave out | PeptideSequence (ProForma-normalized) |
| `charge` | Charge | Precursor.Charge | --- | Charge / PrecursorCharge |
| `is_decoy` | Reverse | Decoy (`--report-decoys`), else accession prefix | --- | ProteinName prefix |
| `is_library_decoy` | --- | `^` prefix of Modified.Sequence (2.x) | --- | --- |
| `peptide_qvalue` | --- | --- | --- | --- |
| `calculated_mz` | From the peptidoform (`Mass` when a modification has no known mass) | From the peptidoform | Calculated M/Z (psm.tsv), else M/Z | --- |
| `observed_mz` | m/z × (1 + Mass error [ppm] × 10⁻⁶); evidence.txt `m/z` is theoretical without isobaric labels, and its mass error includes them | Precursor.Mz + Ms1.Apex.Mz.Delta (2.x); `Precursor.Mz` is theoretical | Calibrated Observed M/Z (psm.tsv); `M/Z` is theoretical | --- |
| `rt` | Retention time | RT | --- | RetentionTime |
| `rt_aligned` | Calibrated retention time | --- | --- | --- |
| `rt_start` | --- | RT.Start | --- | --- |
| `rt_stop` | --- | RT.Stop | --- | --- |
| `predicted_rt` | --- | Predicted.RT | --- | --- |
| `intensities` | Intensity; Intensity L/M/H (SILAC) | Precursor.Quantity (+ Channel for plexDIA) | Intensity | Intensity + Channel |
| `identified_labels` | Labeling State, and msms.txt Labeling state of its MS/MS (SILAC) | --- | --- | --- |
| `pg_accessions` | `Protein IDs` of the group in `Protein group IDs` (the razor group of a shared peptide), without the `REV__` decoys of a target group; `Leading proteins` without proteinGroups.txt | Protein.Group (`DECOY_`-prefixed on decoy rows) | Protein + its Indistinguishable Proteins (combined_protein.tsv) | ProteinName |
| `anchor_protein` | First `Majority protein IDs` entry among the members of that group; `Leading razor protein` without proteinGroups.txt | First Protein.Group accession | Protein | First ProteinName accession |
| `pg_positions` | --- | --- | --- | --- |
| `run_file_name` | Raw file | Run | First raw file of the experiment (experiment_annotation.tsv or SDRF) | Reference / Run resolved through SDRF |

DIA-NN `Q.Value` is precursor-level and is written to the `precursor_qvalue` column; it is not mapped to the peptide-level `peptide_qvalue` field.

MaxQuant `unique` follows the group the feature takes. With proteinGroups.txt, it is true when the peptide is in a single group (`Protein group IDs` names one id), that group has one protein, and `Proteins` names that protein alone; a shared peptide carries its razor group and is false. MaxQuant puts a reversed protein holding a target peptide's sequence in the target group and in `Proteins` (48 target groups of PXD014145); such a `REV__` decoy does not count for the peptide, in `unique` or in the pepmap view, and it is no member of a target group taken from proteinGroups.txt, nor its `anchor_protein`; a decoy group (`Reverse` is `+`) keeps all its members. MaxQuant gives `Mol. weight [kDa]` and `Sequence coverage [%]` for its leader, the first `Majority protein IDs` entry, so a target group whose leader is such a decoy (2 groups of PXD014145) has a null `molecular_weight` and `sequence_coverage`. `Proteins` lists the proteins MaxQuant associates with the peptide, while peptides.txt's `Unique (Proteins)` tells whether it is unique to a single protein sequence of the FASTA: with `--peptides-file`, a peptide that is not (`no`) is not `unique` either. On PXD066753, 24 features of one-protein groups whose `Proteins` names one protein are not unique by peptides.txt. Without `--peptides-file`, `unique` reflects only what evidence.txt reports; with it, evidence.txt must have `Peptide ID`, which links its rows to peptides.txt. proteinGroups.txt must have `Protein IDs`, the members of each group. For a row whose `Protein group IDs` do not resolve, a single `Leading proteins` entry that names one group of proteinGroups.txt gives that group, as `Protein group IDs` would, and so does the `Leading razor protein` of a peptide of several leading proteins, which is then neither unique nor specific to the group. Without `Leading proteins`, the row takes the group its `Leading razor protein` belongs to alone: the peptide is specific to it when `Proteins` names one protein, and unique when that group has one protein too. With proteinGroups.txt nothing else is a group: a row whose leading protein or razor protein names none of its groups, or that has neither, has an unresolved group, without `anchor_protein`. Without proteinGroups.txt, the group falls back to `Leading proteins`, which lists one leader per group, so the group's size is unknown: `unique` is then whether the peptide maps to a single protein (`Proteins`), or, without that column, false for several leaders and null for one. MaxQuant leaves `Proteins` empty for decoy hits, whose `unique` is therefore null unless their group has several members. In ontology.parquet the feature `pg_accessions` and `anchor_protein` name the column they were read from: `Protein IDs` and `Majority protein IDs` with proteinGroups.txt, which gives the groups of most features, otherwise `Leading proteins` and `Leading razor protein`.

## XIC Field Mappings

The XIC view stores extracted-ion chromatograms as one row per traced ion. DIA-NN writes a `*.xic.parquet` per run (enabled with `--xic`).

| QPX Field | DIA-NN | Notes |
| --- | --- | --- |
| `run_file_name` | `<run>.xic.parquet` | Strip the `.xic.parquet` suffix |
| `precursor_id` | `pr` | Preserve the modified sequence plus charge verbatim |
| `peptidoform` | `pr` | Strip the trailing charge; convert `(UniMod:N)` to ProForma `[UNIMOD:N]` |
| `charge` | `pr` | Trailing charge of the precursor identifier |
| `transition` | `feature` | `ms1` or a fragment label such as `y7^1` |
| `transition_type` | `feature` | `ms1` → `ms1`; `b`/`y` labels → `fragment` |
| `fragment_type` | `feature` | Ion series parsed from `y7^1` → `y` |
| `fragment_number` | `feature` | Parsed from `y7^1` → `7` |
| `fragment_charge` | `feature` | Parsed from `y7^1` → `1` |
| `neutral_loss` | `feature` | Suffix after the fragment charge, e.g. `-H2O` |
| `isotope` | — | Set to `0` (DIA-NN extracts monoisotopic targets) |
| `target_mz` | — | Not reported by DIA-NN XIC; null |
| `feature_ids` | — | Null unless the converter also links the trace to feature rows |
| `used_for_quantification` | — | Null when the producer does not mark it |
| `rt` | `rt` | Multiply by 60 (DIA-NN reports minutes) |
| `intensity` | `value` | Raw intensity |
| `mz` | — | Not reported by DIA-NN XIC; null |
| `label` | — | Set to `LFQ` for label-free DIA-NN output |
| `xic_id` | — | <code>&lt;run_file_name&gt;&#124;&lt;pr&gt;&#124;&lt;feature&gt;&#124;&lt;isotope&gt;&#124;&lt;compensation_voltage&gt;</code> |
| `is_decoy` | — | Optional, from the DIA-NN report/feature row |
| `additional_scores` | — | Null; DIA-NN XIC carries no trace-level scores |

DIA-NN also emits rows with `feature = index`, `rt = 0`, and `value = 0`; these are precursor chunk indexes, not measurements, and must be excluded.

The converter declares the trace selection in the file footer: `xic_selection=targets`, `xic_window=apex`, `xic_smoothed=false`, `xic_zero_points=kept`, `xic_rt_unit=seconds`, and `transition_format=mzPAF`, plus `xic_extraction_window_seconds` and `xic_qvalue_threshold` when provided.

## Protein Group Field Mappings

The Protein Group view captures protein-level quantification and inference results. The table below covers the three main supported tools.

| QPX Field | MaxQuant | DIA-NN | FragPipe |
| --- | --- | --- | --- |
| `pg_accessions` | Protein IDs, without the `REV__` decoys of a target group | Protein.Group | Protein ID + Indistinguishable Proteins |
| `pg_names` | Protein names | Protein.Names | Description |
| `gg_accessions` | Gene names | Genes | Gene |
| `grouped_runs` | Raw files of the experiment | Single run from Run | Raw files of the experiment or plex |
| `peptide_counts` | Unique peptides [exp], Peptides [exp] | Distinct Stripped.Sequence of the run, total and specific to the group | Unique Peptides [exp], Total Peptides [exp] |
| `feature_counts` | --- | Distinct precursors (peptidoform and charge) of the run, total and specific to the group | --- |
| `global_qvalue` | Q-value | Global.PG.Q.Value | --- |
| `label` | SDRF reporter channel, SILAC label or LFQ | Channel for plexDIA, LFQ otherwise | Reporter channel or LFQ |
| `intensity` | Intensity [exp], Intensity L/M/H [exp] (SILAC), or Reporter intensity | PG.Quantity | `<exp> Intensity`, `<exp> Total Intensity`, or `<exp> MaxLFQ Intensity` for LFQ. Reporter intensity for isobaric data |
| `additional_intensities` | LFQ intensity, iBAQ, MS/MS count; Ratio X/Y [normalized] [exp] (SILAC) | PG.MaxLFQ, PG.Normalised, PG.TopN, Genes.MaxLFQ, Genes.MaxLFQ.Unique, Genes.TopN, Genes.Quantity, Genes.Normalised | MaxLFQ (Unique) Intensity, Unique Intensity, Spectral Count, Unique Spectral Count, Total Spectral Count [exp] |
| `is_decoy` | Reverse | Decoy (`--report-decoys`; accessions prefixed `DECOY_`) | --- |
| `contaminant` | Potential contaminant, `Contaminant` before MaxQuant 1.5 | --- | --- |

## Top-Down Field Mappings

The top-down views ([PrSM](prsm.md), [Top-Down Proteoform](proteoform-composition.md)) read two producers:

- **TopPIC / TopMG** result XML. Both files use the same `prsm_list`/`prsm`/`proteoform` layout; the proteoform file reports one representative PrSM per proteoform.
- **Top-down mzIdentML** 1.2/1.3 (`qpxc convert mzidentml --top-down`). An intact proteoform is a `Peptide` whose `PeptideSequence` is the whole proteoform, with a `PeptideEvidence` naming the protein and the 1-based `start`/`end`.

| QPX Field | TopPIC element | mzIdentML | Notes |
| --- | --- | --- | --- |
| `prsm_id` | `prsm_id` | `SpectrumIdentificationItem@id` | TopPIC supplies it; mzIdentML derives it from the SII id, so charge hypotheses stay distinct |
| `run_file_name` | `file_name` | `SpectraData@location` | Stem without `_ms2`; `--run-file-name` overrides |
| `scan` | `spectrum_scan` | `SpectrumIdentificationResult@spectrumID` | One-element list; a TopPIC combined spectrum (`42 43`) keeps its first scan |
| `spectrum_id` / `spectrum_number` | `spectrum_id` / `spectrum_number` | — | Producer-specific |
| `sequence` | `proteo_db_seq`, else `proteo_match_seq` between the first and last dot | `Peptide/PeptideSequence`, with each located `SubstitutionModification` applied | Annotations removed; the residues inside `(...)` stay |
| `peptidoform` | `mass_shift_list` | `Peptide/Modification` | ProForma 2.x; a range or unlocated modification, or the mass of an unlocated substitution, is an unknown-position `[tag]?` prefix |
| `modifications` | `mass_shift_list[].alteration_list[].mod_residue.ptm`, and `trunc_n_term_mod` | `Modification/cvParam` | Composition only, empty `positions` |
| `modification_signature` | the same alterations | the same modifications, and an unlocated `SubstitutionModification` as `A->V` | Sorted mass-bearing tags; the identity-bearing composition |
| `mass_shifts` | `mass_shift_list[].mass_shift` | `Modification@location` | 1-based; TopPIC `[left_bp_pos + 1, right_bp_pos]`, mzIdentML a single residue |
| `n_terminal_form` | `prot_mod/name` | inferred from `PeptideEvidence@start/pre` + an N-terminal acetylation | `NONE` becomes null; open vocabulary |
| `charge` | — | `SpectrumIdentificationItem@chargeState` | TopPIC XML has no charge |
| `observed_mz` / `calculated_mz` | — | `@experimentalMassToCharge` / `@calculatedMassToCharge` | --- |
| `precursor_mass` | `ori_prec_mass` (else `precursor_mass`) | derived `(observed_mz - proton) * charge` | --- |
| `adjusted_precursor_mass` | `adjusted_prec_mass` | — | --- |
| `mass_error_ppm` | derived from `adjusted_prec_mass` and `proteoform_mass` | — | mzIdentML has no adjusted precursor mass |
| `protein_accessions` / `protein_accession` | `fasta_seq/seq_name` | `PeptideEvidence@dBSequence_ref` → `DBSequence@accession` | Bare UniProt accession; a decoy marker stays. mzIdentML lists every evidence; `protein_accession`, the termini and the flanks come from the smallest target accession |
| `protein_start` / `protein_end` | `start_pos` / `end_pos` | `PeptideEvidence@start/end` | TopPIC is 0-based; QPX is 1-based and inclusive |
| `prev_amino_acid` / `next_amino_acid` | the residues before the first and after the last dot of `proteo_match_seq` | `PeptideEvidence@pre/post` | Null at a protein terminus |
| `qvalue` | `fdr` | match-level q-value CV terms (PSM-level q-value, percolator Q value, MS-GF/MSPathFinder/OpenMS/ProSight match q-values) | PrSM-level; peptide-, protein-, proteoform- and isoform-level q-values and PEPs do not fill it |
| `proteoform_qvalue` | `proteoform_fdr` | — | Proteoform-level |
| `protein_qvalue` | `protein_fdr` | — | Newer TopPIC versions |
| `e_value` / `p_value` | `extreme_value/e_value` / `extreme_value/p_value` | — | --- |
| `pass_threshold` | — | `SpectrumIdentificationItem@passThreshold` | --- |
| `is_decoy` | accession marker | `PeptideEvidence@isDecoy` | mzIdentML: a decoy when every evidence is |
| `rt` | `fraction_feature_time_apex` (else `frac_feature_apex_time`, `rt`) | `SpectrumIdentificationResult/cvParam` scan start time | Seconds; a time in minutes (`unitName` or `unitAccession` `UO:0000031`) is converted |
| `mz_array` / `intensity_array` | `.msalign` peaks (not read) | the spectrum of the scan (an mzML `SpectraData@location`, else the run's mzML in `--mzml-dir`) | Attached only with `--mzml-dir` / `--include-spectra`; not for a combined spectrum or an index into an MGF |
| `sample_feature_id` / `intensity` | `sample_feature_id` / `sample_feature_inte` (else `frac_feature_*`) | — | mzIdentML has no quantification |
| `proteo_cluster_id` / `prot_id` | `proteo_cluster_id` / `prot_id` | — | Producer-specific; TopPIC's cluster groups PrSMs into a proteoform |
| `psm_count` | — | — | Count of the PrSMs of the proteoform |
| `proteoform_composition.intensity` | the proteoform file's `proteo_inte`, else the sum over the distinct features of the PrSMs | — | mzIdentML has no quantification |
| `grouped_runs` | `file_name` | `SpectraData@location` | The runs the PrSMs come from |
| `additional_scores` | `frac_feature_score`, `match_peak_num`, `match_fragment_num`, `norm_match_fragment_num`, `match_exp_frag_num`, `match_theo_frag_num`, `norm_match_theo_frag_num`, `extreme_value/*`, `rescore` | every numeric `SpectrumIdentificationItem/cvParam`, plus `rank` | --- |

!!! note "TopPIC writes -1 for a value it did not compute"
    A -1 retention time, feature, q-value (`fdr`, `proteoform_fdr`, `protein_fdr`), cluster id or proteoform intensity is read as null. A PrSM with a null q-value does not pass `--max-qvalue`.

!!! note "Charge is not in the TopPIC XML"
    TopPIC's PrSM XML carries masses, not charges; `charge`, `observed_mz` and `calculated_mz` stay null. Read the charge from the `.msalign` file if a workflow needs it.

!!! note "mzIdentML cannot localise to a range"
    `Modification@location` is one residue, and a `Modification` without a `location` states only the residue types the modification may sit on (`residues`), not a position. Such a modification stays in `modifications` and `cv_params` (`unlocated_modification`); it is not placed in `peptidoform` or `mass_shifts`.

!!! note "Tool version considerations"
    Column names may vary between tool versions. The mappings above reflect the commonly used versions at the time of writing:

    - **MaxQuant**: v2.x (`evidence.txt`, `proteinGroups.txt`)
    - **DIA-NN**: v1.8+ (`report.tsv`, `pg_matrix.tsv`)
    - **FragPipe**: v20+ (combined output files)

!!! tip "Adding support for a new tool"
    To add a converter for a new tool, implement a mapping from the tool's output columns to the QPX fields listed in the tables above. See the [PSM](psm.md), [Feature](feature.md), and [Protein Group](pg.md) schema pages for field type requirements and nullability constraints.
