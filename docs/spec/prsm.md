# Proteoform-Spectrum Matches (PrSM)

`prsm.parquet` holds the **top-down** identifications: one row per spectrum matched to an intact proteoform. A proteoform is a protein's termini and the combination of modifications on one molecule — the unit a top-down experiment measures, not a peptide from a digest.

!!! info "Top-down, not bottom-up"
    The [psm](psm.md) view is a peptide-spectrum match: a digested peptide, with sequence-level fields that assume a digest. A PrSM is the intact-proteoform counterpart and lives in this view. The two never share a table.

The YAML schema definition lives at `qpx/core/data/schemas/prsm.yaml` in the source repository.

## Use Cases

- **Proteoform identification**: report the intact proteoform each spectrum supports, with the precursor mass the spectrum was deconvoluted to.
- **Localisation evidence**: keep the mass shifts and the residue range each spectrum localises them to, separately from the proteoform's composition.
- **Error control per spectrum and per proteoform**: a PrSM-level q-value and a proteoform-level q-value are different claims and are different columns.

## The proteoform is a composition, the PrSM is a spectrum and a peptidoform

A proteoform's identity is its **composition**: the protein, the first and last residue, and the modifications. The localisation a spectrum supports — a residue or a range of residues — is evidence, not identity, so it is *not* part of `proteoform_composition_id`. The N-terminal form is an annotation too, not identity: a proteoform that starts at residue 2 has lost its initiator Met whether or not the producer labels it `NME`.

The **PrSM** is a different claim: one identification of one spectrum. Its identity is `run_file_name`, `scan`, `peptidoform` and `charge`, as the `psm` view is, so two positional isomers of one composition (K9-ac and K14-ac) matched to the same spectrum are two `prsm` rows that share one `proteoform_composition_id`. Without `peptidoform` in the identity the two isomers would collide on one derived `prsm_id`.

- `modification_signature` is the identity-bearing composition: the sorted, `;`-joined mass-bearing tags (e.g. `UNIMOD:36;UNIMOD:36;+15.9949`), with `N:`/`C:` prefixes for terminal modifications. It keeps apart modifications that share a name or have no accession (an open search reports both `+15.9949` and `+42.0106` as `No PTM`). A residue substitution without a position, which cannot be applied to `sequence`, enters it as its change (`A->V`) and `peptidoform` as its mass at an unknown position.
- `modifications` is the human-readable composition: one entry per modification occurrence, with an empty `positions` list.
- `modification_candidates` is the same column as in `psm`: every interpretation the producer considered, with `assigned` marking the one the peptidoform places and `alternative_group` joining mutually exclusive candidates.
- `mass_shifts` holds the localisation: each shift covers a 1-based range of the proteoform and lists the alterations that explain it. A producer that localises only to a residue writes `left_bp_pos = right_bp_pos`. `fragment_count` states how many matched fragment ions support the shift: `0` when only the precursor mass does, and null when the producer does not report it.
- A modification the spectrum localises only to a range keeps the range in `mass_shifts` and is written as an **unknown-position** ProForma tag (`[UNIMOD:36]?SEQ`), not on the range's first residue: placing two range-localised methylations on one lysine would state a molecule that cannot exist. A producer that cannot localise at all leaves it in `modifications` and names it in `cv_params` (`unlocated_modification`); it then has no `mass_shifts` entry to carry a `fragment_count`.
- `peptidoform` is ProForma 2.x of the proteoform, canonical to QPX (`[UNIMOD:<id>]` tags, unknown-position prefix).

Two spectra of one proteoform therefore share `proteoform_composition_id` even when they localise a shift differently, while their `prsm_id`s stay distinct.

### Mass shift and alteration fields

Both `prsm.mass_shifts` and `proteoform_composition.mass_shifts` use `list<mass_shift>`. Coordinates within the two structs are 1-based and inclusive, relative to the proteoform sequence.

| Struct | Field | Type | Description |
| --- | --- | --- | --- |
| `mass_shift` | `left_bp_pos`, `right_bp_pos` | int32 | First and last residue of the range |
| `mass_shift` | `shift` | float64 | Mass shift in daltons |
| `mass_shift` | `alterations` | list\<alteration\>, nullable | Alterations that explain the shift |
| `mass_shift` | `fragment_count` | int32, nullable | Number of supporting matched fragment ions. Zero means the precursor mass alone supports the shift. Null means the producer gives no count |
| `alteration` | `left_bp_pos`, `right_bp_pos` | int32 | First and last residue of the alteration's range |
| `alteration` | `alteration_type` | string | Producer's type. The TopPIC converter lowercases the source type and replaces spaces with underscores. The mzIdentML converter writes `modification` |
| `alteration` | `mass` | float64 | Mass change in daltons |
| `alteration` | `original_amino_acid`, `modified_amino_acid` | string, nullable | Original and modified residue as reported |
| `alteration` | `modification_name`, `modification_accession` | string, nullable | Modification name and controlled vocabulary accession, when known |

## Termini and the N-terminal form

`protein_start` and `protein_end` are 1-based and inclusive, and `protein_end - protein_start + 1 = len(sequence)`. `prev_amino_acid` and `next_amino_acid` are the residues flanking the proteoform in the protein, null at a protein terminus.

A spectrum can identify the protein and still leave a terminus unexplained, as with an unexplained truncation. Then `protein_start` or `protein_end` is null, `termini_determined` is `false`, and `proteoform_composition_id` is null because no composition spans unknown termini. `true` says both termini are known; null says the producer does not state it. A known end still gives the other (`start` or `end` from the sequence length).

`n_terminal_form` is the proteoform's N-terminal form (`NME` initiator-Met excision, `NME_ACETYLATION_<AA>`, `M_ACETYLATION`, …). It is an **open vocabulary**: producers name their own forms. The form is not a modification and is not in `modifications`; an N-terminal acetylation is written as the ProForma prefix `[UNIMOD:1]-`.

## Masses and error control

| Column | Meaning |
|--------|---------|
| `precursor_mass` | Deconvoluted precursor mass (Da), as the producer reported it; null when it cannot be determined reliably |
| `precursor_mass_qscore` | Confidence the producer assigns to the deconvoluted mass (state its scale in provenance) |
| `precursor_snr` | Signal-to-noise ratio of the precursor |
| `adjusted_precursor_mass` | Precursor mass after the producer adjusted it to the proteoform |
| `proteoform_mass` | Theoretical monoisotopic mass of the annotated proteoform |
| `proteoform_mass_source` | How the observed mass was determined: `precursor` or `complementary_fragment_pairs` (open vocabulary) |
| `mass_error_ppm` | `1e6 * (adjusted_precursor_mass - proteoform_mass) / proteoform_mass`; null without an adjusted precursor mass |
| `proteoform_level` | Level of the characterization on the five-level scale of Smith et al. 2019, in the producer's spelling |
| `qvalue` | PrSM-level q-value: error over spectra |
| `proteoform_qvalue` | Proteoform-level q-value: error over proteoforms |
| `protein_qvalue` | Protein-level q-value, when the producer reports one |
| `e_value` / `p_value` | Extreme-value statistics of the match; an E-value is not a probability and may exceed 1 |

A PrSM-level q-value does not control error over proteoforms: many true spectra collapse onto few true proteoforms while false spectra each make a false proteoform. A producer with only the PrSM-level estimate leaves `proteoform_qvalue` null.

## Schema

| Field | Description | Type | Required |
|-------|-------------|------|----------|
| `prsm_id` | Opaque identity; primary key | int64 | yes |
| `proteoform_composition_id` | The proteoform this spectrum matches (`proteoform_composition.proteoform_composition_id`); null when the termini are undetermined | int64, null | no |
| `run_file_name` | Run containing the spectrum | string | yes |
| `scan` | Scan number | list\<int32\> | yes |
| `spectrum_id` | Producer's spectrum index | int32, null | no |
| `spectrum_number` | Number of spectra the producer combined into the matched spectrum (TopPIC; 1 for a single spectrum) | int32, null | no |
| `sequence` | Unmodified proteoform sequence | string | yes |
| `peptidoform` | ProForma 2.x of the proteoform | string | yes |
| `modifications` | Modification composition (empty `positions`) | list\<modification\> | no |
| `modification_candidates` | Competing interpretations per position, as in `psm` | list\<modification_candidate\>, null | optional |
| `proteoform_level` | Five-level characterization class | string, null | no |
| `modification_signature` | Identity-bearing composition: sorted mass-bearing tags, `N:`/`C:` for termini, `A->V` for an unplaced substitution | string | yes |
| `charge` | Precursor charge; null when the producer reports none | int16, null | no |
| `observed_mz` / `calculated_mz` | Measured and theoretical precursor m/z | float64, null | no |
| `precursor_mass` | Deconvoluted precursor mass (Da), or `(observed_mz - proton) * charge` | float64, null | yes |
| `precursor_mass_qscore` / `precursor_snr` | Producer's confidence in the deconvoluted mass, and its S/N | float64, null | no |
| `adjusted_precursor_mass` | Precursor mass adjusted to the proteoform (Da) | float64, null | no |
| `proteoform_mass` | Theoretical mass of the proteoform (Da) | float64, null | no |
| `proteoform_mass_source` | How the observed mass was determined (`precursor`, `complementary_fragment_pairs`) | string, null | no |
| `mass_error_ppm` | Mass error in ppm | float64, null | no |
| `protein_accessions` | Bare accessions of the protein | list\<string\> | yes |
| `protein_start` / `protein_end` | 1-based, inclusive termini; null when undetermined | int32, null | no |
| `termini_determined` | Whether both termini are resolved | bool, null | no |
| `prev_amino_acid` / `next_amino_acid` | Flanking residues; null at a terminus | string, null | no |
| `n_terminal_form` | Protein N-terminal form (open vocabulary) | string, null | no |
| `mass_shifts` | Localisation of the modifications | list\<mass_shift\>, null | no |
| `variable_ptm_num` / `unexpected_ptm_num` | Producer's modification counts | int32, null | no |
| `qvalue` | PrSM-level q-value | float64, null | no |
| `proteoform_qvalue` | Proteoform-level q-value | float64, null | no |
| `protein_qvalue` | Protein-level q-value | float64, null | no |
| `e_value` / `p_value` | Extreme-value statistics | float64, null | no |
| `pass_threshold` | Whether the match passed the producer's threshold | bool, null | no |
| `is_decoy` | Decoy match | bool | yes |
| `rt` | Retention time (seconds) of the feature's apex | float32, null | no |
| `sample_feature_id` | Producer's LC-MS feature id (not a QPX `feature.feature_id`) | int64, null | no |
| `intensity` | Intensity of that feature | float32, null | no |
| `label` | Channel of the quantity. TopPIC writes `LFQ` for label-free output. mzIdentML top-down writes null for identification-only output | string, null | no |
| `mz_array` / `intensity_array` | Peak m/z and intensity of the spectrum | list\<float32\>, null | optional |
| `charge_array` / `ion_type_array` | Charge and type of each annotated fragment ion | list\<int32\>/list\<string\>, null | optional |
| `proteo_cluster_id` | Producer's cluster of proteoforms | int64, null | no |
| `prot_id` | Producer's protein id | int64, null | no |
| `additional_scores` | Other identification scores | list\<score\> | no |
| `cv_params` | CV parameters | list\<cv_param\> | no |

!!! note "Spectrum content"
    `mz_array` and `intensity_array` are optional and hold **all peaks** of the spectrum, like the `psm` arrays: the converters attach them only when asked (`qpxc convert toppic --mzml-dir`, `qpxc convert mzidentml --top-down --include-spectra`), and the file footer then declares `spectrum_content=all_peaks`. The spectrum file is the raw mzML, while the identification was made on the deconvoluted `.msalign`; the two are not the same peak list. An mzML holds no deconvoluted mass or fragment charge, so the top-down converters leave `charge_array` and `ion_type_array` null: they are for a producer that reports the charges and types of the fragments it matched, as a deconvoluted spectrum file does.

## Validation

Under `qpxc validate` (strict):

- `qvalue`, `proteoform_qvalue`, `protein_qvalue` and `p_value` are finite and in [0, 1];
- `protein_start >= 1`, `protein_start <= protein_end`, and `protein_end - protein_start + 1 = len(sequence)` for rows whose termini are determined;
- `termini_determined` is false exactly when a terminus is null, and `proteoform_composition_id` is null then;
- `modifications[].positions` is empty (the localisation is in `mass_shifts`);
- `mass_shifts[].left_bp_pos` and `right_bp_pos` are 1-based, not reversed, and `right_bp_pos <= len(sequence)`;
- `run_file_name` names a run in [run](run.md) when the dataset has a run view;
- a populated `proteoform_composition_id` resolves to a [proteoform_composition](proteoform-composition.md) row when the dataset has that view.

## Python API

```python
import qpx

ds = qpx.open_dataset("qpx_output/")

# Spectra of one proteoform (its opaque id comes from the proteoform view)
proteoform = ds.proteoform_composition.by_protein("P02313").to_df().iloc[0]
print(ds.prsm.by_proteoform_composition(int(proteoform.proteoform_composition_id)).to_df()[["scan", "qvalue", "mass_error_ppm"]])

# Confident PrSMs of one protein
print(ds.prsm.by_protein("P02313").confident(0.01).to_df())
```

## Relationship to Other Views

- `proteoform_composition_id` names the [proteoform_composition](proteoform-composition.md) row: the composition, with its proteoform-level q-value and quantity.
- `run_file_name` links to [run](run.md); the top-down converters write a minimal run view without sample channels, so [sample](sample.md) joins only after an SDRF or PDC metadata adds them.
- The bottom-up [psm](psm.md), [feature](feature.md) and [pg](pg.md) views do not describe top-down data; a dataset has one or the other.
