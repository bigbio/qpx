# Proteoform-Spectrum Matches (PrSM)

`prsm.parquet` holds the **top-down** identifications: one row per spectrum matched to an intact proteoform. A proteoform is a protein's termini and the combination of modifications on one molecule — the unit a top-down experiment measures, not a peptide from a digest.

!!! info "Top-down, not bottom-up"
    The [psm](psm.md) view is a peptide-spectrum match: a digested peptide, with sequence-level fields that assume a digest. A PrSM is the intact-proteoform counterpart and lives in this view. The two never share a table.

The YAML schema definition lives at `qpx/core/data/schemas/prsm.yaml` in the source repository.

## Use Cases

- **Proteoform identification**: report the intact proteoform each spectrum supports, with the precursor mass the spectrum was deconvoluted to.
- **Localisation evidence**: keep the mass shifts and the residue range each spectrum localises them to, separately from the proteoform's composition.
- **Error control per spectrum and per proteoform**: a PrSM-level q-value and a proteoform-level q-value are different claims and are different columns.

## The proteoform is a composition

A proteoform's identity is its **composition**: the protein, the first and last residue, and the modifications. The localisation a spectrum supports — a residue or a range of residues — is evidence, not identity, so it is *not* part of `proteoform_id`. The N-terminal form and the channel label are annotations too, not identity: a proteoform that starts at residue 2 has lost its initiator Met whether or not the producer labels it `NME`.

- `modification_signature` is the identity-bearing composition: the sorted, `;`-joined mass-bearing tags (e.g. `UNIMOD:36;UNIMOD:36;+15.9949`), with `N:`/`C:` prefixes for terminal modifications. It keeps apart modifications that share a name or have no accession (an open search reports both `+15.9949` and `+42.0106` as `No PTM`). A residue substitution without a position, which cannot be applied to `sequence`, enters it as its change (`A->V`) and `peptidoform` as its mass at an unknown position.
- `modifications` is the human-readable composition: one entry per modification occurrence, with an empty `positions` list.
- `mass_shifts` holds the localisation: each shift covers a 1-based range of the proteoform and lists the alterations that explain it. A producer that localises only to a residue writes `left_bp_pos = right_bp_pos`.
- A modification the spectrum localises only to a range keeps the range in `mass_shifts` and is written as an **unknown-position** ProForma tag (`[UNIMOD:36]?SEQ`), not on the range's first residue: placing two range-localised methylations on one lysine would state a molecule that cannot exist. A producer that cannot localise at all leaves it in `modifications` and names it in `cv_params` (`unlocated_modification`).
- `peptidoform` is ProForma 2.x of the proteoform, canonical to QPX (`[UNIMOD:<id>]` tags, unknown-position prefix).

Two spectra of one proteoform therefore share `proteoform_id` even when they localise a shift differently.

## Termini and the N-terminal form

`protein_start` and `protein_end` are 1-based and inclusive, and `protein_end - protein_start + 1 = len(sequence)`. `prev_amino_acid` and `next_amino_acid` are the residues flanking the proteoform in the protein, null at a protein terminus.

`n_terminal_form` is the proteoform's N-terminal form (`NME` initiator-Met excision, `NME_ACETYLATION_<AA>`, `M_ACETYLATION`, …). It is an **open vocabulary**: producers name their own forms. The form is not a modification and is not in `modifications`; an N-terminal acetylation is written as the ProForma prefix `[UNIMOD:1]-`.

## Masses and error control

| Column | Meaning |
|--------|---------|
| `precursor_mass` | Deconvoluted precursor mass (Da), as the producer reported it |
| `adjusted_precursor_mass` | Precursor mass after the producer adjusted it to the proteoform |
| `proteoform_mass` | Theoretical monoisotopic mass of the annotated proteoform |
| `mass_error_ppm` | `1e6 * (adjusted_precursor_mass - proteoform_mass) / proteoform_mass`; null without an adjusted precursor mass |
| `qvalue` | PrSM-level q-value: error over spectra |
| `proteoform_qvalue` | Proteoform-level q-value: error over proteoforms |
| `protein_qvalue` | Protein-level q-value, when the producer reports one |
| `e_value` / `p_value` | Extreme-value statistics of the match; an E-value is not a probability and may exceed 1 |

A PrSM-level q-value does not control error over proteoforms: many true spectra collapse onto few true proteoforms while false spectra each make a false proteoform. A producer with only the PrSM-level estimate leaves `proteoform_qvalue` null.

## Schema

| Field | Description | Type | Required |
|-------|-------------|------|----------|
| `prsm_id` | Opaque identity; primary key | int64 | yes |
| `proteoform_id` | The proteoform this spectrum matches (`td_proteoform.proteoform_id`) | int64 | yes |
| `run_file_name` | Run containing the spectrum | string | yes |
| `scan` | Scan number | list\<int32\> | yes |
| `spectrum_id` | Producer's spectrum index | int32, null | no |
| `spectrum_number` | Number of spectra the producer combined into the matched spectrum (TopPIC; 1 for a single spectrum) | int32, null | no |
| `sequence` | Unmodified proteoform sequence | string | yes |
| `peptidoform` | ProForma 2.x of the proteoform | string | yes |
| `modifications` | Modification composition (empty `positions`) | list\<modification\> | no |
| `modification_signature` | Identity-bearing composition: sorted mass-bearing tags, `N:`/`C:` for termini, `A->V` for an unplaced substitution | string | yes |
| `charge` | Precursor charge; null when the producer reports none | int16, null | no |
| `observed_mz` / `calculated_mz` | Measured and theoretical precursor m/z | float64, null | no |
| `precursor_mass` | Deconvoluted precursor mass (Da), or `(observed_mz - proton) * charge` | float64 | yes |
| `adjusted_precursor_mass` | Precursor mass adjusted to the proteoform (Da) | float64, null | no |
| `proteoform_mass` | Theoretical mass of the proteoform (Da) | float64, null | no |
| `mass_error_ppm` | Mass error in ppm | float64, null | no |
| `protein_accessions` | Bare accessions of the protein | list\<string\> | yes |
| `protein_start` / `protein_end` | 1-based, inclusive termini | int32 | yes |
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
| `label` | Channel/label of the quantity | string, null | no |
| `mz_array` / `intensity_array` | Peak m/z and intensity of the spectrum | list\<float32\>, null | no |
| `proteo_cluster_id` | Producer's cluster of proteoforms | int64, null | no |
| `prot_id` | Producer's protein id | int64, null | no |
| `additional_scores` | Other identification scores | list\<score\> | no |
| `cv_params` | CV parameters | list\<cv_param\> | no |

!!! note "Spectrum content"
    `mz_array` and `intensity_array` are optional and hold **all peaks** of the spectrum, like the `psm` arrays: the converters attach them only when asked (`qpxc convert toppic --mzml-dir`, `qpxc convert mzidentml --top-down --include-spectra`), and the file footer then declares `spectrum_content=all_peaks`. The spectrum file is the raw mzML, while the identification was made on the deconvoluted `.msalign`; the two are not the same peak list. An mzML holds no deconvoluted mass or fragment charge, so `prsm` has no `charge_array` or `ion_type_array`.

## Validation

Under `qpxc validate` (strict):

- `qvalue`, `proteoform_qvalue`, `protein_qvalue` and `p_value` are finite and in [0, 1];
- `protein_start >= 1`, `protein_start <= protein_end`, and `protein_end - protein_start + 1 = len(sequence)`;
- `modifications[].positions` is empty (the localisation is in `mass_shifts`);
- `mass_shifts[].left_bp_pos` and `right_bp_pos` are 1-based, not reversed, and `right_bp_pos <= len(sequence)`;
- `run_file_name` names a run in [run](run.md) when the dataset has a run view;
- a populated `proteoform_id` resolves to a [td_proteoform](td-proteoform.md) row when the dataset has that view.

## Python API

```python
import qpx

ds = qpx.open_dataset("qpx_output/")

# Spectra of one proteoform (its opaque id comes from the proteoform view)
proteoform = ds.td_proteoform.by_protein("P02313").to_df().iloc[0]
print(ds.prsm.by_proteoform(int(proteoform.proteoform_id)).to_df()[["scan", "qvalue", "mass_error_ppm"]])

# Confident PrSMs of one protein
print(ds.prsm.by_protein("P02313").confident(0.01).to_df())
```

## Relationship to Other Views

- `proteoform_id` names the [td_proteoform](td-proteoform.md) row: the composition, with its proteoform-level q-value and quantity.
- `run_file_name` links to [run](run.md); the top-down converters write a minimal run view without sample channels, so [sample](sample.md) joins only after an SDRF or PDC metadata adds them.
- The bottom-up [psm](psm.md), [feature](feature.md) and [pg](pg.md) views do not describe top-down data; a dataset has one or the other.
