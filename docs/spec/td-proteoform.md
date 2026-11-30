# Top-Down Proteoforms

`td_proteoform.parquet` holds the **top-down** proteoforms: one row per proteoform (a protein's termini and modification combination) per quantification unit (grouped runs × label). It is the top-down counterpart of [pg](pg.md): the analyte the experiment quantifies, with an error-controlled claim.

!!! warning "Not the `proteoform` view"
    [`proteoform`](proteoform.md) reports sequence-entry members of protein families (canonical, isoform, variant, chain) from peptide evidence — a proteogenomics view. `td_proteoform` reports **intact** proteoforms, whose identity is a combination of modifications on one molecule. The two are different claims and different files.

The YAML schema definition lives at `qpx/core/data/schemas/td_proteoform.yaml` in the source repository.

## Use Cases

- **Proteoform quantification**: quantify each intact proteoform per run or channel, from the features its spectra belong to.
- **Error control over proteoforms**: report a proteoform-level q-value, the claim a top-down search controls.
- **Proteoform catalogues**: group spectra into proteoforms without a sequence-level join, through `proteoform_id`.

## Identity: composition, not localisation

`proteoform_id` is derived from the **composition**: `protein_accession`, `sequence`, `protein_start`, `protein_end`, `n_terminal_form`, `modifications` and `label`. The localisation of a modification — the residue or range of residues the spectra support — is evidence and is in `mass_shifts`, so the spectra of one proteoform share its id however each localises a shift.

`modifications` is therefore the composition: one entry per modification occurrence, with an empty `positions` list. `peptidoform` is ProForma 2.x of the **representative** localisation (a range is placed on its first residue; see [PrSM](prsm.md#the-proteoform-is-a-composition)).

!!! note "One row per proteoform and label"
    `grouped_runs` lists the runs the quantity spans. A producer that quantifies one proteoform under one label in disjoint run groups must partition the dataset: QPX keeps one row per (proteoform, label), as `pg` does.

## Schema

| Field | Description | Type | Required |
|-------|-------------|------|----------|
| `proteoform_id` | Opaque identity; primary key | int64 | yes |
| `sequence` | Unmodified proteoform sequence | string | yes |
| `peptidoform` | ProForma 2.x of the representative localisation | string | yes |
| `modifications` | Modification composition (empty `positions`) | list\<modification\> | no |
| `protein_accession` | Bare accession of the protein | string | yes |
| `protein_start` / `protein_end` | 1-based, inclusive termini | int32 | yes |
| `prev_amino_acid` / `next_amino_acid` | Flanking residues; null at a terminus | string, null | no |
| `n_terminal_form` | Protein N-terminal form (open vocabulary) | string, null | no |
| `mass_shifts` | Localisation of the modifications | list\<mass_shift\>, null | no |
| `proteoform_mass` | Theoretical mass of the proteoform (Da) | float64, null | no |
| `proteoform_qvalue` | Proteoform-level q-value | float64, null | no |
| `psm_count` | PrSMs at their cutoff that support the proteoform | int32, null | no |
| `is_decoy` | Decoy proteoform | bool | yes |
| `grouped_runs` | Runs grouped into this quantification unit | list\<string\> | yes |
| `label` | Channel/label of the quantity; null for label-free | string, null | no |
| `intensity` | Summed intensity of the proteoform's features | float32, null | no |
| `proteo_cluster_id` | Producer's cluster of proteoforms | int64, null | no |
| `prot_id` | Producer's protein id | int64, null | no |
| `additional_intensities` | Other quantities for this label | list\<additional_intensity\> | no |
| `additional_scores` | Additional scores | list\<score\> | no |
| `cv_params` | CV parameters | list\<cv_param\> | no |

## Validation

Under `qpxc validate` (strict):

- `proteoform_qvalue` is finite and in [0, 1];
- `protein_start >= 1`, `protein_start <= protein_end`, and `protein_end - protein_start + 1 = len(sequence)`;
- `modifications[].positions` is empty;
- `mass_shifts[].left_bp_pos` and `right_bp_pos` are 1-based, within the proteoform, and ordered;
- every element of `grouped_runs` names a run in [run](run.md);
- a populated `proteoform_id` is the id [prsm](prsm.md) rows carry.

## Python API

```python
import qpx

ds = qpx.open_dataset("PXD014414/")

# Proteoforms at 1% proteoform-level q-value
print(ds.td_proteoform.confident(0.01).to_df()[["protein_accession", "peptidoform", "intensity"]])

# The spectra supporting one proteoform
proteoform = ds.td_proteoform.by_protein("P02313").to_df().iloc[0]
print(ds.prsm.by_proteoform(proteoform.proteoform_id).to_df())
```

## Relationship to Other Views

- [prsm](prsm.md) rows carry the proteoform's id; a proteoform's spectra are one query away.
- `grouped_runs` links to [run](run.md), and through `run.samples` to [sample](sample.md).
- `proteoform` is a different concept (sequence-entry family members from peptides); see the warning above.
