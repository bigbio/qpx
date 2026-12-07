# Top-Down Proteoform Compositions

`proteoform_composition.parquet` holds the **top-down** proteoform compositions: one row per proteoform (a protein's termini and modification combination) per quantification unit (grouped runs × label). It is the top-down counterpart of [pg](pg.md): the analyte the experiment quantifies, with an error-controlled claim.

!!! warning "Not the `proteoform` view"
    [`proteoform`](proteoform.md) reports sequence-entry members of protein families (canonical, isoform, variant, chain) from peptide evidence — a proteogenomics view. `proteoform_composition` reports **intact** proteoforms, whose identity is a combination of modifications on one molecule. The two are different claims and different files. The top-down view is named for what its identity states — a composition, not a fully localised molecule — and [prsm](prsm.md) reports the spectra that support it.

The YAML schema definition lives at `qpx/core/data/schemas/proteoform_composition.yaml` in the source repository.

## Use Cases

- **Proteoform quantification**: quantify each intact proteoform per run or channel, from the features its spectra belong to.
- **Error control over proteoforms**: report a proteoform-level q-value, the claim a top-down search controls.
- **Proteoform catalogues**: group spectra into proteoforms without a sequence-level join, through `proteoform_composition_id`.

## Identity: composition and quantification unit, not localisation

`proteoform_composition_id` is derived from the **composition** — `protein_accession`, `sequence`, `protein_start`, `protein_end` and `modification_signature` (the sorted mass-bearing tags, with `N:`/`C:` for terminal modifications and a residue substitution without a position as `A->V`) — and from the **quantification unit**, `grouped_runs` and `label`, as the `pg` identity is. The localisation of a modification — the residue or range of residues the spectra support — is evidence and is in `mass_shifts`, so the spectra of one proteoform share its id however each localises a shift. The N-terminal form is an annotation, not identity: a proteoform that starts at residue 2 has lost its initiator Met whether or not the producer labels it `NME`.

A producer that groups spectra into proteoforms itself gives every spectrum of a group the composition of the group's representative. TopPIC refines an unknown mass shift per spectrum, so the spectra of one of its proteoform clusters differ in the shift's last digits; each `prsm` keeps its own shift, and `proteoform_composition_id` names the cluster's proteoform composition (see [TopPIC](../guide/convert.md#toppic-description)).

`modifications` is the human-readable composition: one entry per modification occurrence, with an empty `positions` list. `peptidoform` is ProForma 2.x of the **representative** localisation (a range is an unknown-position `[tag]?` prefix; see [PrSM](prsm.md#the-proteoform-is-a-composition-the-prsm-is-a-spectrum-and-a-peptidoform)).

!!! note "One row per proteoform composition per unit"
    `grouped_runs` and `label` are part of the identity, as in `pg` and the bottom-up `proteoform` view: a labeled producer writes one row per channel, and a proteoform quantified in disjoint run groups is one row per group. `prsm.proteoform_composition_id` names the row of its own `run_file_name`'s unit and label, which strict validation checks when both views are present. Co-isolated positional isomers are separate `prsm` rows that share one composition row: `psm_count` counts supporting `prsm` rows (a spectrum with two isomers counts twice), and the intensity of a feature is not summed again across those rows.

## Protein-level and PrSM-level evidence

`proteoform_qvalue` is the proteoform-level claim; `psm_count` says how many PrSMs support the composition, and `intensity` sums the distinct features they belong to. `proteoform_mass` is the theoretical mass of the annotated composition. Per-spectrum masses, the precursor-mass confidence and the localization evidence belong to [prsm](prsm.md).

## Schema

| Field | Description | Type | Required |
|-------|-------------|------|----------|
| `proteoform_composition_id` | Opaque identity; primary key | int64 | yes |
| `sequence` | Unmodified proteoform sequence | string | yes |
| `peptidoform` | ProForma 2.x of the representative localisation | string | yes |
| `modifications` | Modification composition (empty `positions`) | list\<modification\> | no |
| `modification_signature` | Identity-bearing composition: sorted mass-bearing tags, `N:`/`C:` for termini, `A->V` for an unplaced substitution | string | yes |
| `protein_accession` | Bare accession of the protein | string | yes |
| `protein_start` / `protein_end` | 1-based, inclusive termini | int32 | yes |
| `prev_amino_acid` / `next_amino_acid` | Flanking residues; null at a terminus | string, null | no |
| `n_terminal_form` | Protein N-terminal form (open vocabulary) | string, null | no |
| `mass_shifts` | Localisation of the modifications, using the shared [mass shift and alteration fields](prsm.md#mass-shift-and-alteration-fields) | list\<mass_shift\>, null | no |
| `proteoform_mass` | Theoretical mass of the proteoform (Da) | float64, null | no |
| `proteoform_qvalue` | Proteoform-level q-value | float64, null | no |
| `psm_count` | Supporting `prsm` rows (one per identification hypothesis) | int32, null | no |
| `is_decoy` | Decoy proteoform | bool | yes |
| `grouped_runs` | Runs grouped into this quantification unit; part of the identity | list\<string\> | yes |
| `label` | Channel of the quantity and part of the identity, as in `pg`. TopPIC writes `LFQ` for label-free output. mzIdentML top-down writes null for identification-only output | string, null | no |
| `intensity` | Sum of the distinct features' intensities; null when none | float32, null | no |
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
- `mass_shifts[].left_bp_pos` and `right_bp_pos` are 1-based, not reversed, and `right_bp_pos <= len(sequence)`;
- every element of `grouped_runs` names a run in [run](run.md);
- a populated `proteoform_composition_id` is the id [prsm](prsm.md) rows carry, and each `prsm.proteoform_composition_id` names the row whose `grouped_runs` contain its run and whose `label` matches.

## Python API

```python
import qpx

ds = qpx.open_dataset("qpx_output/")

# Proteoforms at 1% proteoform-level q-value
print(ds.proteoform_composition.confident(0.01).to_df()[["protein_accession", "peptidoform", "intensity"]])

# The spectra supporting one proteoform (its opaque id comes from this view)
proteoform = ds.proteoform_composition.by_protein("P02313").to_df().iloc[0]
print(ds.prsm.by_proteoform_composition(int(proteoform.proteoform_composition_id)).to_df())
```

## Relationship to Other Views

- [prsm](prsm.md) rows carry the proteoform's id; a proteoform's spectra are one query away.
- `grouped_runs` links to [run](run.md); the top-down converters write a minimal run view without sample channels, so [sample](sample.md) joins only after an SDRF or PDC metadata adds them.
- `proteoform` is a different concept (sequence-entry family members from peptides); see the warning above.
