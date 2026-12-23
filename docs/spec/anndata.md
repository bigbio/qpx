# AnnData Concepts

QPX uses [AnnData](https://anndata.readthedocs.io/) (`.h5ad`) as the primary format for expression views -- both [Absolute Expression](absolute.md) and [Differential Expression](differential.md). This page describes the general AnnData conventions shared across expression views.

## Why AnnData?

AnnData is the standard interchange format for the [scverse](https://scverse.org/) ecosystem (scanpy, scvi-tools, muon). It provides:

- **Matrix-form representation** (samples x proteins) natural for expression data
- **Multi-layer storage** for alternative quantifications (raw, normalized, log-transformed)
- **Structured metadata** for samples (`obs`), proteins (`var`), and unstructured data (`uns`)
- **HDF5 backend** for efficient storage and partial reads
- **Ecosystem interop** with scanpy plotting, scvi-tools, muon multi-omics, and Lamin.ai

## AnnData structure overview

```text
AnnData
  X            (n_obs x n_vars)    Primary data matrix
  obs          (n_obs x ...)       Observation (sample) metadata
  var          (n_vars x ...)      Variable (protein) metadata
  layers       (n_obs x n_vars)    Alternative quantification matrices
  uns          (dict)              Unstructured metadata (DE results, file metadata)
  obsm/varm    (optional)          Embeddings and dimensionality reductions
```

![AnnData structure diagram](../images/anndata.png)

## Conventions

### obs index = sample accession

The `obs` index uses sample accessions from the SDRF. Sample-level metadata (organism, tissue, disease, replicate info) is stored as columns in `obs`.

### var index = protein accession

The `var` index uses UniProt protein accessions. Protein-level metadata (gene names) is stored as columns in `var`.

### X = primary quantification

The primary quantification matrix occupies `X`. For absolute expression, this is `ibaq_log`. The choice of log-transformed values as the primary matrix follows the scRNA-seq convention where `X` holds log-normalized counts.

### layers = alternative quantifications

Additional quantification types are stored as AnnData layers. Each layer has the same dimensions as `X` (samples x proteins).

### uns = file metadata + DE results

File-level metadata (QPX version, project accession, creation date) and differential expression results are stored in `uns`.

## File naming

Expression AnnData files follow the QPX naming convention:

| View | Extension | Example |
|------|-----------|---------|
| Absolute Expression | `.ae.h5ad` | `PXD000000.ae.h5ad` |
| Differential Expression | `.de.h5ad` | `PXD000000.de.h5ad` |

## Reading and writing

### Reading

```python
import anndata as ad

# Read AE data
adata = ad.read_h5ad("PXD000000.ae.h5ad")
print(adata)
# AnnData object with n_obs x n_vars = 120 x 5432
#     obs: 'organism', 'organism_part', 'disease', ...
#     var: 'gene_name'
#     layers: 'ibaq_raw', 'ibaq_ppb', 'copies_per_cell', 'concentration_nm'
```

### Writing

```python
adata.write("PXD000000.ae.h5ad")
```

### Using the QPX library API (proposed)

```python
# AE
ae = project.ae()
adata = ae.to_anndata(x_column="ibaq_log")

# DE
de = project.de()
adata.uns["de_results"] = de.to_de_results()

# Save combined
adata.write("PXD000000.ae.h5ad")
```

## Missing values

In a dense matrix (`.ae.h5ad`, `design_matrix()`), a protein not detected in a sample is `NaN`, as in the long-to-matrix pivots of scRNA-seq tools.

The modalities of a `.h5mu` file are sparse: **a cell without a stored value is not measured**, and a stored value is a measurement, including an explicit `0`. `X.toarray()` turns the cells not stored into `0`, so to compute with missing values take the matrix through NaN first:

```python
import numpy as np

dense = np.full(modality.shape, np.nan)
stored = modality.X.tocoo()
dense[stored.row, stored.col] = stored.data
```

`qpx` converters write a missing quantity as null or no entry, never as `0`, and `imputed_mask` flags cells a tool imputed ([Missing values](intensities.md#missing-values)).

## Multi-omics integration

AnnData enables integration of proteomics data with other omics modalities:

- **CITE-seq + bulk proteomics**: Concatenate protein-level AnnData objects from different technologies.
- **muon**: Use `muon.MuData` to combine proteomics and transcriptomics AnnData objects.
- **Lamin.ai**: Register QPX AnnData output as a Lamin Artifact with schema validation and ontology-backed labels.

## MuData (`.h5mu`) {#mudata-h5mu}

Converters that produce expression output also emit a single combined **MuData** container, `<prefix>.h5mu`, that bundles the per-precursor and per-protein matrices (and the standalone expression views, when present) into one multi-modal object for the scverse / `muon` ecosystem. It is written by `qpx/mudata.py` (`build_mudata`), with gzip-compressed (level 4) datasets that `mudata`, `muon` and h5py read as they are, in backed mode too.

### Modalities

| Modality (`mdata.mod[...]`) | `obs` (rows) | `var` (columns) | `X` |
|---|---|---|---|
| `precursors` | run (`run_file_name`), with its `run.samples` entry (`sample_accession`, `label`, replicates) and run columns | precursor identity <code>peptidoform&#124;charge</code> | sparse precursor intensity matrix |
| `proteins` | quantification unit (`grouped_runs`), with the sample of its label and run columns joined over its runs | protein group, its sorted `pg_accessions` joined by `;` (with `anchor_protein` and `gene_name` in `var`) | sparse protein-group intensity matrix |
| `expression` | Absolute Expression observations | AE variables | Absolute Expression matrix (loaded from the AE view when present) |
| `differential` | Differential Expression observations | DE variables | Differential Expression matrix (loaded from the DE view when present) |

A modality is included only when its source data is available, so a given `.h5mu` may carry a subset of these four.

Converters write every label as its own observation (`run|label` for precursors, `grouped_runs|label` for proteins). `build_mudata()` keeps label-free data at one observation per run (or unit) unless `all_intensity_labels=True`; multiplexed data (TMT, iTRAQ, plexDIA) is always expanded over its channels.

### Protein observations are quantification units

A protein-group quantity exists once per [quantification unit](data-model.md#quantification-units-fractions-one-grouped_runs-one-quantity-per-label), the `grouped_runs` set of fractions aggregated together, and label. Each unit and label is one `proteins` observation, named by its distinct member runs, sorted and joined by `;` (`F1;F2;F3`, or `F1;F2;F3|TMT126` when expanded over channels); an unfractionated unit keeps its run name. When `obs` is expanded over channels, its `grouped_runs` and `intensity_label` columns hold the unit name and the label. qpx 1.2.0 and earlier called this column `run_file_name`; qpx 1.3.0 renamed it to `grouped_runs`. The converters always write the expanded form, so the column is `grouped_runs` in every converter-written `.h5mu`, unfractionated ones included. A pg row with an empty `grouped_runs` belongs to no unit and is left out. The sample comes from any member run that carries the label (they are fractions of one sample context), and `run_accession`, `fraction` and `instrument` are joined over the member runs with `;`. `biological_replicate` and `technical_replicate` are left empty when the member runs disagree, as when a producer groups the injections of a sample into one unit. Precursors stay per run, since a feature is measured in one raw file.

### Variables, cells and layers

- **Protein groups.** A `proteins` variable is a protein group, keyed by its sorted `pg_accessions` joined by `;`, since two groups can be led by the same protein; `var` carries its `anchor_protein` and `gene_name`.
- **Sample metadata.** `obs` carries the sample of each run and label from `run.samples` and its characteristics from `sample.parquet` (organism, disease, ...), when present.
- **Global axes.** The MuData's own `obs` and `var` hold the columns of each modality's, prefixed with its name (`proteins:sample_accession`, `proteins:anchor_protein`), whichever `mudata` version writes the file.
- **Cells.** `X` is sparse: a cell that was not quantified, such as an entry with a null intensity, is not stored.
- **Layers.** `X` holds the primary `intensity`, the tool's unnormalised quantity (MaxQuant `Intensity`, DIA-NN `PG.Quantity`, FragPipe razor `Intensity`; see the tool mappings in [Protein Group](pg.md#recommended-intensity-names) and [Feature](feature.md)). Each additional intensity (`additional_intensities`, such as `maxlfq`, `lfq` or `ibaq`) is a layer named after its `intensity_name`, on the observations and variables of `X`, with repeated cells combined as in `X`. A cell the tool imputed is 1 in the layer `imputed_mask`, present when any is (`feature.imputed_labels`, `pg.is_imputed`).

### Decoys and repeated cells

Decoy precursors and protein groups are left out by default. `build_mudata(ds, include_decoys=True)` keeps them and adds a boolean `is_decoy` column to each modality's `var`; `mdata.uns["qpx_include_decoys"]` records the choice.

Several values can land in one matrix cell, such as two features of one precursor in one run (a MaxQuant MS/MS and a match-between-runs feature). They are combined with `build_mudata(ds, duplicates="sum")` (the default) or `duplicates="mean"`. Each modality's `uns["qpx_duplicates"]` records the aggregation and the number of such cells, and the build logs a warning when there are any.

### Cross-modality mapping

`mdata.varp["feature_mapping"]` is a sparse precursor↔protein adjacency matrix over the concatenated `var` axis: each non-zero entry links a `precursors` column to the `proteins` column(s) of the groups its features belong to, derived from `feature.pg_accessions`.

### Identity note

The `precursors` modality's `var_names` is the cross-run precursor identity `peptidoform|charge`. This intentionally collapses the per-run `feature_id` rows of the row-level `feature` view (the same precursor measured across multiple runs) into a single matrix column. `feature_id` remains the primary key of the `feature` view; the MuData `var` axis is a coarser, analysis-oriented identity. The `qpx_version` is stored under `mdata.uns` (see [Versioning](versioning.md)).

## Further reading

- [Absolute Expression](absolute.md) -- AE-specific AnnData schema and examples
- [Differential Expression](differential.md) -- DE-specific AnnData schema and examples
- [AnnData documentation](https://anndata.readthedocs.io/) -- Official AnnData reference
- [scanpy](https://scanpy.readthedocs.io/) -- Analysis framework for AnnData
