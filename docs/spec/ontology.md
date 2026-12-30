# Field Ontology Mapping

QPX fields are mapped to controlled vocabulary (CV) and ontology terms where applicable. This mapping provides formal semantic definitions for each field, enabling interoperability with proteomics standards, biological databases, and data management platforms like lamindb.

!!! important "snake_case everywhere"
    All QPX field names and score names use **snake_case** -- no colons, dots, spaces, or mixed case. This ensures every name is a valid identifier in SQL, Python, R, and any query language without quoting. The proper ontology term name (e.g., `Comet:xcorr` for `comet_xcorr`) and accession (e.g., `MS:1002252`) are stored in this mapping.

QPX uses three categories of ontologies:

1. **PSI-MS** ([MS](https://www.ebi.ac.uk/ols4/ontologies/ms)) -- mass spectrometry terms for instrument, acquisition, and identification fields.
2. **Biological ontologies** -- for sample metadata fields: NCBI Taxonomy, UBERON, EFO/MONDO, Cell Ontology, etc.
3. **UniMod** ([UNIMOD](https://www.unimod.org/)) -- for post-translational modification definitions.

!!! info "Fields without ontology mappings"
    Fields with blank ontology entries are QPX-specific fields without standardized CV terms. These fields are defined entirely by the QPX specification.

## `ontology.parquet` -- machine-readable mapping {#ontology-parquet}

Each QPX dataset includes an `ontology.parquet` file that stores the field-to-ontology mapping in a queryable format. This makes the dataset self-describing -- any consumer can look up the proper ontology term for any field or score name without external documentation.

See the full YAML schema in [`ontology.yaml`](schemas/ontology.yaml).

### Ontology versions

`ontology_version` records the version of the ontology resource used for a row's mapping. QPX's PSI-MS field, score and SDRF run mappings use the version stored in the loaded PSI-MS ontology Parquet file. This is independent of the QPX package version, search-engine version and the latest version available online.

Fields without a CV mapping and tool-specific scores without an ontology accession have a null version. An unavailable or unversioned ontology resource also leaves the version null. A modification accession alone does not establish a UNIMOD or PSI-MOD release, so no version should be inferred from it.

The CV versions declared by an input file describe that producer's vocabulary. They must not replace the version of a different ontology resource used by QPX to resolve an output mapping.

A row describes a name the view emits: a column, a score, a CV parameter or an additional intensity. Converters reconcile the rows with the written files, dropping rows for names that were never written and adding rows for emitted scores, CV parameters, intensity names and CV-mapped columns without one (with a null accession when no term exists). `qpxc validate` warns with `ontology_unknown_field` on a row that names nothing its view emits.

Values are not fields. The term of a value such as an instrument model is in `run.additional_terms`, whose `properties` name the field it resolves (`{"key": "field", "value": "instrument"}`) and the SDRF value (`{"key": "sdrf_value", "value": "Lumos"}`). A term found by name keeps the SDRF `AC=` when it differs: `NT=data-independent acquisition;AC=PRIDE:0000450` gives MS:1003215 with `{"key": "sdrf_accession", "value": "PRIDE:0000450"}`.

!!! note "Primary key"
    Rows are unique on `(field_name, view)`. Converters collapse duplicates
    (first-wins) when the same field is accumulated both as a discovered score
    and as a mapped field, so validation does not report duplicate ontology PKs.

### Schema

```python
import pyarrow as pa

ontology_schema = pa.schema(
    [
        pa.field("field_name", pa.string()),  # snake_case QPX field name (e.g. "comet_xcorr")
        pa.field("ontology_name", pa.string(), nullable=True),  # proper ontology term (e.g. "Comet:xcorr")
        pa.field("ontology_accession", pa.string(), nullable=True),  # CV accession (e.g. "MS:1002252")
        pa.field("ontology_source", pa.string(), nullable=True),  # ontology prefix (e.g. "MS", "UBERON", "UNIMOD")
        pa.field("ontology_version", pa.string(), nullable=True),  # version of the ontology (e.g. "4.1.235")
        pa.field("view", pa.string()),  # which view (e.g. "psm", "feature", "sample")
        pa.field("description", pa.string(), nullable=True),  # human-readable description
        pa.field("source_column_name", pa.string(), nullable=True),  # original column name in tool output
        pa.field("source_tool", pa.string(), nullable=True),  # tool that produced this field
    ]
)
```

### Example rows

| field_name | ontology_name | ontology_accession | ontology_source | view | description |
|---|---|---|---|---|---|
| `comet_xcorr` | Comet:xcorr | MS:1002252 | MS | psm | Cross-correlation score from Comet |
| `organism` | organism | NCBITaxon | NCBITaxon | sample | Species |
| `organism_part` | organism part | UBERON | UBERON | sample | Anatomical structure |
| `rt` | scan start time | MS:1000016 | MS | psm | Start time of the MS2 scan (seconds) |
| `anchor_protein` | anchor protein | MS:1001591 | MS | feature | Representative protein |

### Querying

```sql
-- Look up the ontology term for a field
SELECT ontology_name, ontology_accession
FROM 'PXD014414.ontology.parquet'
WHERE field_name = 'comet_xcorr';

-- All fields with PSI-MS mappings
SELECT field_name, ontology_name, ontology_accession
FROM 'PXD014414.ontology.parquet'
WHERE ontology_source = 'MS';

-- All sample metadata ontology mappings
SELECT field_name, ontology_name, ontology_source
FROM 'PXD014414.ontology.parquet'
WHERE view = 'sample';
```

---

## Sample Metadata (`sample.parquet`) {#sample}

Sample metadata fields map to biological ontologies. These mappings are critical for integration with lamindb/bionty and for validating annotations against community-standard registries.

| Field | Ontology | Ontology Accession | Description |
|---|---|---|---|
| `sample_accession` | --- | --- | Unique sample identifier (= SDRF `source name`) |
| `organism` | NCBI Taxonomy | [NCBITaxon](https://www.ebi.ac.uk/ols4/ontologies/ncbitaxon) | Species (e.g., `Homo sapiens` = NCBITaxon:9606) |
| `organism_part` | UBERON | [UBERON](https://www.ebi.ac.uk/ols4/ontologies/uberon) | Anatomical structure (e.g., `heart` = UBERON:0000948) |
| `disease` | EFO / MONDO | [EFO](https://www.ebi.ac.uk/ols4/ontologies/efo), [MONDO](https://www.ebi.ac.uk/ols4/ontologies/mondo) | Disease state (e.g., `breast cancer` = MONDO:0007254) |
| `cell_line` | Cellosaurus | [Cellosaurus](https://www.cellosaurus.org/) | Cell line (e.g., `HeLa` = CVCL_0030) |
| `cell_type` | Cell Ontology | [CL](https://www.ebi.ac.uk/ols4/ontologies/cl) | Cell type (e.g., `T cell` = CL:0000084) |
| `sex` | PATO | [PATO](https://www.ebi.ac.uk/ols4/ontologies/pato) | Biological sex (e.g., `female` = PATO:0000383) |
| `age` | --- | --- | Age of the specimen (free text) |
| `developmental_stage` | HsapDv / MmusDv | [HsapDv](https://www.ebi.ac.uk/ols4/ontologies/hsapdv) | Developmental stage |
| `ancestry` | HANCESTRO | [HANCESTRO](https://www.ebi.ac.uk/ols4/ontologies/hancestro) | Ancestry category |
| `individual` | --- | --- | Individual/patient identifier |
| `sample_description` | --- | --- | Free-text sample description |

!!! tip "lamindb / bionty compatibility"
    Each sample metadata field maps to a bionty registry:

    | QPX field | bionty registry | Example validation |
    |---|---|---|
    | `organism` | `bt.Organism` | `bt.Organism.from_source(scientific_name="Homo sapiens")` |
    | `organism_part` | `bt.Tissue` | `bt.Tissue.from_source(name="heart")` |
    | `disease` | `bt.Disease` | `bt.Disease.from_source(name="breast cancer")` |
    | `cell_line` | `bt.CellLine` | `bt.CellLine.from_source(name="HeLa")` |
    | `cell_type` | `bt.CellType` | `bt.CellType.from_source(name="T cell")` |

    See [Compatibility with lamindb and AnnData](#compatibility) for details.

---

## Run Metadata (`run.parquet`) {#run}

| Field | Ontology | Ontology Accession | Description |
|---|---|---|---|
| `run_accession` | --- | --- | Run identifier: the run file stem |
| `run_file_name` | --- | --- | Raw data file name without path or extension |
| `samples` | --- | --- | Sample-channel mapping (FK to `sample.parquet`) |
| `fraction` | --- | --- | Fraction identifier |
| `instrument` | PSI-MS | [MS](https://www.ebi.ac.uk/ols4/ontologies/ms) | Mass spectrometer (e.g., `Q Exactive HF` = MS:1002523) |
| `enzymes` | PSI-MS | [MS](https://www.ebi.ac.uk/ols4/ontologies/ms) | Proteolytic enzymes (e.g., `Trypsin` = MS:1001251) |
| `dissociation_method` | PSI-MS | [MS](https://www.ebi.ac.uk/ols4/ontologies/ms) | Fragmentation method (e.g., `HCD` = MS:1000422) |
| `modification_parameters` | UniMod | [UNIMOD](https://www.unimod.org/) | Search modifications (e.g., `Phospho` = UNIMOD:21) |
| `additional_terms` | PSI-MS | [MS](https://www.ebi.ac.uk/ols4/ontologies/ms) | Other ontology-backed terms (acquisition method, labeling, etc.) |

---

## Dataset Metadata (`dataset.parquet`) {#dataset}

| Field | Ontology | Ontology Accession | Description |
|---|---|---|---|
| `project_accession` | --- | --- | ProteomeXchange accession or local project identifier |
| `project_title` | --- | --- | Title of the project |
| `project_description` | --- | --- | Description of the project |
| `pubmed_id` | --- | --- | PubMed ID of the associated publication |
| `qpx_version` | --- | --- | Version of the QPX format specification |
| `software_name` | --- | --- | Software that generated the data |
| `software_version` | --- | --- | Version of the software |
| `creation_date` | --- | --- | ISO 8601 creation date |

---

## PSM View (`psm.parquet`) {#psm}

| Field | Ontology Name | Ontology Accession | Description |
|---|---|---|---|
| `sequence` | stripped peptide sequence | `MS:1000888` | Amino acid sequence |
| `peptidoform` | peptidoform sequence | `MS:1000889` | Peptide with modifications in ProForma notation |
| `modifications` | --- | --- | Structured modification list with UNIMOD accessions |
| `charge` | charge state | `MS:1000041` | Charge state of the precursor ion |
| `posterior_error_probability` | posterior error probability | --- | PEP score: probability the PSM is incorrect (lower is better) |
| `is_decoy` | decoy peptide | `MS:1002217` | Whether the PSM is from a decoy sequence |
| `calculated_mz` | theoretical monoisotopic m/z | `MS:1003053` | Theoretical m/z from molecular composition |
| `observed_mz` | selected ion m/z | `MS:1000744` | Experimentally observed m/z |
| `rt` | scan start time | `MS:1000016` | Start time of the MS2 scan (seconds) |
| `predicted_rt` | predicted retention time | `MS:1000897` | Predicted retention time (seconds) |
| `run_file_name` | --- | --- | Spectrum file name without path or extension |
| `scan` | scan number | `MS:1003057` | Scan identifier as array of integer components |
| `protein_accessions` | --- | --- | Protein accessions the peptide maps to, or null when unknown |
| `ion_mobility` | --- | --- | Ion mobility of the precursor as the producer reports it, 1/K0 (Vs/cm²) for TIMS data; from a `1/K0` source column, the inverse reduced ion mobility (`MS:1002815`) |
| `ccs` | collisional cross sectional area | `MS:1002954` | Collisional cross section of the precursor (Å²) |
| `compensation_voltage` | FAIMS compensation voltage | `MS:1001581` | FAIMS compensation voltage of the spectrum (volts) |
| `mz_array` | m/z array | `MS:1000514` | Array of fragment m/z values |
| `intensity_array` | intensity array | `MS:1000515` | Array of fragment intensity values |
| `charge_array` | --- | --- | Array of fragment ion charge values |
| `ion_type_array` | --- | --- | Array of fragment ion type annotations (b, y, a, etc.) |
| `ion_mobility_array` | --- | --- | Array of fragment ion mobility values |
| `mass_error_ppm` | --- | --- | Mass error in ppm |
| `missed_cleavages` | number of missed cleavages | `MS:1003044` | Number of missed enzymatic cleavages |
| `additional_scores` | --- | --- | Score array with name, value, and direction (see [Scores](scores.md)) |
| `cv_params` | --- | --- | Controlled vocabulary parameters |

CDAP gives a PSM the retention time at half of its precursor's elution (`RTAtPrecursorHalfElution`), not the start of its MS2 scan: its `rt` row is a `retention time` (`MS:1000894`).

---

## Feature View (`feature.parquet`) {#feature}

| Field | Ontology Name | Ontology Accession | Description |
|---|---|---|---|
| `sequence` | stripped peptide sequence | `MS:1000888` | Amino acid sequence |
| `peptidoform` | peptidoform sequence | `MS:1000889` | Peptide with modifications in ProForma notation |
| `modifications` | --- | --- | Structured modification list |
| `charge` | charge state | `MS:1000041` | Charge of the quantified analyte |
| `is_decoy` | decoy peptide | `MS:1002217` | Whether the peptide is from a decoy sequence |
| `calculated_mz` | theoretical monoisotopic m/z | `MS:1003053` | Theoretical m/z |
| `observed_mz` | selected ion m/z | `MS:1000744` | Experimentally observed m/z |
| `rt` | retention time | `MS:1000894` | Precursor retention time (seconds) |
| `rt_start` | --- | --- | Start of the retention time window |
| `rt_stop` | --- | --- | End of the retention time window |
| `predicted_rt` | predicted retention time | `MS:1000897` | Predicted retention time (seconds) |
| `ion_mobility` | --- | --- | Ion mobility of the precursor as the producer reports it, 1/K0 (Vs/cm²) for TIMS data; from a `1/K0` source column, the inverse reduced ion mobility (`MS:1002815`) |
| `ccs` | collisional cross sectional area | `MS:1002954` | Collisional cross section of the precursor (Å²) |
| `compensation_voltage` | FAIMS compensation voltage | `MS:1001581` | FAIMS compensation voltage (volts); 0 for a non-FAIMS FragPipe unit, whose identity includes it |
| `ion_mobility_start` | --- | --- | Start ion mobility value |
| `ion_mobility_stop` | --- | --- | End ion mobility value |
| `run_file_name` | --- | --- | Run file containing the feature |
| `id_run_file_name` | --- | --- | Run file containing the best PSM for this feature |
| `scan` | scan number | `MS:1003057` | Scan identifier of the best PSM |
| `intensities` | --- | --- | Primary intensity across labels (see [Intensities](intensities.md)) |
| `additional_intensities` | --- | --- | Tool-provided intensities (normalized, LFQ, iBAQ) |
| `pg_accessions` | --- | --- | Protein group accessions |
| `anchor_protein` | anchor protein | `MS:1001591` | Representative protein of the protein group |
| `pg_positions` | --- | --- | Peptide start/end positions in each protein |
| `pg_global_qvalue` | protein group-level q-value | `MS:1002373` | Experiment-wide q-value of the protein group |
| `unique` | --- | --- | True when the peptide maps to exactly one protein, which alone forms its protein group and no other group holds; false when it maps to several proteins, its group has several members, or another group holds its protein (MaxQuant's razor group of a shared peptide); null when the group is unresolved, or the producer's output does not show which proteins the peptide maps to and what it does show does not make it false |
| `gg_accessions` | --- | --- | Gene group identifiers |
| `gg_names` | --- | --- | Gene group names |
| `mass_error_ppm` | --- | --- | Mass error in ppm |
| `missed_cleavages` | number of missed cleavages | `MS:1003044` | Number of missed enzymatic cleavages |
| `posterior_error_probability` | posterior error probability | --- | PEP for the peptide match |
| `additional_scores` | --- | --- | Score array (see [Scores](scores.md)) |
| `cv_params` | --- | --- | Controlled vocabulary parameters |

---

## Protein Group View (`pg.parquet`) {#pg}

| Field | Ontology Name | Ontology Accession | Description |
|---|---|---|---|
| `pg_accessions` | --- | --- | Protein accessions within this group |
| `pg_names` | --- | --- | Descriptive names for the proteins |
| `gg_accessions` | --- | --- | Gene group accessions |
| `gg_names` | --- | --- | Gene names |
| `anchor_protein` | anchor protein | `MS:1001591` | Representative protein of the group |
| `grouped_runs` | --- | --- | Raw files aggregated into this protein-group quantification unit |
| `peptide_counts` | --- | --- | Peptide sequence counts (unique + total) |
| `feature_counts` | --- | --- | Feature counts (unique + total) |
| `global_qvalue` | protein group-level q-value | `MS:1002373` | Experiment-wide q-value of the protein group |
| `pg_qvalue` | protein group-level q-value | `MS:1002373` | Run-level protein group q-value |
| `is_decoy` | --- | --- | Whether the protein group is a decoy |
| `contaminant` | --- | --- | Contaminant indicator (1 = contaminant) |
| `sequence_coverage` | sequence coverage | `MS:1001093` | Percentage of protein sequence covered by peptides |
| `molecular_weight` | molecular mass | `MS:1000224` | Molecular weight of the protein (kDa) |
| `intensity` | --- | --- | Primary intensity of the group for its label |
| `additional_intensities` | --- | --- | Tool-provided intensities |
| `peptides` | --- | --- | Peptide counts per individual protein in the group |
| `additional_scores` | --- | --- | Additional scores and metrics |
| `cv_params` | --- | --- | Controlled vocabulary parameters |

---

## Mass Spectra View (`mz.parquet`) {#mz}

| Field | Ontology Name | Ontology Accession | Description |
|---|---|---|---|
| `id` | --- | --- | Unique identifier for the scan |
| `scan` | scan number | `MS:1003057` | Scan identifier from the native ID, as integer components |
| `ms_level` | ms level | `MS:1000511` | MS level (1 = MS1, 2 = MS2, etc.) |
| `centroid` | centroid spectrum | `MS:1000127` | Whether data is centroided |
| `scan_start_time` | scan start time | `MS:1000016` | Start time of the scan (minutes) |
| `inverse_ion_mobility` | inverse reduced ion mobility | `MS:1002815` | Inverse ion mobility (1/K0) for TIMS data |
| `drift_time` | ion mobility drift time | `MS:1002476` | Drift time (milliseconds) for drift-tube and travelling-wave instruments |
| `compensation_voltage` | FAIMS compensation voltage | `MS:1001581` | FAIMS compensation voltage (volts) |
| `ion_injection_time` | ion injection time | `MS:1000927` | Ion injection time (milliseconds) |
| `total_ion_current` | total ion current | `MS:1000285` | Total ion current for the scan |
| `precursors` | --- | --- | Precursor ions for this MS/MS scan |
| `mz` | m/z array | `MS:1000514` | Array of m/z values |
| `intensity` | intensity array | `MS:1000515` | Array of intensity values |
| `cv_params` | --- | --- | Additional CV parameters |

---

## Other Views {#other-views}

The trace (`xic`), `fragment`, `site`, `proteoform`, `protein` and `pepmap` views have no table of their own. Their `charge` and `peptidoform` and the pepmap `sequence` take the terms of the PSM view, and the fields below their own; their other fields, including `is_decoy`, `intensity` and the protein `sequence`, have none.

| View | Field | Ontology Name | Ontology Accession |
|---|---|---|---|
| `xic` | `rt` | time array | `MS:1000595` |
| `xic` | `mz` | m/z array | `MS:1000514` |
| `xic` | `intensity` | intensity array | `MS:1000515` |
| `xic` | `is_decoy` | decoy peptide | `MS:1002217` |
| `xic` | `compensation_voltage` | FAIMS compensation voltage | `MS:1001581` |
| `fragment` | `observed_mz` | product ion m/z | `MS:1001225` |
| `fragment` | `intensity` | product ion intensity | `MS:1001226` |
| `fragment` | `intensity_array` | intensity array | `MS:1000515` |
| `site` | `protein_accession` | protein accession | `MS:1000885` |
| `protein` | `gene_name` | gene name | `MS:1000934` |

For [PrSM](prsm.md), the shared field mappings include `charge` (charge state, `MS:1000041`) and `observed_mz` (selected ion m/z, `MS:1000744`). QPX defines no CV term for `proteoform_composition_id`, `modification_signature` or `mass_shifts`. See the [top-down field mappings](tool-mappings.md#top-down-field-mappings) for the source fields of PrSM and proteoform composition.

---

## Score Fields {#scores}

Score names used in `additional_scores` or the [typed q-value columns](scores.md#typed-q-value-columns) that have PSI-MS ontology mappings. In specification 1.3, a q-value matching a typed column's name and value is not duplicated in `additional_scores`. All QPX score names use **snake_case** -- the ontology name column shows the proper CV term. On a feature, the score `qvalue` is the precursor q-value whose [typed column](scores.md#typed-q-value-columns) it fills, so it takes the row of `precursor_qvalue`.

| QPX Name (snake_case) | Ontology Name | Ontology Accession | Direction |
|---|---|---|---|
| `posterior_error_probability` | posterior error probability | --- | lower is better |
| `qvalue` | PSM-level q-value | `MS:1002354` | lower is better |
| `precursor_qvalue` | precursor q-value | --- | lower is better |
| `global_qvalue` | global q-value | --- | lower is better |
| `pg_qvalue` | protein group-level q-value | `MS:1002373` | lower is better |
| `pg_global_qvalue` | protein group-level q-value | `MS:1002373` | lower is better |
| `andromeda_score` | Andromeda:score | `MS:1002338` | higher is better |
| `andromeda_delta_score` | Andromeda:delta score | `MS:1003433` | higher is better |
| `percolator_score` | percolator:score | `MS:1001492` | higher is better |
| `openms_score` | OpenMS:Best PSM Score | `MS:1003114` | higher is better |
| `msgf_raw_score` | MS-GF:RawScore | `MS:1002049` | higher is better |
| `comet_xcorr` | Comet:xcorr | `MS:1002252` | higher is better |
| `comet_deltacn` | Comet:deltacn | `MS:1002253` | higher is better |
| `comet_expect` | Comet:expectation value | `MS:1002257` | lower is better |
| `msgf_spec_evalue` | MS-GF:SpecEValue | `MS:1002052` | lower is better |
| `parent_ion_fraction` | MSn-1 isolation window precursor purity | `MS:1003167` | higher is better |
| `sage_hyperscore` | Sage:hyperscore | --- | higher is better |
| `diann_cscore` | --- | --- | higher is better |
| `consensus_support` | --- | --- | higher is better |

---

## QPX-specific Fields {#qpx-specific}

Fields defined by QPX without standardized ontology terms.

| Field | View(s) | Description |
|---|---|---|
| `run_file_name` | PSM, Feature | Spectrum/run file name without path or extension |
| `grouped_runs` | PG | Raw files aggregated into a protein-group quantification unit |
| `pg_accessions` | Feature, PG | Protein group accessions |
| `pg_names` | PG | Descriptive protein names |
| `gg_accessions` | PG | Gene group accessions |
| `gg_names` | PG | Gene names |
| `rt_start` / `rt_stop` | Feature | Retention time window boundaries |
| `ion_mobility_start` / `ion_mobility_stop` | Feature | Ion mobility window boundaries |
| `intensities` / `additional_intensities` | Feature, PG | Intensity structures (see [Intensities](intensities.md)) |
| `peptide_counts` / `feature_counts` | PG | Count structures for peptides and features |
| `contaminant` | PG | Contaminant indicator |
| `pg_positions` | Feature | Peptide positions within each protein |
| `id_run_file_name` | Feature | Run file of the best PSM for the feature |
| `protein_accessions` | PSM | Protein accessions (optional column) |
| `charge_array` / `ion_type_array` / `ion_mobility_array` | PSM | Fragment ion annotation arrays |
| `reporter_interference` | Score | Share of the reporter ion signal from peptides co-isolated with the target (lower is better) |
| `glycan_score` | Score | Score of the glycan composition assignment (higher is better) |
| `glycan_qvalue` | Score | Q-value of the glycan composition assignment (lower is better) |
| `precursor_quantification_score` | Score | QuantUMS-derived quantification confidence: 1.0 / (1.0 + SD). In the `cv_params` of DIA-NN files from qpx 1.3.0 and earlier; qpx 1.4.0 writes it only as the score `diann_quantity_quality` |

---

## Compatibility with lamindb and AnnData {#compatibility}

### AnnData

The QPX expression views (`ae.h5ad`, `de.h5ad`) use AnnData natively. The ontology mapping provides semantic definitions for the `.obs` (sample) and `.var` (protein/gene) slots:

| AnnData slot | QPX source | Ontology-backed fields |
|---|---|---|
| `.obs` | `sample.parquet` | `organism` (NCBITaxon), `organism_part` (UBERON), `disease` (EFO/MONDO), `cell_type` (CL), `cell_line` (Cellosaurus), `sex` (PATO) |
| `.var` | `pg.parquet` | `protein` (UniProt), `gene_name` (HGNC/Ensembl) |
| `.uns` | `dataset.parquet` | `project_accession`, `qpx_version` |

When building AnnData objects from QPX Parquet files, the `.obs` columns inherit the ontology definitions from `sample.parquet`. This means any AnnData created from QPX data carries structured, ontology-backed annotations that tools like scanpy and lamindb can validate.

### lamindb / bionty

[lamindb](https://lamin.ai/) uses [bionty](https://lamin.ai/docs/bionty) registries to validate biological entities. QPX's sample metadata fields map to these registries:

| QPX field | bionty registry | Ontology source | Example |
|---|---|---|---|
| `organism` | `bt.Organism` (by `scientific_name`) | NCBI Taxonomy | `Homo sapiens` → NCBITaxon:9606 |
| `organism_part` | `bt.Tissue` | UBERON | `heart` → UBERON:0000948 |
| `disease` | `bt.Disease` | MONDO | `breast cancer` → MONDO:0007254 |
| `cell_type` | `bt.CellType` | Cell Ontology | `T cell` → CL:0000084 |
| `cell_line` | `bt.CellLine` | Cellosaurus | `HeLa` → CVCL_0030 |
| `sex` | --- | PATO | `female` → PATO:0000383 |
| `developmental_stage` | `bt.DevelopmentalStage` | HsapDv | --- |

A name matches only where it equals a name or synonym in the registry's source. So each of these fields has an `_accession` column beside it with the accessions the SDRF gives (see [Ontology accessions](sample.md#ontology-accessions)), which match exactly, though only in a registry whose source holds their ontology: an EFO disease id is not in the MONDO source of `bt.Disease`. The SDRF of PXD030304 gives the Cellosaurus ids of its 949 cell lines, and all 942 distinct ids matched; it gives no disease ids, and of its 201 disease names 169 matched a MONDO name or synonym and 32 did not.

```python
import bionty as bt
import lamindb as ln
import pyarrow.parquet as pq

samples = pq.read_table("PXD030304.sample.parquet").to_pandas()

# By accession where the SDRF gives one, by name or synonym where it does not;
# bt.Disease.inspect(names, field="name") lists the names that match nothing.
ids = samples["cell_line_accession"].dropna().str.split("; ").explode().unique()
cell_lines = bt.CellLine.from_values(ids, field="ontology_id")
diseases = bt.Disease.from_values(samples["disease"].dropna().unique(), field="name")
organisms = bt.Organism.from_values(samples["organism"].unique(), field="scientific_name")
for records in (cell_lines, diseases, organisms):
    ln.save(records)

# Register a view and link it to the terms
artifact = ln.Artifact("PXD030304.sample.parquet", key="PXD030304/sample.parquet").save()
artifact.cell_lines.add(*cell_lines)
artifact.diseases.add(*diseases)
artifact.organisms.add(*organisms)
```

### Parquet views and lamindb

The Parquet data views (`psm`, `feature`, `pg`, `mz`) are registered the same way, as `ln.Artifact("PXD030304.pg.parquet", key="PXD030304/pg.parquet")`, and linked to the terms of their samples; `ln.Artifact.from_anndata()` registers the AnnData files. A sample field without accessions still needs its unmatched names curated.

---

## Ontology references

| Ontology | Prefix | URL | Used for |
|---|---|---|---|
| PSI-MS | `MS:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/ms) | MS instrument, acquisition, identification fields |
| UniMod | `UNIMOD:` | [UniMod](https://www.unimod.org/) | Post-translational modifications |
| NCBI Taxonomy | `NCBITaxon:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/ncbitaxon) | Organism / species |
| UBERON | `UBERON:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/uberon) | Anatomical structures / tissues |
| EFO | `EFO:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/efo) | Experimental factors, diseases |
| MONDO | `MONDO:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/mondo) | Disease ontology |
| Cell Ontology | `CL:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/cl) | Cell types |
| Cellosaurus | `CVCL_` | [Cellosaurus](https://www.cellosaurus.org/) | Cell lines |
| PATO | `PATO:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/pato) | Phenotypic qualities (sex, etc.) |
| HANCESTRO | `HANCESTRO:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/hancestro) | Human ancestry |
| HsapDv | `HsapDv:` | [OLS4](https://www.ebi.ac.uk/ols4/ontologies/hsapdv) | Human developmental stages |
