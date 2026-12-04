# Sample Metadata

`sample.parquet` stores one row per biological sample, capturing the biological properties of each specimen in the study. It is derived from the community [SDRF](https://github.com/bigbio/proteomics-sample-metadata) (Sample and Data Relationship Format) standard, with bracket-style column names translated to clean `snake_case` field names during ingestion.

See the full YAML schema in [`sample.yaml`](schemas/sample.yaml).

!!! info "SDRF as the ingestion format"
    QPX does **not** invent its own sample metadata model. It adopts the community SDRF standard and converts it to query-friendly Parquet files. At ingestion time, bracket-style column names are translated to clean `snake_case` field names and the data is split by entity type.

---

## PyArrow Schema

```python
import pyarrow as pa

sample_schema = pa.schema(
    [
        # Identity -- maps to SDRF "source name"
        pa.field("sample_accession", pa.string()),  # PK, required
        # Mandatory biological properties
        pa.field("organism", pa.string()),  # required
        pa.field("organism_accession", pa.string(), nullable=True),
        pa.field("organism_part", pa.string()),  # required
        pa.field("organism_part_accession", pa.string(), nullable=True),
        # Optional standard properties
        pa.field("disease", pa.string(), nullable=True),
        pa.field("disease_accession", pa.string(), nullable=True),
        pa.field("cell_line", pa.string(), nullable=True),
        pa.field("cell_line_accession", pa.string(), nullable=True),
        pa.field("cell_type", pa.string(), nullable=True),
        pa.field("cell_type_accession", pa.string(), nullable=True),
        pa.field("sex", pa.string(), nullable=True),
        pa.field("sex_accession", pa.string(), nullable=True),
        pa.field("age", pa.string(), nullable=True),
        pa.field("developmental_stage", pa.string(), nullable=True),
        pa.field("developmental_stage_accession", pa.string(), nullable=True),
        pa.field("ancestry", pa.string(), nullable=True),
        pa.field("ancestry_accession", pa.string(), nullable=True),
        pa.field("individual", pa.string(), nullable=True),
        pa.field("sample_description", pa.string(), nullable=True),
        # Extra columns from SDRF characteristics are added dynamically
        # e.g. pa.field("bmi", pa.string(), nullable=True),
        # e.g. pa.field("material_type_accession", pa.string(), nullable=True),
    ]
)
```

## Field Reference

### Standard fields

| Field | Description | Type | Required |
|---|---|---|---|
| `sample_accession` | Unique sample identifier (= SDRF `source name`) | string | yes |
| `organism` | Species (e.g. `"Homo sapiens"`) | string | yes |
| `organism_accession` | Species ontology accession (e.g. `NCBITaxon:9606`) | string | optional |
| `organism_part` | Tissue or organ (e.g. `"Brain; Frontal cortex"`) | string | yes |
| `organism_part_accession` | Tissue or organ ontology accession | string | optional |
| `disease` | Disease state (e.g. `"breast cancer"`) | string | optional |
| `disease_accession` | Disease ontology accession | string | optional |
| `cell_line` | Cell line name (e.g. `"HeLa"`) | string | optional |
| `cell_line_accession` | Cell line accession (e.g. `CVCL_0030`) | string | optional |
| `cell_type` | Cell type (e.g. `"T cell"`) | string | optional |
| `cell_type_accession` | Cell type ontology accession | string | optional |
| `sex` | Biological sex (e.g. `"female"`) | string | optional |
| `sex_accession` | Biological sex ontology accession | string | optional |
| `age` | Age of the specimen (e.g. `"45"`) | string | optional |
| `developmental_stage` | Developmental stage | string | optional |
| `developmental_stage_accession` | Developmental stage ontology accession | string | optional |
| `ancestry` | Ancestry category | string | optional |
| `ancestry_accession` | Ancestry ontology accession | string | optional |
| `individual` | Individual/patient identifier | string | optional |
| `sample_description` | Free-text sample description | string | optional |

### Extra columns (dataset-specific)

Any non-standard SDRF `characteristics[X]` column becomes its own string column in the Parquet file. A supplied accession is stored in a companion column with the `_accession` suffix.

| Extra column | SDRF source |
|---|---|
| `bmi` | `characteristics[bmi]` |
| `treatment` | `characteristics[treatment]` |
| `material_type` | `characteristics[material type]` |
| `material_type_accession` | `AC=` in `characteristics[material type]` |

### Ontology accessions

For a characteristic such as `NT=Homo sapiens;AC=NCBITaxon:9606`, QPX writes the `NT=` name to the characteristic and the `AC=` value to its companion column. The conversion uses the SDRF values directly. The SDRF column `characteristics[cellosaurus accession]` supplies `cell_line_accession` when the cell line has no inline accession. This column can also supply an accession when the SDRF contains only the Cellosaurus identifier. A column named for another companion, such as `characteristics[organism accession]`, supplies it only when the characteristic's values do not.

Placeholders such as `not available` and `not applicable` are treated as missing accessions. A standard companion column without accessions is null; an extra characteristic gets a companion column only when some sample has an accession.

!!! note "Multi-valued fields"
    When a sample has multiple values for a characteristic, QPX removes duplicate name and accession pairs in SDRF order. It joins each column with `"; "` so the names and accessions correspond by position. If any retained name has no accession, the companion value is null for that sample.

## Example Rows

| sample_accession | organism | organism_accession | organism_part | disease | cell_line | cell_line_accession |
|---|---|---|---|---|---|---|
| Sample_01 | Homo sapiens | NCBITaxon:9606 | breast | breast cancer | MCF-7 | CVCL_0031 |
| Sample_02 | Homo sapiens | NCBITaxon:9606 | breast | normal | null | null |
| Sample_03 | Homo sapiens; Saccharomyces cerevisiae | NCBITaxon:9606; NCBITaxon:4932 | breast | breast cancer | null | null |

!!! tip "Reading sample.parquet"
    ```python
    import pyarrow.parquet as pq

    samples = pq.read_table("PXD014414.sample.parquet")
    print(samples.column_names)
    # ['sample_accession', 'organism', 'organism_accession', 'organism_part', ...]

    # Get unique organisms
    import pyarrow.compute as pc

    organisms = pc.unique(samples.column("organism")).to_pylist()
    print(organisms)  # ['Homo sapiens', 'Homo sapiens; Saccharomyces cerevisiae']
    ```

!!! tip "Querying with DuckDB"
    ```sql
    -- All unique organisms in the project
    SELECT DISTINCT organism
    FROM 'PXD014414.sample.parquet';

    -- Samples with a specific disease
    SELECT sample_accession, organism_part, disease
    FROM 'PXD014414.sample.parquet'
    WHERE disease LIKE '%breast cancer%';

    -- Samples with a given species accession, including mixtures
    SELECT sample_accession, organism
    FROM 'PXD014414.sample.parquet'
    WHERE list_contains(string_split(organism_accession, '; '), 'NCBITaxon:9606');
    ```

---

## Related Pages

- [Run Metadata](run.md) -- `run.parquet`
- [Dataset Metadata](dataset.md) -- `dataset.parquet`
- [SDRF Conversion](sdrf-mapping.md) -- Column mapping and ingestion process
- [QPX Format Overview](index.md)
