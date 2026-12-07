# Transform Commands

Transform and process data within the QPX ecosystem.

```python exec="1" session="doc_utils" result="ansi"
import click
import textwrap


def get_click_type_display(param):
    param_type = param.type
    type_str = str(param_type)
    if "Path" in type_str:
        if hasattr(param_type, "dir_okay") and not param_type.dir_okay:
            return "FILE"
        elif hasattr(param_type, "file_okay") and not param_type.file_okay:
            return "DIRECTORY"
        else:
            return "PATH"
    elif isinstance(param_type, click.types.FloatParamType):
        return "FLOAT"
    elif isinstance(param_type, click.types.IntParamType):
        return "INTEGER"
    elif param.is_flag:
        return "FLAG"
    else:
        return "TEXT"


def generate_params_table(command):
    table = "<table>\n<thead>\n<tr>\n"
    table += "<th>Parameter</th><th>Type</th><th>Required</th><th>Default</th><th>Description</th>\n"
    table += "</tr>\n</thead>\n<tbody>\n"
    for param in command.params:
        if isinstance(param, click.Option) and param.name not in ["help"]:
            param_names = param.opts
            param_name = param_names[0] if param_names else f"--{param.name}"
            param_type = get_click_type_display(param)
            required = "Yes" if param.required else "No"

            # Extract default value from help text if it contains "(default: ...)"
            description = param.help or ""
            default_from_help = None
            if "(default:" in description.lower():
                import re

                match = re.search(r"\(default:\s*([^)]+)\)", description, re.IGNORECASE)
                if match:
                    default_from_help = match.group(1).strip()

            # Determine default value display
            if default_from_help:
                default = default_from_help
            elif param.default is not None and str(param.default) != "Sentinel.UNSET":
                if param.is_flag:
                    default = "-"
                elif isinstance(param.default, (int, float)):
                    default = str(param.default)
                elif isinstance(param.default, str):
                    default = f"<code>{param.default}</code>"
                else:
                    default = str(param.default)
            else:
                default = "-"

            table += f"<tr>\n<td><code>{param_name}</code></td>\n<td>{param_type}</td>\n<td>{required}</td>\n<td>{default}</td>\n<td>{description}</td>\n</tr>\n"
    table += "</tbody>\n</table>"
    return table


def generate_description(command):
    if command.help:
        help_text = command.help.replace("\b", "")
        if "Example" in help_text:
            description = help_text.split("Example")[0].strip()
        else:
            description = help_text.strip()
        lines = description.split("\n")
        if len(lines) > 1:
            description = "\n".join(lines[1:]).strip()
            return f"<p>{description}</p>"
    return ""


def generate_example(command, default_text=""):
    if command.help and "Example" in command.help:
        example_section = command.help.replace("\b", "").split("Example")[1]
        if ":" in example_section:
            example_section = example_section.split(":", 1)[1]
        example_section = textwrap.dedent(example_section).strip()
        output = ""
        if default_text:
            output += f"<p>{default_text}</p>\n"
        output += f'<pre><code class="language-bash">{example_section}</code></pre>'
        return output
    return ""
```

## Overview

The `transform` command group provides tools for processing and transforming QPX data into various downstream formats. These commands enable gene annotation and protein-level quantification from feature data.

## Available Commands

- [gene-map](#gene-map) - Map genes from FASTA
- [site](#site) - Quantify modification sites from the feature view
- [protein-properties](#protein-properties) - Fill protein coverage, molecular weight and peptide positions from an optional FASTA
- [normalize-accessions](#normalize-accessions) - Strip full UniProt identifiers to bare accessions
- [update-metadata](#update-metadata) - Update sample/run metadata from a revised SDRF
- [relayout](#relayout) - Sort a dataset's views for selective reads
- [quantify](#quantify) - Protein quantification via mokume (DirectLFQ, MaxLFQ, iBAQ, TopN, etc.)

---

## gene-map

Map gene information from FASTA to parquet format.

### Description {#gene-map-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_gene_map_cmd

print(generate_description(transform_gene_map_cmd))
```

### Parameters {#gene-map-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_gene_map_cmd

print(generate_params_table(transform_gene_map_cmd))
```

### Usage Examples {#gene-map-examples}

#### Basic Example {#gene-map-example-basic}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_gene_map_cmd

print(generate_example(transform_gene_map_cmd, "Map gene information to parquet file:"))
```

#### Annotating a Feature File {#gene-map-example-feature}

```bash
qpxc transform gene-map \
    --parquet-path ./output/diann.feature.parquet \
    --fasta tests/examples/fasta/Homo-sapiens.fasta \
    --output-folder ./output
```

#### Annotating a Whole Dataset {#gene-map-example-dataset}

```bash
qpxc transform gene-map \
    --dataset ./qpx_output \
    --fasta tests/examples/fasta/Homo-sapiens.fasta \
    --in-place
```

Every quantification view that carries protein accessions (`pg` and `feature`) is
annotated, and the dataset's MuData view is rebuilt when one is present, so the
`.h5mu` never describes stale genes. Pass `--output-folder` instead of `--in-place`
to write an annotated copy and leave the source dataset untouched.

### Output Files {#gene-map-output}

- **Output**: Enhanced parquet file(s) with gene information
- **Format**: Parquet file in output folder
- **Added Fields**: Gene names and metadata from FASTA headers
- **Dataset mode**: annotated `pg` + `feature` views, plus a rebuilt `.h5mu` when the dataset has one

### Best Practices {#gene-map-best-practices}

- Use the same FASTA the search used, so every identified protein can be mapped
- Gene names come from the `GN=` field of the FASTA headers; entries without it stay unmapped, as do those with `GN=unknown`, which quantms contaminant databases write for a protein without a gene
- Enable verbose mode for debugging

---

## protein-properties

### Description {#protein-properties-description}

Fills protein properties a producer did not record, from the FASTA used for the search. DIA-NN never reports protein sequences, and some consensusXML files carry protein hits without them. For **target rows only**, and **only where the value is null**:

| Field | Computed as |
| --- | --- |
| `pg.molecular_weight` | Average mass of the anchor protein's sequence, in kDa (same definition as the OpenMS consensusXML converter) |
| `pg.sequence_coverage` | Percent of the anchor covered by the dataset's target peptides whose evidence names it: PSM `protein_accessions`, feature group membership, recorded positions |
| `feature.pg_positions` | Every one-based occurrence of the peptide in each member of its protein group |

A value the producer recorded is never overwritten. The FASTA is optional: proteins absent from it — DIA-NN's internal decoys, contaminants from another database, isoforms not in the file — keep a null value and are counted in the report. FASTA decoy entries (`DECOY_`, `REV_`, ...) are skipped so they cannot collide with a target's accession. The step is appended to the provenance view with the FASTA's SHA-256.

The same step runs after conversion when `--fasta` is passed to `qpxc convert diann` or `qpxc convert openms-consensus`.

### Parameters {#protein-properties-parameters}

| Parameter | Description |
| --- | --- |
| `--dataset` | QPX dataset directory (flat Parquet views) |
| `--fasta` | Protein FASTA used for the search (plain or `.gz`) |
| `--fasta-uri` | Where others can get this FASTA, recorded in provenance beside its checksum |
| `--in-place` | Overwrite the dataset's files |
| `--output-folder` | Write an annotated copy instead (empty, outside the dataset) |

Run `qpxc transform protein-properties --help` for the complete options, including `--max-cpus`, `--max-memory`, `--temp-dir` and `--verbose`.

### Usage Examples {#protein-properties-examples}

```bash
# Annotate an existing dataset in place
qpxc transform protein-properties \
    --dataset ./PXD017199 \
    --fasta Homo-sapiens-uniprot-reviewed-contaminants.fasta \
    --in-place

# Or during conversion
qpxc convert diann --report-path report.parquet ... --fasta search.fasta
```

### Best Practices {#protein-properties-best-practices}

- Use the exact database the search used. The command warns when fewer than half of the target protein groups are found.
- Accessions match both as the full identifier (`sp|P12345|NAME`) and as the bare accession (`P12345`).
- Coverage reflects the peptides **exported in the dataset** (after FDR filtering). On PXD000612 it agrees with OpenMS's recorded coverage to a median difference of 0.0 points (93% of groups within 1 point, correlation 0.9995).

---

## site

Writes `site.parquet` from the feature view: per run and label, the intensity of the peptides that place a modification on a residue of their anchor protein, and its share of all peptides covering that residue ([Modification Sites](../spec/site.md#quantified-sites)). It needs `feature.pg_positions`, so run `protein-properties --fasta` first where the converter did not fill them. The ontology view of the dataset gets the rows of the site view.

```bash
qpxc transform site --dataset ./qpx_output --modification Phospho --in-place
```

| Parameter | Description | Required |
| --- | --- | --- |
| `--dataset` | Dataset directory | Yes |
| `--modification` | Unimod name or accession; repeat for several | Yes |
| `--in-place` / `--output-folder` | Where to write: exactly one | Yes |

Run `qpxc transform site --help` for the complete options, including `--max-cpus`, `--max-memory`, `--temp-dir` and `--verbose`.

## normalize-accessions

Strip full UniProt identifiers (`sp|ACC|NAME`) to the bare accessions (`ACC`) that every convert command writes.

### Description {#normalize-accessions-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_normalize_accessions_cmd

print(generate_description(transform_normalize_accessions_cmd))
```

### Parameters {#normalize-accessions-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_normalize_accessions_cmd

print(generate_params_table(transform_normalize_accessions_cmd))
```

### Usage Examples {#normalize-accessions-examples}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_normalize_accessions_cmd

print(generate_example(transform_normalize_accessions_cmd, "Normalize protein accession formats:"))
```

---

## update-metadata

Update `sample.parquet` and `run.parquet` metadata from a revised SDRF file, with safety checks on protected fields.

### Description {#update-metadata-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_update_metadata_cmd

print(generate_description(transform_update_metadata_cmd))
```

### Parameters {#update-metadata-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_update_metadata_cmd

print(generate_params_table(transform_update_metadata_cmd))
```

### Usage Examples {#update-metadata-examples}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_update_metadata_cmd

print(generate_example(transform_update_metadata_cmd, "Update dataset metadata from SDRF:"))
```

---

## relayout

Sorts a dataset's views for publishing, and writes them in row groups with a page index. See [Physical Layout](../spec/serialization.md#physical-layout) for the defaults and their trade-offs.

```bash
qpxc transform relayout --dataset ./qpx_output --output-folder ./qpx_sorted

# One view, by chosen columns
qpxc transform relayout --dataset ./qpx_output --in-place \
    --view psm --sort-by run_file_name,scan

# feature and pg by protein alone, instead of by batches of runs and then protein
qpxc transform relayout --dataset ./qpx_output --in-place \
    --view feature --sort-by anchor_protein,peptidoform,charge,run_file_name
qpxc transform relayout --dataset ./qpx_output --in-place \
    --view pg --sort-by anchor_protein,grouped_runs,label
```

The ids of a sorted feature, pg or psm view are numbered 1, 2, 3, … in the new row order, and the columns that hold them follow. relayout keeps the physical layout of name-value columns and rounds measured values to the precision of the measurement; see [Physical Layout](../spec/serialization.md#physical-layout). If the dataset records integrity, its checksums are refreshed for the rewritten files, and its h5mu is built again when feature or pg is sorted.

Sorting a large view needs memory. `--max-memory` limits the command, of which DuckDB gets about half: DuckDB 2.0 keeps to its share and spills the rest to `--temp-dir`, by default `.tmp` in the output folder, or in the working directory with `--in-place`; DuckDB 1.5 can go well past its share when it sorts wide rows with nested columns. PXD030304, a DIA-NN feature view of 229 million rows and 18.3 GB, grew past 100 GB under DuckDB 1.5.2 with its default limit of 80% of RAM, and to 77 GB with DuckDB limited to 48 GB before it was stopped; under DuckDB 2.0 with DuckDB limited to 40 GB it took 40 minutes and peaked at 44 GB. For views of this size, use DuckDB 2.0 (Python 3.11 or later) and set `--max-memory`.

## quantify

Compute protein-level quantification from QPX feature data using [mokume](https://github.com/bigbio/mokume).

### Description {#quantify-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_quantify_cmd

print(generate_description(transform_quantify_cmd))
```

### Parameters {#quantify-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.transform import transform_quantify_cmd

print(generate_params_table(transform_quantify_cmd))
```

### Supported Methods

| Method | Description | Extra Requirements |
| --- | --- | --- |
| `directlfq` | DirectLFQ intensity traces (default) | `pip install "qpx[quantify]"` |
| `maxlfq` | MaxLFQ delayed normalization | `pip install "qpx[quantify]"` |
| `topn` | Average of N most intense peptides | `pip install "qpx[quantify]"` |
| `top3` | Average of 3 most intense peptides | `pip install "qpx[quantify]"` |
| `ibaq` | Intensity-Based Absolute Quantification | `pip install "qpx[quantify]"` + `--fasta` |
| `sum` | Sum of all peptide intensities | `pip install "qpx[quantify]"` |

`maxlfq` runs the MaxLFQ algorithm, not DirectLFQ, even when DirectLFQ is installed. Charge states and peptidoforms of a peptide are summed in each run and label before quantification, so `topn` and `top3` rank peptides. Every target feature in the input is used, so filter a dataset first if you want a stricter confidence threshold.

`--feature-path` takes a feature file, a dataset directory, or a directory partitioned by run. `-o` chooses the format by suffix: `.parquet`, `.tsv`, `.csv`, or, for `ibaq`, the absolute-expression view `.ae.h5ad`.

When an SDRF has several `factor value[...]` columns, `--factor` chooses the condition (`--factor disease`). Without it the first column is used, with a warning.

### Usage Examples {#quantify-examples}

#### DirectLFQ (default) {#quantify-example-directlfq}

```bash
qpxc transform quantify \
    --feature-path ./qpx_output/diann.feature.parquet \
    --method directlfq \
    -o proteins_directlfq.parquet
```

#### iBAQ (requires FASTA) {#quantify-example-ibaq}

```bash
qpxc transform quantify \
    --feature-path ./qpx_output/diann.feature.parquet \
    --method ibaq --fasta proteome.fasta \
    -o proteins_ibaq.tsv
```

#### MaxLFQ with 8 threads {#quantify-example-maxlfq}

```bash
qpxc transform quantify \
    --feature-path ./qpx_output/diann.feature.parquet \
    --method maxlfq --max-cpus 8 \
    -o proteins_maxlfq.parquet
```

#### TopN with normalization {#quantify-example-topn}

```bash
qpxc transform quantify \
    --feature-path ./qpx_output/diann.feature.parquet \
    --method topn --topn-n 5 --normalize \
    -o proteins_top5.parquet
```

### Output Files {#quantify-output}

- **Parquet**: `.parquet` files with protein-level quantification
- **TSV**: `.tsv` files (tab-separated) — determined by output file extension
- **Content**: Protein accessions, sample IDs, and quantified intensities

### Common Issues {#quantify-issues}

**Issue**: `mokume is not installed` / `DirectLFQ is not installed`

- **Solution**: Install with `pip install "qpx[quantify]"` (pulls `mokume[directlfq]>=0.1.0,<0.2`)

**Issue**: `--fasta option is required for the ibaq method`

- **Solution**: Provide a FASTA database file with `--fasta`

### Best Practices {#quantify-best-practices}

- Ensure QPX feature.parquet contains valid `anchor_protein`, `intensities`, and `run_file_name` fields
- If using older QPX datasets, ensure fields have been migrated from legacy names (`precursor_charge` → `charge`, `id_scan` → `scan`)
- Decoy entries (`is_decoy=true`) and zero-intensity rows are automatically filtered
- Use `--normalize` for cross-sample normalization
- Use `--max-cpus` to control parallelism for MaxLFQ

---

## Related Commands

- [Convert Commands](convert.md) - Convert raw data to QPX format
- [Visualization Commands](visualize.md) - Visualize transformed data
- [Statistics Commands](stats.md) - Analyze transformed data
