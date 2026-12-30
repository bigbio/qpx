# Convert Commands

Convert various mass spectrometry data formats to the QPX standard format.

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
            if param.name == "max_memory":
                description = 'Memory limit of the whole command. See <a href="#memory">Memory</a>.'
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

The `convert` command group provides converters for multiple proteomics software outputs, enabling standardization of data formats for downstream analysis. All commands generate parquet-format output files following the QPX specification.

**Shared metadata options.** The commands `diann`, `maxquant`, `fragpipe`, `mzidentml`, `toppic`, `andes`, `openms-consensus`, `proteome-discoverer`, `quantms-msstats`, `spectronaut` and `cdap` accept `--software-name`, `--software-version`, `--software-config`, `--enrich-pride` and `--compute-integrity`. `--software-version` and `--software-config` require `--software-name`. `--enrich-pride` needs `--project-accession`. Without it, or when PRIDE cannot be reached, the command prints a warning and continues. `--compute-integrity` covers the Parquet and h5ad files of the whole output folder, those of other datasets too, but not the `.h5mu` file; give a dataset that is to be verified on its own a folder of its own. The steps run in this order: conversion, `--fasta`, `--software-name`, `--enrich-pride`, MuData, `--compute-integrity`. The `--fasta` option and MuData exist only on `diann`, `openms-consensus` and `andes`.

**Converting into the folder of an earlier conversion.** When the output folder holds a dataset of the same `--output-prefix`, `andes`, `cdap`, `diann`, `fragpipe`, `maxquant`, `mzidentml`, `openms-consensus`, `proteome-discoverer`, `quantms-msstats`, `spectronaut` and `toppic` replace it, or stop. On success, the dataset has the same views as a fresh conversion.

- The new files wait in a folder `.qpx-*` of the output folder until all of them are written, so a conversion that fails before that leaves the earlier dataset as it was. They are then moved into place one by one, and a command that stops there leaves files of both conversions. `--compute-integrity` reads the files after that, so the new ones are in place even if it fails. If a killed command left a `.qpx-*` folder, delete it.
- A view that the command would write is removed when it has no row this time, for instance `fragment` when the report has no fragment columns. The `.h5mu` file is removed unless the command writes a new one.
- A view of that prefix that the command does not write from its options and inputs stops it before it writes, as it describes the earlier views and would be read with the new ones: `fragment` without `--fragments`; `sample`, `run` and the `.sdrf.tsv` copy without `--sdrf-file`, though the top-down commands write `run` without one; `feature` or `pg` for a Spectronaut report without columns for it, or when andes did not quantify; `site` from `transform site`; `mz` and `xic` from `convert mz` and `convert diann-xic`; or an `.ae.h5ad` file. The message lists these files. Add the options or inputs they need, choose another folder or prefix, or delete them.
- An input file that has the name of a file to be replaced stops the command too. The `.sdrf.tsv` copy can be given as `--sdrf-file`.

So write all the views of a dataset with one command, and run `convert mz`, `convert diann-xic` and `convert sdrf`, which add theirs to it, afterwards.

**Modifications.** The converters write `peptidoform` in ProForma with Unimod accessions (`PEPTM[UNIMOD:35]K`). Modification names (`maxquant`, `spectronaut`) and delta masses (`fragpipe`, `cdap`) are resolved with the Unimod release that ships with pyopenms (`ModificationsDB`). A name is looked up among Unimod names and synonyms, with or without the vendor site suffix (`Phospho (STY)`, `Deamidation (NQ)`, `Pyro-glu from E`), plus a few vendor names Unimod lacks (`GlyGly`, `TMT10plex`, `TMT16plex`); a name Unimod does not know stays a name in the peptidoform, with square brackets replaced by parentheses, and is logged. A name for a terminus (`Acetyl (Protein N-term)`, `Amidated (Protein C-term)`) is placed on that terminus. A mass gets the closest Unimod entry within 0.01 Da that Unimod defines at that residue or terminus. Entries of equal mass at the same site resolve only to the modification search engines are configured with (iTRAQ4plex `UNIMOD:214`, not mTRAQ:13C(3)15N(1) `UNIMOD:889`; Butyryl `UNIMOD:1289`, not Crotonaldehyde `UNIMOD:253`). Any other tie (Isovaleryl, 2-methylbutyryl and Pentanoyl on K) and a mass without an entry at that site, such as TMT6plex on Y, are kept as the signed mass (`[+999.1234]`). OpenMS' own `ModificationsDB` entries (record ids from 99900) are not used. `calculated_mz` uses the same Unimod masses.

## Available Commands

- [openms-consensus](#openms-consensus) - Convert an OpenMS consensusXML (+ SDRF) to QPX (interim; pg intensity = OpenMS abundance or unnormalized unique-peptide sum)
- [diann](#diann) - Convert DIA-NN report to QPX format
- [diann-xic](#diann-xic) - Merge DIA-NN XIC exports into one QPX xic view
- [spectronaut](#spectronaut) - Convert Spectronaut report to QPX format
- [maxquant](#maxquant) - Convert MaxQuant output to QPX format
- [fragpipe](#fragpipe) - Convert FragPipe output to QPX format
- [proteome-discoverer](#proteome-discoverer) - Convert Proteome Discoverer text exports to QPX format
- [mzidentml](#mzidentml) - Convert mzIdentML to the PSM view or use `--top-down` for the top-down views
- [andes](#andes) - Convert the bundle of the andes search engine (`--output-parquet`) to QPX
- [toppic](#toppic) - Convert TopPIC top-down PrSM and proteoform XML to QPX
- [cdap](#cdap) - Convert CPTAC CDAP `.psm` files to QPX format
- [mz](#mz) - Convert an mzML spectra directory to a QPX `<prefix>.mz.parquet` (full spectra)
- [sdrf](#sdrf) - Convert SDRF to sample and run parquet files
- [quantms-msstats](#quantms-msstats) - Convert QuantMS `*_msstats_in.csv` plus SDRF to QPX

---

## Memory {#memory}

`--max-memory` limits the whole command. DuckDB gets a share of it and spills what does not fit to `--temp-dir`; the Python side of the converter holds the rest. On Linux the command stops once the process holds more than the limit, which it checks every 50 ms, with the memory it held by then: `--max-memory 1GB is too low: the process held 1068MB, and this input needs more than the limit`. With `--max-memory`, `spectronaut`, `diann-xic`, `mzidentml --top-down` and `andes` run without a peak estimate. The other converters that take this option estimate their peak from the input and reject a limit below the estimate before writing a view. For example, `--max-memory 1GB is too low: this input needs about 2010MB, or 1560MB with --no-mudata`. `diann` estimates it from the report's runs and precursors and the size of `--pg-matrix-path`, which the pg view loads whole, `cdap` and `quantms-msstats` from the size and lines of their input (decompressed, for a gzipped MSstats table), and the others from its size. A DIA-NN TSV report is estimated on its Parquet copy, so a limit too low to copy it stops with the memory it held, or with DuckDB running out of its share. Under a larger limit DuckDB gets what the estimate leaves of it; `spectronaut` gives DuckDB half of the limit beside what the process holds at the start, about 170 MB. `maxquant` converts the protein groups, the SDRF views and the PSMs on threads beside the features, each on its own DuckDB connection; with `--max-cpus`, or under a `--max-memory` without room for a connection per table, it converts one view after another, a lower peak in more time.

On Linux, a command run with `--max-memory` also keeps glibc to two malloc arenas instead of up to eight per CPU, so that more of the memory it frees goes back to the system, for up to 20% more time. A converter that estimates its peak keeps to them only under a limit below about three times what its input needs, where its peak could pass the limit without them, and then to a third, that of the thread watching the limit: under `--max-memory 26100MB`, three times what PDC000615 needs, `cdap` converted it in 132–133 s instead of 157 s, peaking at 17.8–18.6 GiB instead of 17.8 GiB. `spectronaut`, `diann-xic`, `mzidentml --top-down`, `andes` and the other commands that do not estimate a peak always keep to two arenas with `--max-memory`, as does `diann` with a TSV report, whose estimate comes after its copy. Arrow keeps a heap of its own per thread: `ARROW_DEFAULT_MEMORY_POOL=system` in the environment makes it allocate from those arenas too, which lowered `diann` peaks by another 0.2–0.5 GiB.

| Converter | Options | What sets the peak | If it runs out of memory |
| --- | --- | --- | --- |
| `diann` | `--max-memory` | DuckDB, plus Arrow columns of about one million report rows at a time, or of one report row per 15 KB of DuckDB's share of a limit; the pg view is converted after the features, and the MuData view after both. PXD002952 (48 runs, 5.4 million rows) peaked at 5.7 GiB by default; it needs about 2010MB, at which it peaked at 1.7 GiB in 45 s, or 1560MB with `--no-mudata` (1.3 GiB). A Parquet report of 270 runs peaked at 2.1 GiB by default, 1.3 GiB with `2GB` and 0.8 GiB with `1GB`, and needs about 890MB. Under a limit that leaves DuckDB less than 15GB the feature and pg rows, sorted within each batch, come in another order | Set `--max-memory` to the memory the command may use, add `--no-mudata` to need less, and put `--temp-dir` on a large disk. Convert a Parquet report rather than a TSV one |
| `spectronaut` | `--max-memory` | DuckDB plus one batch of Python rows | Set `--max-memory` and put `--temp-dir` on a large disk |
| `cdap`, `quantms-msstats` | `--max-memory` | DuckDB plus one batch of Python rows. The 1.26 GB of PSM files of PDC000615 peaked at 18.6 GiB by default; they need about 8700MB, at which they peaked at 7.2 GiB. The 1.23 GB MSstats table of PXD015261 peaked at 7.2 GiB by default; it needs about 1980MB, at which it peaked at 1.4 GiB | Set `--max-memory` and put `--temp-dir` on a large disk |
| `proteome-discoverer` | `--max-memory` | DuckDB holds the PSM export twice, once per view; `Proteins.txt` is read whole in pandas. The 144 MB `PSMs.txt` of PXD081613 peaked at 2.2 GiB by default; it needs about 1700MB, at which it peaked at 1.5 GiB, and about 2150MB gzipped: DuckDB reads a gzipped export through 640 MB of buffers whatever its size | Set `--max-memory`, then use a machine with more RAM |
| `fragpipe` | `--max-memory` | DuckDB, batches in pandas and the protein table. PXD041421 peaked at 1.3 GiB by default; it needs about 1250MB, at which it peaked at 1.0 GiB | Set `--max-memory`, then use a machine with more RAM |
| `maxquant` | `--max-memory`, `--max-cpus` | Batches of 100,000 rows and the deduplicated tables; `proteinGroups.txt`, the SDRF views and `msms.txt` are converted beside the features, each on its own DuckDB connection, unless `--max-cpus` is given or `--max-memory` has no room for a connection per table. PXD001819 (gzipped evidence) peaked at 0.8 GiB by default; it needs about 880MB, at which it peaked at 0.7 GiB. PXD014145 (TMT, with PSMs) needs about 920MB, or 1580MB with `--include-spectra` | Set `--max-memory`, then use a machine with more RAM |
| `mzidentml` | `--max-memory` | The parsed document and the spectra index, which a limit does not lower. A 1.06 GB file of PXD058551 peaked at 4.4 GiB and needs about 5570MB | Use a machine with more RAM |
| `toppic` | `--max-memory` | The representative PrSM of each proteoform cluster, read before the PrSMs are written, and one batch of rows. The estimate, 145 MB plus 5.5 times the size of the XML files beside what the process holds at the start, leaves out the peaks of `--mzml-dir`. Synthetic PrSM files of 38 and 137 MB peaked at 0.41 and 0.82 GiB by default; the 137 MB one needs about 1130MB, at which it peaked at 0.80 GiB | Set `--max-memory`, then use a machine with more RAM |
| `andes` | `--max-memory` | The features and protein groups are brought to the current specification 50,000 rows at a time as Python rows, about 20 KB each with 18 TMT channels, and the process keeps most of the memory they took; the hits are then written 20,000 at a time with their peaks. The 24 runs of PDC000734 (1,012,746 hits in a 6.8 GB `psms.parquet`, 315,918 features) peaked at 7.0 GiB without MuData, which includes some 300 MB for the protein mapping of every target hit, and at 6.7 GiB under `--max-memory 8GB`; under `7GB` the command stops once the features and protein groups are written, and under `4GB` while it migrates the features. Two of its runs (82,539 hits) peaked at 2.9 GiB | Use a machine with more RAM |
| `openms-consensus` | `--streaming`, `--max-memory` | The in-memory reader peaks near 7× the file size, the streaming one at 1.8–2.6×. Streaming is the default above 1 GB, or under a `--max-memory` too low for the in-memory reader. A 769 MB file of PXD007683 peaked at 4.8 GiB with the in-memory reader, which needs about 5490MB; the streaming reader needs about 2090MB, at which it peaked at 1.8 GiB | Set `--max-memory`, or force `--streaming` |

Writing the output as Hive partitions does not lower the conversion's peak: partition afterwards ([Hive partitioning](../spec/serialization.md#hive-partitioning)).

## diann

Convert DIA-NN report files to QPX format.

### Description {#diann-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_diann_cmd

print(generate_description(convert_diann_cmd))
```

### Parameters {#diann-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_diann_cmd

print(generate_params_table(convert_diann_cmd))
```

### Usage Examples {#diann-examples}

#### Basic Example - Feature Data {#diann-example-basic}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_diann_cmd

print(generate_example(convert_diann_cmd, "Convert a DIA-NN report with default settings:"))
```

#### Advanced Example {#diann-example-advanced}

Convert with a q-value cutoff, mzML info and resource limits:

```bash
qpxc convert diann \
    --report-path tests/examples/diann/full/diann_report.tsv.gz \
    --qvalue-threshold 0.01 \
    --mzml-info-folder tests/examples/diann/full/mzml \
    --sdrf-file tests/examples/diann/full/PXD036609.sdrf.tsv \
    --output-folder ./output \
    --max-memory 8GB \
    --max-cpus 4 \
    --verbose
```

#### Protein Groups with the PG Matrix {#diann-example-pg}

The pg view comes from the report. The pg_matrix file is optional: it fills the
MaxLFQ quantity of a label-free group the report has none for. Its columns, which
DIA-NN names by the path of each raw file, are matched to the runs by file name, or
by the name the report gives the run.

```bash
qpxc convert diann \
    --report-path tests/examples/diann/full/diann_report.tsv.gz \
    --pg-matrix-path tests/examples/diann/full/diann_report.pg_matrix.tsv \
    --sdrf-file tests/examples/diann/full/PXD036609.sdrf.tsv \
    --output-folder ./output \
    --max-memory 16GB \
    --max-cpus 8 \
    --verbose
```

#### XIC Traces from DIA-NN `--xic` Export {#diann-example-xic}

Merge the per-run `*.xic.parquet` files written by DIA-NN's `--xic` option into the dataset's single `xic` view with [diann-xic](#diann-xic), after the report conversion and into the same folder:

```bash
qpxc convert diann \
    --report-path tests/examples/diann/full/diann_report.tsv.gz \
    --sdrf-file tests/examples/diann/full/PXD036609.sdrf.tsv \
    --output-folder ./output
qpxc convert diann-xic \
    --xic-folder ./diann_xic \
    --output-folder ./output
```

### Output Files {#diann-output}

Output files generated:

- **Feature**: `{output-prefix}.feature.parquet` (always produced)
- **Protein Group**: `{output-prefix}.pg.parquet` (always produced, from the report; `--pg-matrix-path` fills missing MaxLFQ quantities)
- **Sample and run**: `{output-prefix}.sample.parquet` and `{output-prefix}.run.parquet` (produced with `--sdrf-file`. Without it a label-free report converts to the other views with a warning, and `missed_cleavages` stays null, the SDRF giving the enzyme; a plexDIA report needs it, since its `comment[label]` values give the channels' samples)
- **Peptide-protein map**: `{output-prefix}.pepmap.parquet` (every protein in `Protein.Ids` for each converted peptidoform)
- **Mass spectra**: `{output-prefix}.mz.parquet` (produced when `--mzml-info-folder` contains `*_ms2_info.parquet`; feature-matched MS2 spectra only)
- **XIC**: `{output-prefix}.xic.parquet`, written by [diann-xic](#diann-xic)
- **MuData**: `{output-prefix}.h5mu` (written by default; `--no-mudata` skips it)

### Common Issues {#diann-issues}

**Issue**: Out of memory errors with large files

- **Solution**: Set `--max-memory` to the memory the command may use: a limit too low for the report stops it before it writes a view, with the limit it needs, and `--no-mudata` needs less. See [Memory](#memory). A TSV report, or a Parquet report with row groups of more than about 500,000 rows (DIA-NN writes millions per group), is first copied once to a temporary Parquet file in the temp directory (`--temp-dir`); other Parquet reports are read in place.

**Issue**: Slow processing

- **Solution**: Increase `--max-cpus` to utilize more CPU cores

**Issue**: Missing mzML info files

- **Solution**: Ensure all mzML info TSV files are in the specified folder with correct naming

**Issue**: Warning that report runs are not in the SDRF

- **Solution**: Add an SDRF row for each run the warning names, with that name in `comment[data file]` and the columns of the sample it was acquired from. Without it, no run or sample row describes the run's protein groups and features, and `qpxc validate` reports them. DIA-NN `--hybrid` (2.8 Enterprise) reports the PRM identifications of each raw file as a separate virtual run, named after the file with `-PRM` added, which an SDRF of the raw files does not list.
- **MS-info folder**: With `--mzml-info-folder`, only runs that have a `<run>_ms_info.parquet` keep their features, unless the folder has no such file at all: then every run keeps them, without scan numbers. A `-PRM` run has none, so its features are dropped and a second warning names it; its protein groups are still written and still need the SDRF row. To keep its features, convert without `--mzml-info-folder`: features then get no scan numbers from MS-info, and no `mz.parquet` is written.

### Best Practices {#diann-best-practices}

- Use Q-value threshold of 0.05 or lower for high-confidence results
- See [Memory](#memory) for large reports, and [Hive partitioning](../spec/serialization.md#hive-partitioning) for partitioning the output afterwards
- Use verbose mode during initial testing to diagnose issues
- Ensure SDRF file correctly matches sample names in DIA-NN report
- DIA-NN names the run of a `.dia` file after the file it converted: `X.wiff` for `X.wiff.dia`. The SDRF can list either file: the run is `X` if it lists `X.wiff`, and `X.wiff` if it lists `X.wiff.dia`
- When passing a pg_matrix, ensure it comes from the same DIA-NN run as the report

---

## diann-xic

Merge DIA-NN per-run XIC exports into one dataset-level QPX `xic.parquet`.

### Description {#diann-xic-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_diann_xic_cmd

print(generate_description(convert_diann_xic_cmd))
```

### Parameters {#diann-xic-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_diann_xic_cmd

print(generate_params_table(convert_diann_xic_cmd))
```

### Usage Example {#diann-xic-example}

```bash
qpxc convert diann-xic \
    --xic-folder ./diann_xic \
    --output-folder ./output \
    --output-prefix PXD014414 \
    --xic-selection targets \
    --xic-window apex \
    --xic-extraction-window-seconds 10 \
    --xic-qvalue-threshold 0.01
```

`--xic-folder` must contain the `*.xic.parquet` files written by DIA-NN's
`--xic` option. All runs are merged into `PXD014414.xic.parquet`; `run_file_name`
distinguishes them. The file footer records `xic_selection`, `xic_window`,
`xic_extraction_window_seconds`, `xic_qvalue_threshold`, `xic_smoothed`,
`xic_zero_points`, `xic_rt_unit` and `transition_format`. Written into the
folder of a `qpxc convert diann` conversion with the same prefix (`diann` when
neither command is given `--output-prefix`), the view joins that dataset: its
ontology rows and a provenance step are added and a recorded integrity is
refreshed. The export of a run `run1` has the name of the view of a dataset
`run1`, so the command stops where the view would replace one of the exports.
Write the view into another folder than theirs: among them, the next run of the
command takes it for an export and stops.

### Output Files {#diann-xic-output}

- **XIC**: `{output-prefix}.xic.parquet`

---

## spectronaut

Convert Spectronaut report files to QPX format.

### Description {#spectronaut-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_spectronaut_cmd

print(generate_description(convert_spectronaut_cmd))
```

### Parameters {#spectronaut-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_spectronaut_cmd

print(generate_params_table(convert_spectronaut_cmd))
```

### Usage Examples {#spectronaut-examples}

#### Basic Example {#spectronaut-example-basic}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_spectronaut_cmd

print(generate_example(convert_spectronaut_cmd, "Convert Spectronaut data with default settings:"))
```

#### With SDRF Metadata {#spectronaut-example-sdrf}

```bash
qpxc convert spectronaut \
    --report-path report.tsv \
    --sdrf-file data.sdrf.tsv \
    --output-folder ./qpx_output \
    --qvalue-threshold 0.01 \
    --verbose
```

#### Large Dataset with Custom DuckDB Settings {#spectronaut-example-large}

```bash
qpxc convert spectronaut \
    --report-path large_report.tsv \
    --sdrf-file data.sdrf.tsv \
    --output-folder ./qpx_output \
    --max-memory 16GB \
    --max-cpus 8 \
    --verbose
```

### Report Layouts {#spectronaut-layouts}

Both Spectronaut layouts are read: the long report and the pivot report, whose
columns are one per run and quantity (`[1] run.raw.EG.Channel1Quantity`). A
pivot report is melted to one row per precursor and run, whose name is that of
the file in the column without its extension, and a run where all of a
precursor's quantities are `Filtered` has no feature row. Pivot reports usually
carry no scores, so `--qvalue-threshold` warns and applies no filter when
`EG.Qvalue` is absent.

`EG.Channel<N>Quantity` columns become one `intensities` entry per label.
Spectronaut does not name its channels: they are assumed lightest first, and
take the SDRF's SILAC labels in that order, or `SILAC light`, `medium` and
`heavy` without an SDRF. If channel 1 of your workflow is not the lightest
label, the labels are wrong. Check them against the workflow's labeling setup.

A report converts to the views it has columns for, and warns about the others.
A report with channels writes no `pg` view, because `PG.Quantity` is not per
channel. A protein-level report, without precursor columns, writes no `feature`
view.

### Output Files {#spectronaut-output}

Output files generated:

- **Feature**: `{output-prefix}.feature.parquet`
- **Protein Group**: `{output-prefix}.pg.parquet`
- **Fragment**: `{output-prefix}.fragment.parquet` (with `--fragments`, the fragments of the features in the feature view)
- **Ontology**: `{output-prefix}.ontology.parquet` (score CV terms)
- **Provenance**: `{output-prefix}.provenance.parquet` (conversion metadata)

### Supported Spectronaut Columns {#spectronaut-columns}

The converter auto-detects column names from the Spectronaut report, supporting both standard and custom column naming. Key mapped columns include:

| Spectronaut Column | QPX Field | Notes |
| --- | --- | --- |
| `R.FileName` | `run_file_name` | File extension stripped, unless the SDRF has the run under that name |
| `PEP.StrippedSequence` | `sequence` | Bare amino acid sequence |
| `EG.ModifiedSequence` | `peptidoform` | Converted to ProForma notation |
| `FG.Charge` | `charge` | Precursor charge state |
| `FG.Quantity` | `intensities[0].intensity` | Raw precursor intensity |
| `EG.Qvalue` | `precursor_qvalue` | Run-level precursor q-value, filtered by `--qvalue-threshold` |
| `PG.ProteinGroups` | `pg_accessions` | Semicolon-delimited protein groups |
| `PG.Quantity` | `pg.intensity` | Protein group quantity |

### Common Issues {#spectronaut-issues}

**Issue**: European decimal separator (comma instead of period)

- **Solution**: None needed. The converter takes the separator of a long report from a number with decimals in a column that it reads, and reads a comma in the number columns of a pivot report as a decimal comma

**Issue**: Out of memory with large reports

- **Solution**: Set `--max-memory` so DuckDB spills to disk, as [Memory](#memory) describes

**Issue**: Missing modifications in output

- **Solution**: Ensure `EG.ModifiedSequence` column is present in the Spectronaut export

### Best Practices {#spectronaut-best-practices}

- Export all required columns from Spectronaut (at minimum: `R.FileName`, `PEP.StrippedSequence`, `EG.ModifiedSequence`, `FG.Charge`, `FG.Quantity`, `PG.ProteinGroups`)
- Provide SDRF file for complete sample and run metadata
- Use Q-value threshold of 0.01 or 0.05 for high-confidence results

---

## maxquant

Convert MaxQuant output to QPX format.

### Description {#maxquant-description}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_maxquant_cmd

print(generate_description(convert_maxquant_cmd))
```

### Parameters {#maxquant-parameters}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_maxquant_cmd

print(generate_params_table(convert_maxquant_cmd))
```

### Usage Examples {#maxquant-examples}

#### Basic Example {#maxquant-example-basic}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_maxquant_cmd

print(generate_example(convert_maxquant_cmd, "Convert MaxQuant data with default settings:"))
```

#### PSM Data Only {#maxquant-example-psm}

```bash
qpxc convert maxquant \
    --msms-file tests/examples/maxquant/maxquant_simple/msms.txt \
    --output-folder ./output \
    --view psm \
    --include-spectra \
    --output-prefix maxquant_psm
```

#### Feature Data with Protein Groups {#maxquant-example-feature}

```bash
qpxc convert maxquant \
    --evidence-file tests/examples/maxquant/maxquant_full/evidence.txt.gz \
    --protein-groups-file tests/examples/maxquant/maxquant_full/proteinGroups.txt \
    --sdrf-file tests/examples/maxquant/maxquant_full/PXD001819.sdrf.tsv \
    --output-folder ./output \
    --view feature --view pg \
    --verbose
```

#### PSM and Feature Data {#maxquant-example-all}

```bash
qpxc convert maxquant \
    --msms-file tests/examples/maxquant/maxquant_simple/msms.txt \
    --evidence-file tests/examples/maxquant/maxquant_simple/evidence.txt \
    --sdrf-file tests/examples/maxquant/maxquant_simple/sdrf.tsv \
    --output-folder ./output \
    --output-prefix maxquant_psm_feature \
    --view psm --view feature \
    --verbose
```

### Modification sites {#maxquant-sites}

`--sites-file` converts a `<modification>Sites.txt` table into the [site view](../spec/site.md#quantified-sites). Repeat it for several modifications. Each experiment's runs come from `--evidence-file` or the SDRF.

```bash
qpxc convert maxquant \
    --evidence-file evidence.txt \
    --protein-groups-file proteinGroups.txt \
    --sites-file "Phospho (STY)Sites.txt" \
    --output-folder ./qpx_output
```

### Output Files {#maxquant-output}

Depending on `--view`:

- **PSM**: `{output-prefix}.psm.parquet`
- **Feature**: `{output-prefix}.feature.parquet`
- **Protein Group**: `{output-prefix}.pg.parquet`
- **Peptide-protein map**: `{output-prefix}.pepmap.parquet`, from `Proteins` of `evidence.txt`
- **Protein**: `{output-prefix}.protein.parquet`, from `proteinGroups.txt`
- **Site**: `{output-prefix}.site.parquet`, with `--sites-file`

### Common Issues {#maxquant-issues}

**Issue**: Memory errors with large evidence files

- **Solution**: Set `--max-memory`, which converts the views one after another rather than beside the features when it has no room for a DuckDB connection per view, or with `--max-cpus` under any limit, and stops with the limit the input needs when it is too low, then use a machine with more RAM ([Memory](#memory))

**Issue**: Missing Q-value information

- **Solution**: Provide `--protein-groups-file` for accurate Q-value mapping

**Issue**: `The SDRF TMT labels [...] match no TMT plex`

- **Solution**: Each `Reporter intensity N` column is read as the channel at that position of the TMT or iTRAQ plex (TMT6 to TMTpro 18, iTRAQ 4 and 8; partial plexes too) that holds all SDRF `comment[label]` values, so labels from different plexes cannot be mapped. When MaxQuant was set up with only the SDRF's channels, so that the table has one reporter column per label and no plex has that many channels (TMT128N to TMT131C of TMT11 in eight columns), the columns are those channels in plex order. Every conversion given `--sdrf-file`, a PSM-only one too, resolves the plex first and stops before writing any file.

**Issue**: `The table has N reporter columns, but the SDRF labels [...] are neither one per column nor channels of a N-channel ... plex`

- **Solution**: The reporter columns are the channels MaxQuant was set up with, and these SDRF labels do not say which column is which: the eleven TMT11 labels for a run set up with eight of them, say. List in the SDRF only the channels of the MaxQuant setup. A table of a larger plex than the SDRF's is read by reporter mass: TMT6 labels in ten columns read the TMT10 channels of their mass (`TMT128` is `TMT128C`, column 5), and TMT10 labels in eleven columns read columns 1 to 10. The conversion stops before writing any file.

**Issue**: `proteinGroups.txt has no per-experiment intensity columns`

- **Solution**: MaxQuant set up without experiment names writes only the total columns (`Intensity`, `Reporter intensity N`), the quantities of one experiment of all its raw files. Give `--evidence-file`: its raw files are the `grouped_runs` of the protein groups

### Best Practices {#maxquant-best-practices}

- Use `--view` to choose which views are written
- Always provide `--protein-groups-file` when available: features then take the protein group their `Protein group IDs` name, the membership the pg view carries
- Provide `--peptides-file` with the feature conversion: peptides.txt's `Unique (Proteins)` finds peptides that evidence.txt's `Proteins` maps to one protein but the FASTA holds in several, which are then not `unique` ([MaxQuant mapping](../spec/tool-mappings.md))
- Ensure SDRF sample names match MaxQuant experiment names
- Provide `--sdrf-file` with the PSM and feature conversions: MaxQuant leaves fixed modifications out of `Modified sequence`, so the SDRF's `MT=fixed` modifications, else those of the `parameters.txt` or `summary.txt` next to the input, are added to the peptidoforms to match `calculated_mz`. TMT, iTRAQ and SILAC labels among the SDRF's are skipped: the isobaric label comes from the SDRF channel labels, a SILAC label from `Labeling state`. A warning is logged for each fixed modification that cannot be placed, and when no source declares one
- Use compressed files (.gz) to save disk space
- Use `--include-spectra` flag if downstream analysis requires spectral information

---

## fragpipe

Convert FragPipe output to QPX format.

### Description {#fragpipe-description}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_fragpipe_cmd

print(generate_description(convert_fragpipe_cmd))
```

### Parameters {#fragpipe-parameters}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_fragpipe_cmd

print(generate_params_table(convert_fragpipe_cmd))
```

### Usage Examples {#fragpipe-examples}

#### Basic Example {#fragpipe-example-basic}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_fragpipe_cmd

print(generate_example(convert_fragpipe_cmd, "Convert FragPipe PSM data with default settings:"))
```

#### With Custom Settings {#fragpipe-example-custom}

```bash
qpxc convert fragpipe \
    --psm-file /path/to/psm.tsv \
    --output-folder ./output \
    --output-prefix fragpipe_psm
```

#### TMT and iTRAQ {#fragpipe-example-tmt}

`combined_ion.tsv` and `combined_protein.tsv` hold MS1 intensities only, so convert each plex from its own reports. Its `annotation.txt` names the channel columns, and its `psm.tsv` the raw runs:

```bash
qpxc convert fragpipe \
    --psm-file plex1/psm.tsv \
    --ion-file plex1/ion.tsv \
    --pg-file plex1/protein.tsv \
    --annotation-file plex1/annotation.txt \
    --tmt-report tmt-report/abundance_protein_MD.tsv \
    --sdrf-file study.sdrf.tsv \
    --output-folder ./output \
    --output-prefix plex1
```

The labels come from the channel of each annotation line (`127N` is `TMT127N`), and they must match the SDRF `comment[label]` values for `qpxc validate` and `design_matrix()` to resolve the samples.

### Output Files {#fragpipe-output}

- **Output**: `{output-prefix}.psm.parquet`
- **Format**: Parquet file containing PSM data
- **Schema**: Conforms to QPX PSM specification

---

## proteome-discoverer

Convert the text exports of a Proteome Discoverer consensus result to QPX format. Export `PSMs`, `Proteins` and `Input Files` from the result; the `.pdResult` file itself is not read.

When `Delta Score` and `DeltaScore` both hold a value in a row, the converter writes their common value once or stops if they differ. It applies the same rule to `SVM Score` and `Percolator SVMScore`. A conflict reports both column names and values.

### Parameters {#proteome-discoverer-parameters}

```python exec="1" session="doc_utils" html="1"
from qpx.cli.convert import convert_proteome_discoverer_cmd

print(generate_params_table(convert_proteome_discoverer_cmd))
```

### Usage Examples {#proteome-discoverer-examples}

```bash
qpxc convert proteome-discoverer \
    --psm-file study_PSMs.txt \
    --proteins-file study_Proteins.txt \
    --input-files study_InputFiles.txt \
    --sdrf-file study.sdrf.tsv \
    --output-folder ./output
```

What each view takes from the exports is in [Converter coverage](../spec/converter-coverage.md#proteome-discoverer).

---

## mzidentml

Convert mzIdentML (.mzid) files to QPX PSM parquet format.

### Description {#mzidentml-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_mzidentml_cmd

print(generate_description(convert_mzidentml_cmd))
```

### Parameters {#mzidentml-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_mzidentml_cmd

print(generate_params_table(convert_mzidentml_cmd))
```

### Usage Examples {#mzidentml-examples}

#### Basic Example {#mzidentml-example-basic}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_mzidentml_cmd

print(generate_example(convert_mzidentml_cmd, "Convert an mzIdentML file with default settings:"))
```

#### With Spectral Data from an MGF {#mzidentml-example-spectral}

```bash
qpxc convert mzidentml \
    --mzid-path /path/to/results.mzid \
    --mgf-path /path/to/spectra.mgf \
    --include-spectra \
    --output-folder ./output \
    --output-prefix psm_with_spectra
```

`--mgf-path` alone fills scan numbers and m/z; `--include-spectra` also attaches the whole spectrum of each PSM as `mz_array` and `intensity_array`.

#### Top-Down Results {#mzidentml-example-top-down}

```bash
qpxc convert mzidentml \
    --mzid-path /path/to/topdown.mzid \
    --top-down \
    --output-folder ./output \
    --output-prefix run
```

`--top-down` writes the [prsm](../spec/prsm.md) and [proteoform_composition](../spec/proteoform-composition.md) views instead of `psm`, `pg` and `pepmap`: the intact proteoform is a `Peptide` whose `PeptideSequence` is the whole proteoform, and its protein and termini are the `PeptideEvidence`'s `dBSequence_ref` and `start`/`end`. The neutral masses are derived as `(m/z - proton) * charge`, and the PrSMs of one composition are aggregated into one `proteoform_composition` row. A `PeptideEvidence` that states no terminus leaves `protein_start`/`protein_end` null and `termini_determined` false, so that PrSM links to no composition row. A file without `--top-down` is converted as bottom-up; with `--top-down`, a file that does not look like a top-down result gets a warning.

With `--include-spectra` (and `--mzml-dir` when the `SpectraData@location` values are not readable as they are), each PrSM also gets the `mz_array` and `intensity_array` of its scan:

```bash
qpxc convert mzidentml \
    --mzid-path /path/to/topdown.mzid \
    --top-down --include-spectra --mzml-dir ./mzml \
    --output-folder ./output --output-prefix run
```

### Supported Native ID Formats {#mzidentml-native-id}

The converter supports multiple native ID formats for scan number extraction:

| Format | Vendor/Source | Example |
| --- | --- | --- |
| `scan=XXX` | Thermo | `controllerType=0 controllerNumber=1 scan=12345` |
| `cycle=XXX` | Waters/Agilent | `sample=1 period=1 cycle=1055 experiment=4` |
| `index=XXX` | Generic | `index=500` |
| `spectrum=XXX` | Various | `spectrum=999` |

### Output Files {#mzidentml-output}

- **Output**: `{output-prefix}.psm.parquet`
- **Format**: Parquet file containing PSM-level data
- **Schema**: Conforms to QPX PSM specification

### Supported mzIdentML Features {#mzidentml-features}

- **Compressed files**: Supports both `.mzid` and `.mzid.gz` formats
- **Modifications**: Full support for UNIMOD and custom modifications
- **Scores**: Extracts all CV-term scores with `higher_better` flag annotation
- **Decoy detection**: Automatic detection via `isDecoy` attribute; a file that marks no decoy falls back to the accession prefixes `DECOY`, `decoy_` and `rev_` (Kojak). A decoy whose accession has no marker, which is that of its target (xiFDR), gets `DECOY_` before it in every view; one with a marker (`XXX_`, `REV_`) keeps it
- **Repeated identifications**: an identification that a spectrum result lists twice (xiFDR) is one PSM, the first
- **Multi-file support**: Handles mzIdentML referencing multiple spectra files

### Best Practices {#mzidentml-best-practices}

- Use compressed `.mzid.gz` files to save disk space
- Enable `--include-spectra` only when spectral arrays are needed for downstream analysis

### Common Issues {#mzidentml-issues}

**Issue**: No spectra attached from the MGF

- **Solution**: Pass `--include-spectra` with `--mgf-path`, and check that the MGF's `index=` values match the spectrum references of the mzIdentML

**Issue**: Scan numbers not extracted correctly

- **Solution**: Check if your native ID format is supported; the converter auto-detects common formats

---

## andes

### Description {#andes-description}

Converts the directory [andes](https://github.com/bigbio/andes) writes with `--output-parquet`. andes searches the spectra, rescores the hits with Percolator (`--rescore`), localizes modification sites (`--localize ipf`) and quantifies TMT, iTRAQ or label-free precursors. The directory holds `psms.parquet` in the OpenMS idparquet layout and `search_params.parquet`, and, under QPX 1.1, `quantms.feature.parquet` when andes quantifies and `quantms.pg.parquet` when it also infers protein groups.

- `psm` takes one row per hit of `psms.parquet`. With `--rescore`, that is the hit Percolator keeps for each spectrum; without it, each ranked hit. The run is the hit's spectrum file, as `reference_file_name` names it, not `run_identifier`, which names the whole search. The scan is the spectrum's native id encoded as [scan numbers](../spec/scan.md) describe (`frame=120 scan=475` is `[120, 475]`, a default Thermo id its scan number), and andes' own scan number for an MGF title. `hit_index` + 1 is the `rank` score, the hit's position among the hits andes writes for its spectrum: with `--rescore` it need not be 1, and a hit in second position can pass the FDR. andes gives hits of equal `RankScore` the same rank but writes only their positions, so these take consecutive ranks; `rankscore` keeps the score. `q-value` gives `qvalue`, the other scores keep their values under snake_case names (`RawScore` is `rawscore`, the main score `andes:RawScore` is `andes_rawscore`), `predicted_rt` is converted from minutes to seconds, and the spectrum's peaks become `mz_array` and `intensity_array`. `andes:ipf_site_probabilities` gives `modification_candidates`, and each placed site takes the probability andes gives it as its `localization_probability`. andes keeps the placement of the search, which need not be the most likely site. When the N-terminus carries a fixed modification, such as TMT, andes does not move a modification on the first residue or to it: a site placed there is an assigned candidate without a probability, the first residue is no alternative site of the others, and a modification placed only there has no candidates. `missed_cleavages` counts the sites andes' enzyme cleaves, with andes' rules: its trypsin and chymotrypsin cleave before proline, and its Glu-C after E only. A protein andes matches at several places is one accession of `protein_accessions`.
- `feature` and `pg` are brought to the current specification, as `qpxc migrate` does; the quantity 0 of a channel that andes did not quantify becomes null. A feature names its PSMs by row number in `psms.parquet` (`psm_ids`); the converter writes each link as the PSM's `feature_id` instead. `qpxc migrate` cannot keep these links, because the directory has no `psm` view, and it warns that it drops them. With `--mbr`, a feature andes transferred from another run names no PSM; its `evidence_type` gives `identification_type` (`identified` is `direct`, `transfer_ms1` and `transfer_ms2` are `transferred`) and `transfer_q` gives `match_qvalue`. Its other `--mbr` columns have no field: `quant_q` and `quantity_se` become scores of `additional_scores`, `claimed_by` and `claim_co_apex` entries of `cv_params`. The reporter scan and its MS level, which andes writes as cv_params, become `quant_scan` and `quant_ms_level`, its `precursor_purity` score `parent_ion_fraction`, and its `interference` score, the share of the reporter signal that andes attributes to co-isolated peptides, the score `reporter_interference`. For a feature in a protein group andes inferred, `unique` and `is_group_unique` are judged on the proteins that the target hits of its sequence, I and L alike as andes infers them, map to in `psms.parquet`, against the groups of the pg view; decoys marked with andes' default `XXX_` prefix do not count, while those of a search run with another `--decoy-prefix` or `--decoy-suffix` do, as the directory does not record them. andes' own group specificity, its `unique`, also counts the groups it inferred above its protein FDR, which the pg view leaves out, and is kept as the `andes_group_unique` entry of `cv_params`. On PDC000734, 6,085 features andes called shared are specific to their reported group, and 4,288 features of one-protein groups are not unique, as their peptide maps to other proteins too. A grouped feature whose sequence has no target hit, and a decoy feature, have null `unique` and `is_group_unique`; so do grouped features migrated by `qpxc migrate`, which does not read `psms.parquet`. Without protein groups, `unique` is andes' own, true when the peptide maps to one protein, and `is_group_unique` is null. andes quantifies each protein group per run, so a quantified pg row names one run in `grouped_runs`, as in `cdap` and `spectronaut`; the groups it identifies without quantifying have no label and name the runs its features come from.
- `sample` and `run` come from `--sdrf-file`. Without it, neither is written: TMT labels need the SDRF channels.

### Parameters {#andes-parameters}

| Parameter | Description | Default |
| --- | --- | --- |
| `--andes-dir` | Directory written by `andes --output-parquet` (required) | --- |
| `--output-folder` | Output directory (required) | --- |
| `--output-prefix` | Prefix of the QPX files | `andes` |
| `--sdrf-file` | SDRF of the runs: writes the sample and run views | No sample or run view |
| `--project-accession` | PRIDE/ProteomeXchange accession | --- |
| `--fasta` | FASTA for the protein properties of the pg view | --- |
| `--mudata` / `--no-mudata` | Write the MuData view | On |
| `--max-memory` | Memory limit of the whole command; see [Memory](#memory) | No limit |
| `--max-cpus` | Maximum number of threads | All CPUs |
| `--temp-dir` | Directory for DuckDB spill files | `.tmp` in the output folder |
| `--verbose` | Enable verbose logging | Off |

Run `qpxc convert andes --help` for the full option list.

### Usage Example {#andes-example}

```bash
# A TMTpro run of andes --rescore --localize ipf, with its SDRF
qpxc convert andes \
    --andes-dir PDC000734.idparquet \
    --sdrf-file PDC000734.sdrf.tsv \
    --output-folder ./qpx_output
```

### Output Files {#andes-output}

- `{PREFIX}.psm.parquet` — the hits, linked to their features
- `{PREFIX}.feature.parquet`, `{PREFIX}.pg.parquet` — when the directory holds rows of them
- `{PREFIX}.sample.parquet`, `{PREFIX}.run.parquet` — with `--sdrf-file`
- `{PREFIX}.ontology.parquet`, `{PREFIX}.dataset.parquet`, `{PREFIX}.provenance.parquet` — metadata

---

## toppic

### Description {#toppic-description}

Converts TopPIC top-down results to the QPX top-down views. `--prsm-path` reads `*_prsm.xml` (or `*_prsm_cutoff.xml`) into `{PREFIX}.prsm.parquet`, one row per proteoform-spectrum match. `--proteoform-path` reads `*_proteoform.xml` (or `*_proteoform_cutoff.xml`) into `{PREFIX}.proteoform_composition.parquet`, one row per proteoform.

TopPIC groups its PrSMs into proteoform clusters (`proteo_cluster_id`), refining an unknown mass shift per spectrum, so the spectra of one cluster can differ in a shift's last digits. Every PrSM of a cluster gets the `proteoform_composition_id` of the cluster's representative: its entry in the proteoform file, or without one the cluster's PrSM with the smallest E-value. The `proteoform_composition` row takes the representative's composition; each `prsm` row keeps its own. A PrSM without a cluster id is its own proteoform.

The proteoform file is the producer's **cutoff** result: when it is given, the PrSMs of the clusters it does not report are left out, so every `prsm` row resolves to a `proteoform_composition` row, and the row's `intensity` is the file's `proteo_inte`. Without it, the proteoform view is aggregated from the PrSMs.

See [PrSM](../spec/prsm.md) and [Top-Down Proteoforms](../spec/proteoform-composition.md) for the views.

### Parameters {#toppic-parameters}

| Parameter | Description | Default |
| --- | --- | --- |
| `--prsm-path` | TopPIC PrSM XML (required) | --- |
| `--proteoform-path` | TopPIC proteoform XML; the cutoff result | Aggregate from the PrSMs |
| `--output-folder` | Output directory | Current directory |
| `--output-prefix` | Prefix of the QPX files | `toppic` |
| `--run-file-name` | Run name for every row | Base name of the PrSM's `file_name` |
| `--max-qvalue` | Keep PrSMs at or below this PrSM-level q-value | All rows |
| `--mzml-dir` | Directory of the run's mzML files; attaches `mz_array`/`intensity_array` to the PrSMs of a single scan (a combined spectrum is not in the mzML) | No peaks |
| `--project-accession` | PRIDE/ProteomeXchange accession | --- |
| `--max-memory` | Memory limit of the whole command; see [Memory](#memory) | No limit |
| `--max-cpus` | Maximum number of threads | All CPUs |
| `--temp-dir` | Directory for DuckDB spill files | `.tmp` in the output folder |
| `--verbose` | Enable verbose logging | Off |

Run `qpxc convert toppic --help` for the full option list.

### Usage Examples {#toppic-examples}

```bash
# The TopPIC output of one run (calf histones, HCD 30%, 1 ug)
qpxc convert toppic \
    --prsm-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_prsm.xml \
    --proteoform-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_proteoform.xml \
    --output-folder ./qpx_output \
    --output-prefix 20260508_C4_histone_calf_HCD30_1ug_1

# PrSM file only, at 1% PrSM-level q-value
qpxc convert toppic \
    --prsm-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_prsm.xml \
    --max-qvalue 0.01 \
    --output-folder ./qpx_output

# Attach the mzML peaks of each identified scan (mz_array, intensity_array)
qpxc convert toppic \
    --prsm-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_prsm.xml \
    --proteoform-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_proteoform.xml \
    --mzml-dir ./mzml \
    --output-folder ./qpx_output \
    --output-prefix 20260508_C4_histone_calf_HCD30_1ug_1
```

### Output Files {#toppic-output}

- `{PREFIX}.prsm.parquet` — proteoform-spectrum matches
- `{PREFIX}.proteoform_composition.parquet` — proteoforms with their proteoform-level q-value and quantity
- `{PREFIX}.run.parquet` — a minimal run view (no sample channels; add them with `qpxc convert sdrf`)
- `{PREFIX}.dataset.parquet`, `{PREFIX}.provenance.parquet` — metadata

### Common Issues {#toppic-issues}

**Issue**: `TopPIC proteoform ... spans N residue(s) but its sequence has M`

- **Solution**: The `proteo_match_seq` annotation is inconsistent with `start_pos`/`end_pos`. Check that the file is the PrSM/proteoform XML of the same search, not a hand-edited export.

**Issue**: far fewer PrSMs than the PrSM file holds

- **Solution**: `--proteoform-path` restricts the PrSM view to the proteoforms of the cutoff file. Omit it to keep every PrSM.

---

## cdap

Convert CPTAC CDAP `.psm` files to QPX format.

### Description {#cdap-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_cdap_cmd

print(generate_description(convert_cdap_cmd))
```

### Parameters {#cdap-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_cdap_cmd

print(generate_params_table(convert_cdap_cmd))
```

### Usage Examples {#cdap-examples}

#### Basic Example {#cdap-example-basic}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_cdap_cmd

print(generate_example(convert_cdap_cmd, "Convert one CPTAC CDAP study directory with default settings:"))
```

#### Select Output Structures {#cdap-example-structures}

```bash
qpxc convert cdap \
    --psm-dir /data/CPTAC/PDC000440 \
    --output-folder ./qpx_output/PDC000440 \
    --project-accession PDC000440 \
    --view psm --view feature
```

### Output Files {#cdap-output}

Depending on `--view`:

- **PSM**: `{output-prefix}.psm.parquet`
- **Feature**: `{output-prefix}.feature.parquet`, one row per peptidoform, charge and fraction run, with one `intensities` entry per channel (null where CDAP reports no signal). A target feature lists its target proteins alone
- **Protein Group**: `{output-prefix}.pg.parquet`, one row per group, channel and quantification unit. `grouped_runs` is the plex: from `--sdrf-file`, else the runs that differ only in a `_fNN` suffix. `pdc2qpx` takes it from PDC metadata. Decoy accessions keep CDAP's `XXX_` marker, so decoys form groups of their own
- **Ontology**: `{output-prefix}.ontology.parquet`
- **Provenance**: `{output-prefix}.provenance.parquet`
- **Dataset**: `{output-prefix}.dataset.parquet`

### Best Practices {#cdap-best-practices}

- Point `--psm-dir` to one CPTAC study directory containing `*.psm` files
- Use `--view` to write only the views you need
- See [Memory](#memory) for full-scale CPTAC studies

---

## mz

Convert a directory of mzML spectra to a QPX `<prefix>.mz.parquet` (full spectra).

### Description {#mz-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_mz_cmd

print(generate_description(convert_mz_cmd))
```

### Parameters {#mz-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_mz_cmd

print(generate_params_table(convert_mz_cmd))
```

### Usage Examples {#mz-examples}

#### All MS Levels (full spectra) {#mz-example-all}

```bash
qpxc convert mz \
    --mzml-dir /data/CPTAC/PDC000109/mzml \
    --output ./qpx_output/PDC000109.mz.parquet
```

#### MS2 Only {#mz-example-ms2}

```bash
qpxc convert mz \
    --mzml-dir /data/CPTAC/PDC000109/mzml \
    --output ./PDC000109.mz.parquet \
    --ms-levels 2
```

### Output Files {#mz-output}

A single `mz.parquet` with one row per spectrum:

- `id`, `run_file_name`, `scan` — spectrum identity and linkage to PSM / feature
- `ms_level`, `scan_start_time`, `total_ion_current`, `centroid`
- `precursors` — precursor m/z, charge, isolation window (MS2+)
- `mz`, `intensity` — full peak arrays

Written as `<prefix>.mz.parquet` beside the `<prefix>.ontology.parquet` of a dataset, the command adds the rows of the mz view to that ontology view and, when the dataset view holds an integrity record, records the integrity of the dataset again. A standalone mz file gets no ontology view, and a file beside an ontology view that is not named `<prefix>.mz.parquet` stays outside that dataset, with a warning.

### Best Practices {#mz-best-practices}

- Reads `.mzML` and `.mzML.gz` directly (no manual decompression needed)
- Omit `--ms-levels` (or use `1,2`) for full spectra; precursor-level LFQ
  reanalysis (e.g. quantms) needs MS1 in addition to MS2
- Each spectrum carries `run_file_name` + `scan` so it joins back to PSM / feature

---

## sdrf

Convert SDRF metadata files to QPX sample and run parquet format.

`run.acquisition_start` keeps the first valid `comment[acquisition date]` per run. The optional `--mzml-dir` reads mzML `run/@startTimeStamp` headers for runs without an SDRF date. SDRF takes precedence; text, fractional seconds and timezone suffixes are preserved without parsing, timezone conversion or added time components. This mzML source is currently available only with `qpxc convert sdrf --mzml-dir`.

### Description {#sdrf-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_sdrf_cmd

print(generate_description(convert_sdrf_cmd))
```

### Parameters {#sdrf-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_sdrf_cmd

print(generate_params_table(convert_sdrf_cmd))
```

### Usage Examples {#sdrf-examples}

#### Basic Example {#sdrf-example-basic}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_sdrf_cmd

print(generate_example(convert_sdrf_cmd, "Convert SDRF metadata with default settings:"))
```

### Output Files {#sdrf-output}

- **Sample**: `{output-prefix}.sample.parquet`
- **Run**: `{output-prefix}.run.parquet`
- **Format**: Parquet files containing sample and run metadata
- **Schema**: Conforms to QPX sample and run specifications

### Best Practices {#sdrf-best-practices}

- Ensure SDRF file follows the PRIDE SDRF specifications
- Use verbose mode to diagnose parsing issues
- The converter automatically maps SDRF characteristics to QPX ontology terms

---

## quantms-msstats

Convert a QuantMS-generated `*_msstats_in.csv` table and its SDRF metadata to
QPX. The SDRF is required and is authoritative for run, sample, and label
mapping.

### Description {#quantms-msstats-description}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_quantms_msstats_cmd

print(generate_description(convert_quantms_msstats_cmd))
```

### Parameters {#quantms-msstats-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_quantms_msstats_cmd

print(generate_params_table(convert_quantms_msstats_cmd))
```

### Usage Example {#quantms-msstats-example}

```bash
qpxc convert quantms-msstats \
    --msstats-file PXD007683.sdrf_openms_design_msstats_in.csv \
    --sdrf-file PXD007683.sdrf.tsv \
    --output-folder ./qpx_output \
    --project-accession PXD007683
```

### Output and validation {#quantms-msstats-output}

- Produces `feature`, `sample`, `run`, `dataset`, `ontology`, and `provenance` Parquet files.
- Does not produce `psm.parquet` because MSstats does not contain complete spectrum-identification evidence.
- Does not produce `pg.parquet`; protein aggregation remains a downstream analysis step.
- Supports QuantMS `ProteinName`, `PeptideSequence`, `Charge`/`PrecursorCharge`, `Intensity`, `Run`/`Reference`, optional `RetentionTime`, and optional `Channel` columns.
- Takes the run of a row from the data file its `Reference` or `Run` names, else from the one run with that `comment[file uri]`, `comment[associated file uri]` or `assay name` in the SDRF. A name several runs have stands for none of them, nor does a bare name that is the file name of one run and the assay name of another, such as `13` for `13.mzXML` and assay `13`. A name is looked up as it stands, and if the SDRF does not have it, without its extension and what follows that (`run.mzML_controllerType=0 … scan=7`); it is then the name of a file, so `14.mzXML` is not assay `14`. Beside a `Reference`, a numeric `Run` (`7`, `1_1_1`) is MSstats' own numbering and is not looked up. A placeholder such as `N/A` or `not available` names nothing, so beside one a numeric `Run` is looked up as a name. A row without a run, or whose `Run` and `Reference` name two, stops the conversion.
- Collapses TMT/iTRAQ channel rows into one Feature while retaining RT and scan location when present.
- Writes the `Intensity` 0 that quantms gives a channel without a quantity as null.
- Rejects conflicting intensity values for the same Feature and channel instead of selecting or summing them.
- Ignores MSstats `IsotopeLabelType`. A labelled table needs a `Channel` column holding the SDRF labels: `H` in MSstats means a reference standard, not a heavy channel of the experiment, so it cannot be aliased to a label.

---

## openms-consensus

### Description {#openms-consensus-description}

Convert an OpenMS `.consensusXML` (optionally with an SDRF) directly to QPX. This is the
**interim quantms production path** while OpenMS `-out_qpx` is not yet emitting
QPX format 1.1. The consensusXML carries per-run peptide-feature intensities,
PSMs, and the protein-inference graph; the SDRF supplies sample/label/fraction
metadata and the `grouped_runs` quantification units.

Several consensusXML files (for example one per sample group, as nf-core/mhcquant
writes them) can be converted into one dataset by giving `--consensusxml` a
comma-separated list.
Each file is read with its own column-to-run mapping and identification
metadata; feature, PSM and pg rows go into the same views, pg spans all inputs,
and provenance lists every input file. A feature takes its protein group from its
own file's inference, and its `is_group_unique`, `pg_global_qvalue` and `gg_names`
from all inputs, as pg does. No run may appear in more than one input.

Runs are taken from the consensusXML column headers. A single-run map promoted
by FileConverter has no column filename; when the identifications record
exactly one primary MS run, that run's name is used. When the same group-merged
identifications were copied into every run's map (FeatureFinderIdentification
given a merged idXML, then linked), each copy is attributed to the run its
spectrum came from (`id_merge_index` into its own ProteinIdentification's
`spectra_data`), so every spectrum yields one PSM. Consensus features that are
identical in every feature identity column (two isobaric targets linked to the
same peak) yield one feature row, from the higher-quality consensus feature.

If PSM output is requested but no exportable PSM records remain (for example,
the identifications lack spectrum references), the converter logs a warning and
does not create `psm.parquet` or register it in the returned outputs or provenance.
Other requested views are still exported. A PSM-only request with no exportable
records completes with a warning and no output files.

Protein properties are taken from the group's existing `anchor_protein`:
`ProteinHit.coverage` populates `pg.sequence_coverage` (percent), and
`Posterior Probability_score` is retained in `pg.additional_scores` as
`posterior_probability` with `higher_better: true`. These describe the
representative protein, not an aggregate probability or coverage of the group.
Missing or unknown values remain null. If repeated records for that accession
contain conflicting values, the conflicting field remains null; values from
other group members are not substituted. Both consensusXML readers use this
mapping.

`pg.molecular_weight` is the theoretical average molecular weight of that same
anchor's complete, unmodified `ProteinHit.sequence`, in **kDa**. It remains null
when the sequence is absent, contains ambiguous residues such as B/Z/X or
modification notation, or conflicts across records for the anchor. U/O and the
isobaric I/L code J are supported. Other group members and identified peptides
are not used to reconstruct the sequence; this path does not load a FASTA.

`feature.pg_positions` retains the assigned peptide's known positions within
the resolved protein group. OpenMS's zero-based inclusive coordinates are
converted to QPX's one-based inclusive coordinates. Repeated evidence is
deduplicated, while distinct positions for the same protein are preserved.
Unknown positions and proteins without direct peptide evidence are omitted.
Positions come from the run's own identifications when available; otherwise
matching identifications on the consensus feature can supply sequence positions.
`feature.id_run_file_name` is populated only when the run has a resolved direct
identification of the exported peptide with a spectrum reference. Transferred
features without their own identification, unresolved source runs and conflicting
peptide assignments keep this field null.

!!! warning "Protein intensity is OpenMS' abundance or an unnormalized rollup"
    ProteomicsLFQ, IsobaricWorkflow and MS1LabeledWorkflow record their protein
    abundance in the consensusXML header (`fraction_group_level_abundance`), and
    `intensity` is that value (`quantification_method` = `openms_protein_abundance`);
    a zero is "not quantified" and becomes null. Files without one (quantms runs
    ProteinQuantifier separately) get a stopgap instead: the **unnormalized sum of
    the peptides that map only to proteins of the group** for that channel (the
    quantms `unique_peptides` policy, no normalization), marked
    `unnormalized_unique_peptide_sum`. It is not the count of peptides specific to
    the group: a peptide whose proteins two groups both hold is summed in both. Where
    OpenMS' abundance is present, the sum stays in `additional_intensities` under
    that name. The sum does not reproduce OpenMS' aggregation, which depends on its
    own settings.

!!! note "Quantification units"
    `grouped_runs` comes from the SDRF, else from the `fraction_group` of the map
    list. Without either, each run is its own unit, with a warning: fractions of one
    sample then stay separate, which an SDRF fixes.

!!! note "MS1 labels (SILAC, dimethyl, mTRAQ)"
    One feature row per multiplet per run, one `intensities` entry per channel. A
    two-plex calls its non-light channel `SILAC heavy` and a three-plex is
    light/medium/heavy, as the native OpenMS writer does; labels that cannot be
    resolved stop the conversion. The feature peptidoform is the lightest partner's:
    unlabelled for SILAC, with the lightest label for dimethyl and mTRAQ, restored
    from `MS1Label:labeled_sequence` and that channel's `channel_description`.
    `observed_mz` and `rt` are the lightest measured partner's; when that is not the
    run's lightest channel, `mass_error_ppm` is null. A PSM is the partner the
    spectrum was matched with (`MS1Label:labeled_sequence`), with `psm.label`, and
    the label state is kept in `cv_params`. Ratios go to the numerator label as
    `ratio_h_l` and `ratio_h_l_normalized` (feature: `MS1Label:evidence_ratio`; pg:
    `fraction_group_level_ratio`), relative to the run's or fraction group's lowest
    channel.

### Parameters {#openms-consensus-parameters}

```python exec="1" html="1" session="doc_utils"
from qpx.cli.convert import convert_openms_consensus_cmd

print(generate_params_table(convert_openms_consensus_cmd))
```

### Usage Examples {#openms-consensus-examples}

```bash
qpxc convert openms-consensus \
  --consensusxml results.consensusXML \
  --sdrf-file experiment.sdrf.tsv \
  --output-folder ./qpx_output \
  --output-prefix PXD001819
```

Several consensusXML files into one dataset:

```bash
qpxc convert openms-consensus \
  --consensusxml PBMC007_1_resolved.consensusXML,PBMC009_1_resolved.consensusXML \
  --sdrf-file PXD011628.sdrf.tsv \
  --view feature --view psm --view run --view sample \
  --output-folder ./qpx_output \
  --output-prefix PXD011628
```

Record the workflow, its parameters and PRIDE metadata:

```bash
qpxc convert openms-consensus \
  --consensusxml results.consensusXML \
  --sdrf-file experiment.sdrf.tsv \
  --output-folder ./qpx_output \
  --output-prefix PXD001819 \
  --project-accession PXD001819 \
  --software-name nf-core/mhcquant \
  --software-version 3.1.0 \
  --software-config params.json \
  --enrich-pride
```

### Output Files {#openms-consensus-output}

- `<prefix>.feature.parquet` — one row per `(peptidoform, charge, run, rt)` with per-run/channel intensities.
- `<prefix>.psm.parquet` — one row per spectrum match (scan, PEP, q-value, decoy).
- `<prefix>.pg.parquet` — protein groups (`pg_accessions`, `grouped_runs`, peptide/feature counts, `global_qvalue`, decoy, genes); one row per channel with a populated `label` and an `intensity` = OpenMS' protein abundance where the file records abundances for the quantification unit, null for a group it records none for (whose peptide sum is then the `unnormalized_unique_peptide_sum` additional intensity); else the unnormalized sum of the peptides that map only to the group's proteins, null where there is none. A `quantification_method` cv_param names which.
- `<prefix>.run.parquet`, `<prefix>.sample.parquet` — from the SDRF (when provided).
- `<prefix>.h5mu` — the dataset's MuData view, written by default; disable with `--no-mudata`. Best-effort: a view that cannot be built is reported and the conversion still succeeds, because the Parquet views are the dataset's source of truth. A build that runs out of memory stops the command instead, as the rest of the conversion would under `--max-memory`.

---

## Related Commands

- [Transform Commands](transform.md) - Further process converted data
- [Visualization Commands](visualize.md) - Create plots from converted data
- [Statistics Commands](stats.md) - Generate statistics from converted data
