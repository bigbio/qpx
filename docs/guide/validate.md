# Validate Command

Validate QPX datasets and individual structures against their canonical schemas.

```python exec="1" session="validate_utils" result="ansi"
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
    elif isinstance(param_type, click.Choice):
        return "CHOICE"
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
            description = param.help or ""
            default_from_help = None
            if "(default:" in description.lower():
                import re

                match = re.search(r"\(default:\s*([^)]+)\)", description, re.IGNORECASE)
                if match:
                    default_from_help = match.group(1).strip()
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

The `validate` command checks QPX datasets and individual Parquet files against their canonical schemas: the columns, values and footer of each structure, and the references between structures.

## Parameters {#validate-parameters}

```python exec="1" html="1" session="validate_utils"
from qpx.cli.validate import validate_cmd

print(generate_params_table(validate_cmd))
```

## Description {#validate-description}

```python exec="1" html="1" session="validate_utils"
from qpx.cli.validate import validate_cmd

print(generate_description(validate_cmd))
```

## Usage Examples {#validate-examples}

```python exec="1" html="1" session="validate_utils"
from qpx.cli.validate import validate_cmd

print(generate_example(validate_cmd, "Validate QPX datasets and files:"))
```

## Validation Checks

Each check reports an error, a warning, or a *strict* issue: a warning from
`Dataset.validate()` and an error from `Dataset.validate(strict=True)` and from
`qpxc validate`, which always validates strictly.

The validator performs the following checks on each structure:

| Check | Severity | Description |
| --- | --- | --- |
| **Readable** | error | The structure's files can be read; a file in an incompatible older layout, such as a QPX 1.0 `pg.parquet`, fails validation with the reason instead of being left out |
| **Column presence** | error | All required columns defined in the canonical schema must exist |
| **Type matching** | error | Column Arrow types must match the schema definition |
| **Null values** | strict | Non-nullable columns, and the non-nullable fields of their structs (such as `cv_params[].cv_value`), contain no nulls |
| **Primary key uniqueness** | strict | Primary key columns must have unique values |
| **Identity composites** | strict | Rows with equal identity composite values carry the same id |
| **Value ranges** | strict | Values lie in the range their schema declares (q-values and PEP in [0, 1], sequence coverage in [0, 100], primary intensities at least 0) and are not NaN or infinite |
| **Single row** | error | `dataset.parquet` has exactly one row |
| **Footer** | error, strict | `qpx_version` has the reader's major version, `file_type` names the view, and `identity_composite` and `primary_key` name fields of the view (errors); a missing key is a strict issue, and a newer minor version a warning |
| **Score names** | warning | `additional_scores` names are `snake_case` |
| **PG quantity** | warning | When a pg view has labelled rows, at least one has a positive `intensity`; otherwise the source carried no protein quantity |
| **Top-down shape** | strict | The protein span matches the sequence, the termini flag agrees with the endpoints, `modifications[].positions` has no entries, and mass shift ranges stay within the proteoform. A [PrSM](../spec/prsm.md) with undetermined termini has a null `proteoform_composition_id` |

When a dataset holds several views, it also checks the references between them:

| Check | Severity | Description |
| --- | --- | --- |
| **Run references** | error | When the run view is present, the run names in feature, psm, prsm, mz, fragment, xic, pg, [proteoform composition](../spec/proteoform-composition.md), site and proteoform resolve to `run.parquet` |
| **Label → sample** | error | Each `(run, label)` of `feature.intensities` and each `(grouped_runs, label)` of pg resolves to exactly one `run.samples` entry, including for single-sample runs. A feature row lists each label once |
| **PSM label** | strict | `psm.label` is one of the `identified_labels` of the feature it links to |
| **Fraction order** | warning | The multi-run `pg.grouped_runs` list of a row with a label is stored in ascending `run.fraction` order (when every member has a numeric fraction). An identification-only row, without a label, names the runs its group was found in and is not checked |
| **ID references** | strict | `psm.feature_id`, `feature.psm_ids`, `feature.pg_ids` and the site/proteoform `pg_id`/`best_psm_id` links name existing rows |
| **PrSM composition link** | strict | When both top-down views are present, a populated `prsm.proteoform_composition_id` resolves to a composition whose `grouped_runs` contains the PrSM's run and whose `label` matches |

A cross-view check whose query fails is reported as skipped, with the reason (I/O error, out of memory or possible schema drift), as a strict issue.

### Semantic checks

`--semantic` (`validate(semantic=True)` in Python) also checks what the PSM and feature values mean. It parses each distinct peptidoform, so it takes longer on large views:

| Check | Severity | Description |
| --- | --- | --- |
| **Peptidoform syntax** | strict | The peptidoform is [canonical ProForma](../spec/peptidoform.md#canonical-form) |
| **Peptidoform sequence** | strict | The peptidoform without its modifications is `sequence` |
| **Modification accessions** | strict | Every tag is a known `UNIMOD:n` accession, a signed mass shift or a name (other accession namespaces are not canonical) |
| **Modification positions** | strict | `modifications` positions lie in the peptide (0 to length + 1) and name its residue |
| **calculated_mz** | strict | Within 20 ppm of the theoretical m/z of the peptidoform at its charge, when every modification has a known mass |
| **Mass error** | warning | `observed_mz` within 50 ppm of `calculated_mz`; not checked for MS1-label multiplets (`identified_labels` set) |

Cross-linked PSMs (`cross_links` set) carry the partner peptide's mass and skip both m/z checks.

### Cross-view checks

When a dataset has a run view, rows are also resolved through it. A row that names no run, or a label that names no single sample, drops out of every per-sample view or is counted twice, so these findings are errors with or without strict validation:

| Check | View | Description |
| --- | --- | --- |
| `dangling_grouped_run` | pg, proteoform_composition, site, proteoform | Every `grouped_runs` element must be a `run.run_file_name` |
| `ambiguous_grouped_run_sample` | pg | Each `label` must match the channel of exactly one sample across the row's grouped runs; reported once per distinct (grouped runs, label) unit |
| `dangling_run_file_name` | feature, psm, prsm, mz, fragment, xic | `run_file_name` must be a `run.run_file_name` (skipped for an mz view without the optional column) |
| `ambiguous_label_sample` | feature | Each `intensities[].label` must match the channel of exactly one sample of the row's run, also when the run has a single sample; reported once for all (run, label) pairs that match none, once for those that match several and once for those whose run lists the sample's channel more than once |
| `duplicate_intensity_label` | feature | A row must not list a label twice in `intensities` |

A cross-view check that cannot run is reported as `*_check_skipped` with the reason (DuckDB out of memory or temp space, an I/O error, a missing or retyped column, or another query error). It is an error under strict validation, which `qpxc validate` always uses, and a warning otherwise.

## Programmatic Validation

You can also validate from Python:

```python
import qpx

with qpx.open_dataset("./PXD014414") as ds:
    results = ds.validate()
    for name, result in results.items():
        print(result.summary)
        for issue in result.issues:
            print(f"  [{issue.severity}] {issue.message}")
```

`validate()` takes:

| Argument | Default | Meaning |
| --- | --- | --- |
| `structures` | all | Structure names to validate; a requested structure the dataset does not have, or could not read, is an error |
| `strict` | `False` | Report the *strict* issues as errors, as `qpxc validate` does |
| `semantic` | `False` | Also run the [semantic checks](#semantic-checks) |

`qpxc validate` has no `--strict` flag: it always validates strictly, so a check that is only a warning from `ds.validate()`, such as a duplicate primary key, fails the command.

## Exit Codes

| Code | Meaning |
| --- | --- |
| `0` | All validated structures are valid |
| `1` | One or more structures have validation errors |
