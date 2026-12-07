"""The field tables of the spec pages agree with the YAML schemas."""

import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
SCHEMAS = ROOT / "qpx" / "core" / "data" / "schemas"
SPEC = ROOT / "docs" / "spec"
VIEWS = [
    "feature",
    "psm",
    "pg",
    "dataset",
    "run",
    "sample",
    "mz",
    "pepmap",
    "site",
    "proteoform",
    "provenance",
    "protein",
    "fragment",
    "xic",
    "prsm",
    "proteoform_composition",
]
# Spec pages named apart from their view.
PAGES = {"proteoform_composition": "proteoform-composition"}
TYPES = yaml.safe_load((SCHEMAS / "types.yaml").read_text(encoding="utf-8"))
TYPES = TYPES.get("types", TYPES)
SPELLINGS = {"float": "float32", "int": "int32", "boolean": "bool"}
_CELL_SEPARATOR = re.compile(r"(?<!\\)\|")


def _schema_fields(view):
    return yaml.safe_load((SCHEMAS / f"{view}.yaml").read_text(encoding="utf-8"))["fields"]


def _documented_fields(view, column="type"):
    """Field name -> *column* cell of every table with a Field and a *column* column."""
    fields = {}
    header = None
    for line in (SPEC / f"{PAGES.get(view, view)}.md").read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            header = None
            continue
        cells = [cell.strip() for cell in _CELL_SEPARATOR.split(line)[1:-1]]
        if cells[0].lower() == "field":
            header = [cell.lower() for cell in cells]
        elif header and column in header and len(cells) == len(header):
            for name in re.findall(r"`([a-z_0-9]+)`", cells[0]):
                fields[name] = cells[header.index(column)]
    return fields


def _struct_members():
    members = set()
    for definition in TYPES.values():
        if isinstance(definition, dict):
            members.update(definition.get("fields", definition))
    return members


def _normal(type_text):
    text = type_text.replace("`", "").replace("\\", "").replace("&lt;", "<").replace("&gt;", ">").lower()
    text = re.sub(r",\s*null$", "", text).replace(" ", "")
    text = re.sub(r"(?:array|list)\[(.*)\]$", r"list<\1>", text)
    head = re.fullmatch(r"list<(\w+)>", text)
    if head:
        return f"list<{SPELLINGS.get(head.group(1), head.group(1))}>"
    return SPELLINGS.get(text, text)


@pytest.mark.parametrize("view", VIEWS)
def test_every_schema_field_is_documented(view):
    assert sorted(set(_schema_fields(view)) - set(_documented_fields(view))) == []


@pytest.mark.parametrize("view", VIEWS)
def test_every_documented_field_exists(view):
    extra = set(_documented_fields(view)) - set(_schema_fields(view)) - _struct_members()
    assert sorted(extra) == []


@pytest.mark.parametrize("view", VIEWS)
def test_documented_types_match_the_schema(view):
    schema = _schema_fields(view)
    wrong = []
    for name, type_text in _documented_fields(view).items():
        if name not in schema:
            continue
        expected = str(schema[name]["type"]).replace(" ", "")
        if expected.removeprefix("list<").removesuffix(">") in TYPES or expected in TYPES:
            # A nested type: the page may say list<struct> or name the struct, never a scalar list
            if not re.search(r"struct|" + re.escape(expected.removeprefix("list<").removesuffix(">")), type_text.lower()):
                wrong.append((name, type_text, expected))
        elif not re.search(r"[,/]", type_text.replace(", null", "")) and _normal(type_text) != expected:
            wrong.append((name, type_text, expected))
    assert wrong == []


@pytest.mark.parametrize("view", VIEWS)
def test_documented_required_marks_match_the_schema(view):
    """The Required column says yes, no or optional as data-model.md defines them from the YAML flags."""
    schema = _schema_fields(view)
    wrong = []
    for name, cell in _documented_fields(view, "required").items():
        if name not in schema:
            continue
        field = schema[name]
        expected = "yes" if field.get("required") else "optional" if field.get("optional") else "no"
        if cell.strip("`* ").lower() != expected:
            wrong.append((name, cell, expected))
    assert wrong == []


@pytest.mark.parametrize("view", VIEWS)
def test_only_nullable_fields_are_documented_as_null(view):
    schema = _schema_fields(view)
    wrong = [
        name
        for name, type_text in _documented_fields(view).items()
        if name in schema and "null" in type_text.lower() and schema[name].get("nullable") is False
    ]
    assert wrong == []
