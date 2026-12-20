"""
The SDRF classes are used to parse and handle SDRF file format within the QPX package. The SDRF file format is
used to describe the experimental design of a proteomics experiment. The SDRF file format is described in the docs
folder of this repository.
This module contains the following classes:
    * SDRFHandler - class to handle SDRF files
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Callable, Optional, Union

from qpx.core.files import run_file_stem
from qpx.core.lazy_pandas import pd

logger = logging.getLogger(__name__)

_UNIMOD_ACCESSION = re.compile(r"(?i)UNIMOD:(\d+)")


def read_sdrf(sdrf_file) -> pd.DataFrame:
    """An SDRF as strings, with lower-case column names and the old ``comment[datafile]`` read as ``comment[data file]``."""
    sdrf_table = pd.read_csv(sdrf_file, sep="\t", header=0, dtype=str, keep_default_na=False, na_values=[""])
    sdrf_table.columns = sdrf_table.columns.str.lower()
    return sdrf_table.rename(columns={"comment[datafile]": "comment[data file]"})


def validate_sdrf_data_files(sdrf_table: pd.DataFrame) -> None:
    """Require a non-empty ``comment[data file]`` value in every SDRF row."""
    require_sdrf_values(sdrf_table, "comment[data file]")


def require_sdrf_values(sdrf_table: pd.DataFrame, column: str) -> None:
    """Require *column* with a non-empty value in every SDRF row."""
    if column not in sdrf_table.columns:
        raise ValueError(f"SDRF is missing required column '{column}'")

    values = sdrf_table[column]
    invalid = values.isna() | values.astype("string").str.strip().eq("").fillna(True)
    if invalid.any():
        rows = [str(position + 2) for position, is_invalid in enumerate(invalid) if is_invalid]
        raise ValueError(f"SDRF column '{column}' contains missing or blank value(s) at input row(s): {', '.join(rows)}")


def get_unique_from_column_substr(sdrf_table: pd.DataFrame, substr: str) -> list:
    """
    Get in a pandas dataframe the columns that contain a given substring
    :param sdrf_table: pandas dataframe
    :param substr: substring
    """
    selected_columns = [column for column in sdrf_table.columns if substr in column]

    if len(selected_columns) == 0:
        return []

    # Extract unique values from selected columns
    unique_values = sdrf_table[selected_columns].values.flatten()
    return pd.unique(unique_values).tolist()


def get_name_from_complex_sdrf_value(sdrf_value: str) -> str:
    """
    Get the name from a complex SDRF value
    :param sdrf_value: SDRF value
    :return: name
    """
    if "NT=" in sdrf_value:
        match = re.search(r"NT=(.+?)(;|$)", sdrf_value)
        return match.group(1) if match else sdrf_value
    else:
        return sdrf_value


def parse_sdrf_kv(sdrf_value: str) -> dict[str, str]:
    """Split a complex SDRF value such as ``NT=Oxidation;AC=UNIMOD:35`` into stripped key/value pairs."""
    pairs = {}
    for part in str(sdrf_value).split(";"):
        if "=" in part:
            key, value = part.split("=", 1)
            pairs[key.strip()] = value.strip()
    return pairs


def parse_modification_parameters(sdrf_table: pd.DataFrame) -> list[dict] | None:
    """The distinct ``comment[modification parameters]`` of the given SDRF rows, e.g. those of one run.

    Each value holds one modification as ``NT=...;AC=...;MT=...;TA=...;PP=...``.
    Returns one ``{accession, name, fixed, position, target_amino_acid,
    mass_delta}`` dict per distinct modification, or ``None`` when there are none.
    """
    results: dict[tuple, dict] = {}
    for col in sdrf_table.columns:
        if not col.startswith("comment[modification parameter"):
            continue
        for raw in sdrf_table[col].dropna().unique():
            mod = _modification_parameter(raw)
            if mod:
                results.setdefault((mod["accession"], mod["name"], mod["position"], mod["target_amino_acid"]), mod)
    return list(results.values()) or None


def _modification_parameter(raw: str) -> dict | None:
    """One ``comment[modification parameters]`` value as a dict, or ``None`` without ``AC``/``NT``."""
    kv = parse_sdrf_kv(raw)
    accession = kv.get("AC", "")
    name = kv.get("NT", "")
    if not accession and not name:
        return None
    return {
        "accession": accession,
        "name": name,
        "fixed": kv.get("MT", "").lower() in ("fixed", "fix"),
        "position": kv.get("PP", None),
        "target_amino_acid": kv.get("TA", None),
        "mass_delta": _modification_mass(kv),
    }


def _modification_mass(kv: dict) -> float | None:
    """The mass delta an SDRF modification declares (``MM=``), else that of its Unimod accession."""
    declared = kv.get("MM")
    if declared:
        return float(declared)
    match = _UNIMOD_ACCESSION.fullmatch(kv.get("AC", ""))
    if match is None:
        return None
    from qpx.converters.ptm import unimod_mass

    return unimod_mass(int(match.group(1)))


def get_complex_value_sdrf_column(sdrf_table: pd.DataFrame, column: str) -> list:
    """
    Get the complex values from a SDRF column
    :param sdrf_table: pandas dataframe
    :param column: column name
    """
    values = get_unique_from_column_substr(sdrf_table, column)
    # Blank cells are read as NaN and carry no value.
    return [get_name_from_complex_sdrf_value(value) for value in values if pd.notna(value)]


class SDRFHandler:
    ENZYME_COLUMN = "comment[cleavage agent details]"
    LABELING = "comment[label]"

    def __init__(self, sdrf_file: Union[Path, str]):
        self.sdrf_file = sdrf_file
        self.sdrf_table = None
        self._load_sdrf_info(sdrf_file)

    def _load_sdrf_info(self, sdrf_file: Union[Path, str]):
        """
        Load the SDRF information from a file
        :param sdrf_file: SDRF file
        """
        try:
            self.sdrf_table = read_sdrf(sdrf_file)
        except FileNotFoundError:
            raise FileNotFoundError("The SDRF file provided not found: " + str(sdrf_file))

    def get_enzymes(self):
        return get_complex_value_sdrf_column(self.sdrf_table, self.ENZYME_COLUMN)

    def get_modification_parameters(self) -> list[dict] | None:
        """The SDRF's search modifications; see :func:`parse_modification_parameters`."""
        return parse_modification_parameters(self.sdrf_table)

    def get_experiment_type_from_sdrf(self):
        """
        Using the SDRF file label column, we will try to extract the experiment type of an SDRF.
        Returns ``LFQ``, ``SILAC``, or ``TMT<n>`` / ``ITRAQ<n>`` with the channel count of the plex.
        """
        labeling_values = self._label_values()
        if any("LABEL FREE" in i.upper() for i in labeling_values):
            return "LFQ"

        from qpx.converters.channel_labels import experiment_type_from_labels, resolve_channel_labels

        labels = set(labeling_values)
        family = experiment_type_from_labels(labels)
        if family == "SILAC":
            return family
        if family in ("TMT", "iTRAQ"):
            # The plex is the smallest one holding every declared label, so partial plexes resolve too.
            plex = resolve_channel_labels(family, labels)
            if not plex:
                raise ValueError(f"The SDRF {family} labels {sorted(labels)} match no {family} plex")
            return f"{family.upper()}{len(plex)}"
        raise ValueError("The SDRF file provided does not contain any supported comment[label] value")

    def _label_values(self) -> list:
        """The distinct ``comment[label]`` names; raises when the SDRF has none."""
        if self.LABELING not in self.sdrf_table.columns:
            raise ValueError("The SDRF file provided does not contain the comment[label] column")
        labeling_values = get_complex_value_sdrf_column(self.sdrf_table, self.LABELING)
        if len(labeling_values) == 0:
            raise ValueError("The SDRF file provided does not contain any comment[label] value")
        return labeling_values

    def get_sample_map_run(self, label_key: Optional[Callable[[str], str]] = None):
        """``{"<run stem>-<label>": source name}``, or ``{run stem: source name}`` for a label-free SDRF.

        ``label_key`` spells the label part of the keys (default: as the SDRF
        writes it), so callers can match them against normalised channel labels.
        """
        validate_sdrf_data_files(self.sdrf_table)
        sdrf = self.sdrf_table[["source name", "comment[data file]", "comment[label]"]].copy()
        sdrf["comment[data file]"] = sdrf["comment[data file]"].map(run_file_stem)
        if self.get_experiment_type_from_sdrf() != "LFQ":
            labels = sdrf["comment[label]"]
            if label_key is not None:
                labels = labels.map(label_key, na_action="ignore")
            sdrf.loc[:, "map_sample"] = sdrf["comment[data file]"] + "-" + labels
        else:
            sdrf.loc[:, "map_sample"] = sdrf["comment[data file]"]
        sdrf.set_index("map_sample", inplace=True)
        sample_map = sdrf.to_dict()["source name"]
        return sample_map
