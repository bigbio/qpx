"""File helpers shared across QPX inputs."""

from __future__ import annotations

import gzip
import hashlib
import os
import re
from contextlib import closing
from functools import partial
from pathlib import Path, PurePosixPath

import yaml
from defusedxml.ElementTree import iterparse

from qpx.core.lazy_pandas import pd

try:
    # libyaml's parser, which PyYAML is usually built with, reads QPX's schemas ten times faster.
    from yaml import CSafeLoader as SafeLoader
except ImportError:
    from yaml import SafeLoader

# Bruker ``.d`` directories are usually shipped archived (``run.d.zip``,
# ``run.d.tar``, ``run.d.tar.gz``); DIA-NN reports the bare stem, so the archive
# suffix must be stripped together with ``.d``.
RUN_FILE_EXTENSION = r"\.(?:mzml(?:\.gz)?|mzxml|raw|d(?:\.(?:zip|tar(?:\.gz)?|tgz))?|wiff2?|htrms|mgf(?:\.gz)?|dia)"
RUN_FILE_SUFFIX_PATTERN = rf"(?i){RUN_FILE_EXTENSION}$"
_RUN_FILE_SUFFIX = re.compile(RUN_FILE_SUFFIX_PATTERN)

# Common mzML file extensions to try
MZML_EXTENSIONS = [".mzML", ".mzml", ".MZML", ".mzML.gz", ".mzml.gz", ".MZML.gz"]


def resolve_mzml_path(mzml_dir: str | Path, run_file_name: str) -> Path | None:
    """Find a run's mzML, trying common extensions and then the name as-is."""
    mzml_dir = Path(mzml_dir)
    for ext in MZML_EXTENSIONS:
        candidate = mzml_dir / f"{run_file_name}{ext}"
        if candidate.exists():
            return candidate

    # Also try the name as-is (might already have extension)
    candidate = mzml_dir / run_file_name
    if candidate.exists():
        return candidate
    return None


def is_gzip(path: str | Path) -> bool:
    """Recognize gzip by its header bytes."""
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def load_yaml(stream):
    """The YAML document of *stream*, a string or a text file, read with the safe loader."""
    return yaml.load(stream, Loader=SafeLoader)


def decompressed_sizes(path: str | Path, mark: bytes = b"") -> tuple[int, int]:
    """The bytes of *path*, decompressed when gzipped, before the first *mark* (all of them without one) and in all."""
    if not mark and not is_gzip(path):
        size = Path(path).stat().st_size
        return size, size
    header = None if mark else 0
    size = 0
    tail = b""
    with gzip.open(path, "rb") if is_gzip(path) else open(path, "rb") as stream:
        while chunk := stream.read(16 * 1024**2):
            if header is None:
                found = (tail + chunk).find(mark)
                if found >= 0:
                    header = size - len(tail) + found
                tail = chunk[-len(mark) + 1 :]
            size += len(chunk)
    return size if header is None else header, size


def open_decompressed(path: str | Path):
    """The file at *path* opened to read its bytes, decompressed when gzipped."""
    return gzip.open(path, "rb") if is_gzip(path) else open(path, "rb")


def text_sizes(path: str | Path) -> tuple[int, int]:
    """The bytes of the text file at *path*, decompressed when gzipped, and its lines below the header line."""
    size = lines = 0
    last = b"\n"
    with open_decompressed(path) as handle:
        for chunk in iter(partial(handle.read, 1 << 20), b""):
            size += len(chunk)
            lines += chunk.count(b"\n")
            last = chunk[-1:]
    # A last line without a newline is a line too.
    return size, max(lines + (last != b"\n") - 1, 0)


def iterparse_xml(path: str | Path, events: tuple[str, ...]):
    """Safely stream XML, decompressing gzip transparently."""
    with gzip.open(path, "rb") if is_gzip(path) else open(path, "rb") as source:
        yield from iterparse(source, events=events)


def mzml_acquisition_start(path: str | Path) -> str | None:
    """Read the first run's startTimeStamp verbatim, stopping at its opening tag."""
    with closing(iterparse_xml(path, events=("start",))) as elements:
        for _, element in elements:
            if element.tag.rsplit("}", 1)[-1] == "run":
                return element.get("startTimeStamp")
    return None


def file_basename(value: str) -> str:
    """The last part of a path, of Windows too."""
    return PurePosixPath(str(value).strip().replace("\\", "/")).name


def run_file_stem(value: str) -> str:
    """Return a run basename without its acquisition-file suffix."""
    return _RUN_FILE_SUFFIX.sub("", file_basename(value))


def data_files(folder: str | Path, suffix: str) -> list[Path]:
    """The files of a dataset that end in *suffix*, in order: those of its partitioned views too, but none in a hidden
    folder, which holds what a command has not finished writing."""
    found = []
    for directory, folders, names in os.walk(folder):
        folders[:] = [name for name in folders if not name.startswith(".")]
        found += [Path(directory, name) for name in names if name.endswith(suffix)]
    return sorted(found)


def sha256_file(path: str | Path) -> str:
    """SHA-256 hex digest of a file, read in chunks.

    Never ``read_bytes()`` here: Parquet views routinely run to gigabytes
    (PXD017199's feature table is 1.66 GB), so slurping one to hash it
    allocates the whole file.
    """
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_sdrf(sdrf_file) -> pd.DataFrame:
    """An SDRF as strings, with lower-case column names and the old ``comment[datafile]`` read as ``comment[data file]``."""
    sdrf_table = pd.read_csv(sdrf_file, sep="\t", header=0, dtype=str, keep_default_na=False, na_values=[""])
    sdrf_table.columns = sdrf_table.columns.str.strip().str.lower()
    # An SDRF may keep the old column beside the current one.
    if "comment[data file]" in sdrf_table.columns:
        return sdrf_table
    return sdrf_table.rename(columns={"comment[datafile]": "comment[data file]"})
