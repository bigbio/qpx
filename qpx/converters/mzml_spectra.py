"""Attach the mzML peaks of identified spectra to top-down records.

A top-down converter identifies a spectrum by scan and can attach the spectrum
itself (``mz_array`` and ``intensity_array``), as the bottom-up mzIdentML
converter does with ``--include-spectra``. The peaks come from the raw mzML,
matched by native ID scan; an mzML holds no deconvoluted mass or fragment
charge, so only the two arrays are attached.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from urllib.parse import unquote, urlparse

from qpx.core.files import resolve_mzml_path
from qpx.transforms.spectra_mapping import _MzMLCache

logger = logging.getLogger(__name__)

# A Windows drive in a file URI (``file:///C:/data/run.mzML``) follows a leading slash.
_WINDOWS_DRIVE = re.compile(r"^/[A-Za-z]:")


def _names_mzml(location: str) -> bool:
    """Whether a SpectraData location names an mzML file, by its extension."""
    return urlparse(location).path.lower().endswith((".mzml", ".mzml.gz"))


def _local_path(location: str) -> Path | None:
    """The filesystem path of a SpectraData location, or None for a non-file URI or a missing file."""
    if not location:
        return None
    parsed = urlparse(location)
    if parsed.scheme and parsed.scheme != "file":
        return None
    raw = unquote(parsed.path if parsed.scheme else location)
    if _WINDOWS_DRIVE.match(raw):
        raw = raw[1:]
    path = Path(raw)
    return path if path.is_file() else None


class MzmlPeaks:
    """The mzML peaks of identified scans, loaded and cached per run.

    A run is resolved from its name: an explicit ``locations`` entry that names a
    readable mzML wins, then ``{directory}/{name}{ext}`` with the common mzML
    extensions, then ``{directory}/{name}`` (each with the name with and without
    TopPIC's ``_ms2`` suffix). A location that names another format, such as an
    MGF, is not read as mzML.
    """

    def __init__(self, directory: str | Path | None = None, locations: dict[str, str] | None = None):
        self._directory = Path(directory) if directory is not None else None
        self._locations = {run: path for run, path in (locations or {}).items() if path}
        self._cache = _MzMLCache()
        self._resolved: dict[str, str | None] = {}
        self.attached = 0

    def _path(self, run_file_name: str) -> str | None:
        """The mzML path of *run_file_name*, or None when the run has none."""
        if run_file_name in self._resolved:
            return self._resolved[run_file_name]
        location = self._locations.get(run_file_name)
        local = _local_path(location) if location and _names_mzml(location) else None
        path = str(local) if local is not None else None
        if path is None and self._directory is not None:
            stem = Path(run_file_name).stem
            for name in (run_file_name, stem, stem.removesuffix("_ms2")):
                found = resolve_mzml_path(self._directory, name)
                if found is not None:
                    path = str(found)
                    break
        self._resolved[run_file_name] = path
        return path

    def arrays(
        self, run_file_name: str, scan: int | tuple[int, ...], scheme: str | None = None
    ) -> tuple[list[float] | None, list[float] | None]:
        """``(mz_array, intensity_array)`` of one spectrum, or ``(None, None)`` when it is not found.

        *scheme* is the native-ID scheme of the identification: ``index`` values are
        a 0-based position in the file, not an acquisition scan number, so they are
        looked up by position (``scan_format=index``), as the bottom-up converter does.
        A tuple *scan* holds every component of a multi-part native ID (``scan_format=nativeId``)
        and matches only the spectrum with that complete native ID. An ``index`` of a run
        whose location names another format (an MGF) is a position in that file, so it is
        not looked up in the mzML.
        """
        location = self._locations.get(run_file_name)
        if scheme == "index" and location and not _names_mzml(location):
            return None, None
        path = self._path(run_file_name)
        if path is None:
            return None, None
        if scheme == "index":
            count, mz, intensity = self._cache.get_spectrum_at(path, scan)
        else:
            count, mz, intensity = self._cache.get_spectrum(path, scan)
        if not count:
            return None, None
        self.attached += 1
        return mz.tolist(), intensity.tolist()

    def clear(self) -> None:
        """Free the loaded experiments."""
        self._cache.clear()
