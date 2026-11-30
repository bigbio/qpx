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

from qpx.core.files import MZML_EXTENSIONS, resolve_mzml_path
from qpx.transforms.spectra_mapping import _MzMLCache

logger = logging.getLogger(__name__)

# A Windows drive in a file URI (``file:///C:/data/run.mzML``) follows a leading slash.
_WINDOWS_DRIVE = re.compile(r"^/[A-Za-z]:")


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

    A run is resolved from its name: an explicit ``locations`` entry wins, then
    ``{directory}/{name}{ext}`` with the common mzML extensions (and the name
    with and without TopPIC's ``_ms2`` suffix), then the only mzML of the
    directory when it holds one.
    """

    def __init__(self, directory: str | Path | None = None, locations: dict[str, str] | None = None):
        self._directory = Path(directory) if directory is not None else None
        self._locations = {run: path for run, path in (locations or {}).items() if path}
        self._cache = _MzMLCache()
        self._resolved: dict[str, str | None] = {}
        self._single: str | None = None
        if self._directory is not None and self._directory.is_dir():
            files = [
                path
                for path in sorted(self._directory.iterdir())
                if path.is_file() and path.name.endswith(tuple(MZML_EXTENSIONS))
            ]
            if len(files) == 1:
                self._single = str(files[0])
        self.attached = 0

    def _path(self, run_file_name: str) -> str | None:
        """The mzML path of *run_file_name*, or None when the run has none."""
        if run_file_name in self._resolved:
            return self._resolved[run_file_name]
        location = self._locations.get(run_file_name)
        local = _local_path(location) if location else None
        path = str(local) if local is not None else None
        if path is None and self._directory is not None:
            stem = Path(run_file_name).stem
            for name in (run_file_name, stem, stem.removesuffix("_ms2")):
                found = resolve_mzml_path(self._directory, name)
                if found is not None:
                    path = str(found)
                    break
        if path is None:
            path = self._single
        self._resolved[run_file_name] = path
        return path

    def arrays(self, run_file_name: str, scan: int) -> tuple[list[float] | None, list[float] | None]:
        """``(mz_array, intensity_array)`` of one scan, or ``(None, None)`` when it is not found."""
        path = self._path(run_file_name)
        if path is None:
            return None, None
        count, mz, intensity = self._cache.get_spectrum(path, scan)
        if not count:
            return None, None
        self.attached += 1
        return mz.tolist(), intensity.tolist()

    def clear(self) -> None:
        """Free the loaded experiments."""
        self._cache.clear()
