"""Shared helpers for QPX dataset transforms."""

from collections.abc import Iterable
from pathlib import Path

from qpx.dataset import Dataset


def discover_qpx_file_prefix(dataset_path: Path) -> str:
    """Return the single file prefix shared by QPX Parquet views in a directory."""
    suffixes = [Dataset.structure_for(name)[1] for name in Dataset.structure_names()]
    prefixes = {path.name[: -len(suffix)] for suffix in suffixes for path in dataset_path.glob(f"*{suffix}") if path.is_file()}
    if not prefixes:
        raise ValueError(f"No QPX Parquet files found in {dataset_path}")
    if len(prefixes) > 1:
        raise ValueError(f"Multiple QPX file prefixes found in {dataset_path}: {', '.join(sorted(prefixes))}")
    return prefixes.pop()


def count_staged_structures(dataset_path: Path, staging: Path, staged_files: Iterable[str]) -> int:
    """Count final Parquet/H5AD files without counting their temporary replacements."""
    existing = {
        path.relative_to(dataset_path).as_posix()
        for pattern in ("*.parquet", "*.h5ad")
        for path in dataset_path.rglob(pattern)
        if staging not in path.parents
    }
    return len(existing | set(staged_files))
