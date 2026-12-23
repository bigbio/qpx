"""Where a convert command writes its dataset, and what becomes of the one an earlier conversion left there."""

from __future__ import annotations

import contextlib
import logging
from collections.abc import Iterable, Iterator
from pathlib import Path
from tempfile import TemporaryDirectory

import click

from qpx.core.constants import DATASET, ONTOLOGY, PROVENANCE

from .options import _DatasetMetadata
from .postprocess import _given_sdrf, _maybe_compute_integrity

logger = logging.getLogger("qpx.cli.convert")

_SDRF = "sdrf.tsv"
_EXPRESSION = [f"{view}.{suffix}" for view in ("ae", "pe", "de") for suffix in ("h5ad", "zarr")]
# What every conversion writes anew, or leaves out where it has nothing to write.
_ALWAYS_REPLACED = frozenset((*(f"{view}.parquet" for view in (DATASET, ONTOLOGY, PROVENANCE)), "h5mu"))


def _dataset_files(output_folder: Path, prefix: str) -> dict[str, Path]:
    """The files that *output_folder* holds of the dataset *prefix*, by what follows the prefix in their names."""
    from qpx.dataset import Dataset

    names = {*(f"{view}.parquet" for view in Dataset.structure_names()), *_EXPRESSION, *_ALWAYS_REPLACED, _SDRF}
    return {name: path for name in sorted(names) if (path := output_folder / f"{prefix}.{name}").exists()}


def _files_read(views: dict) -> list[Path]:
    """The files that the options of the command name, and those that *views* gives as the input of a view.

    A converter finds the others in a folder, by names that no file of a dataset has, such as ``*.psm`` and ``*.mzML``.
    """
    values = [*click.get_current_context().params.values(), *views.values()]
    items = [item for value in values for item in (value if isinstance(value, (list, tuple)) else (value,))]
    return [item for item in items if isinstance(item, Path) and item.is_file()]


def _refuse_to_replace(files: Iterable[Path], read: list[Path]) -> None:
    """Stop a command that would replace one of *files* that is among those it reads, *read*."""
    if sources := [path.name for path in files if path.exists() and any(path.samefile(file) for file in read)]:
        raise click.ClickException(
            f"The conversion would replace {', '.join(sources)}, which it reads: choose another --output-folder or --output-prefix."
        )


def _files_to_replace(output_folder: Path, prefix: str, views: dict) -> list[Path]:
    """The files of an earlier dataset *prefix* that a conversion of *views* replaces.

    Any other file of that dataset, such as a site view, describes the earlier views and would be read with the new
    ones, so it stops the command, and so does a file that the command itself reads.
    """
    earlier = _dataset_files(output_folder, prefix)
    replaced = {f"{view}.parquet" for view, option in views.items() if option} | _ALWAYS_REPLACED
    sdrf = _given_sdrf()
    if sdrf is not None:
        replaced.add(_SDRF)
        if _SDRF in earlier and earlier[_SDRF].samefile(sdrf):
            # The copy that the earlier conversion kept is the SDRF of this one too, and stays.
            del earlier[_SDRF]
    if others := [path.name for name, path in earlier.items() if name not in replaced]:
        raise click.ClickException(
            f"{output_folder} holds {', '.join(others)} of an earlier dataset. This command does not write them from these "
            "options and inputs, and they would be read with the new views. Add the options or inputs they need, choose "
            "another --output-folder or --output-prefix, or delete them."
        )
    _refuse_to_replace(earlier.values(), _files_read(views))
    return list(earlier.values())


@contextlib.contextmanager
def _conversion_folder(output_folder: Path, prefix: str, views: dict, metadata: _DatasetMetadata) -> Iterator[Path]:
    """The folder in which a command writes the dataset *prefix*, which is in *output_folder* once the block ends.

    *views* gives, for each view the command can write, the option or the input that asks for it, or True. The files of
    an earlier dataset of that prefix are replaced one by one when the block ends, and removed where this conversion had
    no row for them; an error in the block leaves that dataset as it was. The integrity record covers the whole output
    folder, so it is made after that.
    """
    if not prefix or Path(prefix).name != prefix:
        raise click.UsageError(
            f"--output-prefix starts the file names of the dataset, so it cannot be empty or a path: {prefix!r}"
        )
    earlier = _files_to_replace(output_folder, prefix, views)
    if earlier:
        with TemporaryDirectory(prefix=".qpx-", dir=output_folder) as temporary:
            logger.info("Writing to %s until the conversion can replace the files of %s", temporary, prefix)
            yield Path(temporary)
            written = [path.replace(output_folder / path.name) for path in sorted(Path(temporary).iterdir())]
        for path in earlier:
            if path not in written:
                path.unlink()
                logger.warning("Removed %s, which the earlier conversion wrote and this one did not", path.name)
    else:
        yield output_folder
    _maybe_compute_integrity(output_folder, prefix, metadata.compute_integrity)
