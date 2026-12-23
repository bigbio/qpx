"""Sizes of the input files the memory estimates read, and the files of a dataset."""

import gzip

import pytest

from qpx.core.files import data_files, text_sizes


@pytest.mark.parametrize("text, lines", [(b"", 0), (b"a\tb\n", 0), (b"a\tb\n1\t2", 1), (b"a\tb\n1\t2\n", 1)])
@pytest.mark.parametrize("gzipped", [False, True], ids=["plain", "gzip"])
def test_text_sizes_count_the_lines_below_the_header(tmp_path, text, lines, gzipped):
    """A last line without a newline is counted, and an empty file has no line."""
    path = tmp_path / "x.tsv"
    path.write_bytes(gzip.compress(text) if gzipped else text)
    assert text_sizes(path) == (len(text), lines)


def test_the_files_of_a_dataset_leave_out_hidden_folders(tmp_path):
    """A partitioned view has its files in subfolders; a hidden one holds what a command has not finished writing."""
    names = ["x.pg.parquet", "x.feature/run_file_name=b/part-0.parquet", "x.feature/run_file_name=a/part-0.parquet"]
    for name in (*names, ".qpx-1/x.pg.parquet", "x.feature/.staging/part-0.parquet", "x.ae.h5ad"):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).touch()
    assert data_files(tmp_path, ".parquet") == sorted(tmp_path / name for name in names)
