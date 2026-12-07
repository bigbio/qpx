"""Sizes of the input files the memory estimates read."""

import gzip

import pytest

from qpx.core.files import text_sizes


@pytest.mark.parametrize("text, lines", [(b"", 0), (b"a\tb\n", 0), (b"a\tb\n1\t2", 1), (b"a\tb\n1\t2\n", 1)])
@pytest.mark.parametrize("gzipped", [False, True], ids=["plain", "gzip"])
def test_text_sizes_count_the_lines_below_the_header(tmp_path, text, lines, gzipped):
    """A last line without a newline is counted, and an empty file has no line."""
    path = tmp_path / "x.tsv"
    path.write_bytes(gzip.compress(text) if gzipped else text)
    assert text_sizes(path) == (len(text), lines)
