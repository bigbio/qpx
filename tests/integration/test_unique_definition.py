"""A file rewritten from an older specification states the definition its ``unique`` values follow."""

import shutil

import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

import qpx
from qpx.cli.main import qpx_main
from qpx.transforms.accession_normalizer import normalize_parquet
from qpx.transforms.gene_mapping import GeneMappingTransform
from qpx.transforms.migrate import migrate_dataset
from qpx.version import QPX_SPEC_VERSION, unique_definition_footer
from qpx.writers import FeatureWriter, PgWriter, XicWriter
from tests.conftest import make_feature_record, make_pg_record, make_xic_record

NAME = "exp.feature.parquet"


def _write_feature(path, version, run, charge=2, composite=None):
    """A file of one feature, as a writer of specification *version* stamps it."""
    with FeatureWriter(path, identity_composite=composite) as writer:
        record = make_feature_record(anchor_protein="sp|P12345|TEST_HUMAN", run_file_name=run, charge=charge)
        writer.write_batch([record])
    _restamp(path, qpx_version=version.encode())


def _restamp(path, **footer):
    """Write the file again with these *footer* keys, where None leaves one out."""
    table = pq.read_table(path)
    footer = {**table.schema.metadata, **{key.encode(): value for key, value in footer.items()}}
    pq.write_table(table.replace_schema_metadata({key: value for key, value in footer.items() if value is not None}), path)


def _dataset(folder, version, run="run_a"):
    """A dataset of one feature file of specification *version*."""
    folder.mkdir()
    _write_feature(folder / NAME, version, run)
    return folder


def _migrate(source, output):
    migrate_dataset(source, output)
    return output / NAME


def _normalize_accessions(source, output):
    output.mkdir()
    normalize_parquet(source / NAME, output / NAME)
    return output / NAME


def _relayout(source, output):
    arguments = ["transform", "relayout", "--dataset", str(source), "--output-folder", str(output)]
    CliRunner().invoke(qpx_main, arguments, catch_exceptions=False)
    return output / NAME


def _map_genes(source, output):
    fasta = source.parent / "empty.fasta"
    fasta.touch()
    with qpx.open_dataset(str(source)) as dataset:
        return GeneMappingTransform(fasta).write_annotated_features(dataset, output / NAME)


def _write_back(source, _output):
    with qpx.open_dataset(str(source)) as dataset:
        return dataset.save_structure(pq.read_table(source / NAME), "feature")


def _merge(source, output):
    other = _dataset(source.parent / f"{source.name}_other", _version(source / NAME), run="run_b")
    return _merged(output, source, other)[0]


def _merged(output, *sources, **options):
    datasets = [qpx.open_dataset(str(source)) for source in sources]
    with qpx.DatasetCollection(datasets) as collection:
        collection.merge(output, **options)
    return sorted(output.glob("*.feature.parquet"))


def _version(path):
    return pq.read_metadata(path).metadata[b"qpx_version"].decode()


def _definition(path):
    footer = pq.read_metadata(path).metadata
    assert footer[b"qpx_version"].decode() == QPX_SPEC_VERSION
    return footer.get(b"qpx.unique_definition")


every_rewrite = pytest.mark.parametrize(
    "rewrite", [_migrate, _normalize_accessions, _relayout, _map_genes, _write_back, _merge], ids=lambda f: f.__name__
)


@pytest.mark.parametrize(("version", "definition"), [("1.0.2", b"1.0"), ("1.4", b"1.4"), ("1.5", None)])
@every_rewrite
def test_a_rewrite_keeps_unique_and_states_its_definition(tmp_path, rewrite, version, definition):
    """The rewrite is stamped with the current version, and a second one keeps the definition of the first."""
    written = rewrite(_dataset(tmp_path / "old", version), tmp_path / "new")
    assert pq.read_table(written, columns=["unique"]).column(0).to_pylist()[0] is True
    assert _definition(written) == definition
    again = tmp_path / "again"
    again.mkdir()
    (again / NAME).write_bytes(written.read_bytes())
    assert _definition(_migrate(again, tmp_path / "migrated")) == definition


@every_rewrite
def test_a_rewrite_reads_the_definition_of_a_file_without_a_file_type(tmp_path, rewrite):
    """OpenMS writes none, and only features have a unique."""
    source = _dataset(tmp_path / "old", "1.4")
    _restamp(source / NAME, file_type=None)
    assert _definition(rewrite(source, tmp_path / "new")) == b"1.4"


@pytest.mark.parametrize("key", ["qpx_version", "qpx.unique_definition"])
@every_rewrite
def test_a_rewrite_reads_a_definition_added_at_close(tmp_path, rewrite, key):
    """Such a key is in the Parquet footer and not in the Arrow schema."""
    source = _dataset(tmp_path / "old", "1.5")
    table = pq.read_table(source / NAME)
    table = table.replace_schema_metadata({name: value for name, value in table.schema.metadata.items() if name != key.encode()})
    with pq.ParquetWriter(source / NAME, table.schema) as writer:
        writer.write_table(table)
        writer.add_key_value_metadata({key: "1.4"})
    assert _definition(rewrite(source, tmp_path / "new")) == b"1.4"


def test_a_sample_file_has_no_definition_of_unique():
    """Its columns can be any of the SDRF, one named unique too."""
    footer = {b"qpx_version": b"1.4"}
    assert unique_definition_footer(["sample_accession", "unique"], footer) == {}
    assert unique_definition_footer(["peptidoform", "unique"], footer) == {b"qpx.unique_definition": b"1.4"}


@pytest.mark.parametrize("lacking", [[], ["is_group_unique"]])
def test_a_partitioned_write_of_older_rows_states_their_definition(tmp_path, lacking):
    """Rows without a column that their specification did not have yet too, and the write-back of the partitioned view."""
    table = pq.read_table(_dataset(tmp_path / "old", "1.4") / NAME).drop_columns(lacking)
    FeatureWriter.write_partitioned(table, tmp_path / "new" / "feature")
    assert _definition(next((tmp_path / "new" / "feature").rglob("*.parquet"))) == b"1.4"
    with qpx.open_dataset(str(tmp_path / "new")) as dataset:
        assert _definition(dataset.save_structure(dataset.feature.to_arrow(), "feature")) == b"1.4"


@pytest.mark.parametrize(("version", "definition"), [("1.4", b"1.4"), ("1.5", None)])
@pytest.mark.parametrize("replaced", [None, "1.4", "1.5"])
def test_a_table_read_from_another_file_keeps_the_definition_of_that_file(tmp_path, version, definition, replaced):
    """Not that of the file it replaces, whose rows it does not have."""
    table = pq.read_table(_dataset(tmp_path / "source", version) / NAME)
    target = _dataset(tmp_path / "target", replaced, "run_b") if replaced else tmp_path / "target"
    target.mkdir(exist_ok=True)
    with qpx.open_dataset(str(target)) as dataset:
        assert _definition(dataset.save_structure(table, "feature")) == definition


def test_partitions_of_two_definitions_do_not_become_one_file(tmp_path):
    """Rows appended to a partitioned view may have another definition: a merge writes two files, a write-back refuses."""
    versions = {"1/2": "1.4", "2024-1-5": "1.5"}
    for number, (run, version) in enumerate(versions.items()):
        table = pq.read_table(_dataset(tmp_path / f"source_{number}", version, run) / NAME)
        FeatureWriter.write_partitioned(table, tmp_path / "partitioned" / "feature", mode="append")
    other = _dataset(tmp_path / "other", "1.5", "run_c")
    files = _merged(tmp_path / "merged", tmp_path / "partitioned", other)
    assert _definitions(files) == {"1/2": b"1.4", "2024-1-5": None, "run_c": None}
    with qpx.open_dataset(str(tmp_path / "partitioned")) as dataset:
        with pytest.raises(ValueError, match="definitions of unique"):
            dataset.save_structure(dataset.feature.to_arrow(), "feature")


def _definitions(files):
    """The definition of each run's rows, by the run's name in its source; no run is in two files."""
    runs = [(run.split(":")[-1], _definition(path)) for path in files for run in pq.read_table(path)["run_file_name"].to_pylist()]
    assert len(runs) == len(dict(runs))
    return dict(runs)


@pytest.mark.parametrize("on_collision", ["error", "namespace", "dedupe-identical"])
@pytest.mark.parametrize("versions", [("1.4", "1.5"), ("1.5", "1.4")])
def test_a_merge_of_two_definitions_writes_a_file_for_each(tmp_path, versions, on_collision):
    """One footer states one definition, so rows of the 1.4 definition do not pass for the current one, merged again or not."""
    sources = [_dataset(tmp_path / version, version, run) for version, run in zip(versions, ("run_a", "run_b"))]
    definitions = {run: b"1.4" if version == "1.4" else None for version, run in zip(versions, ("run_a", "run_b"))}
    assert _definitions(_merged(tmp_path / "merged", *sources, on_collision=on_collision)) == definitions
    third = _dataset(tmp_path / "third", "1.5", "run_c")
    files = _merged(tmp_path / "again", tmp_path / "merged", third, on_collision=on_collision)
    assert _definitions(files) == {**definitions, "run_c": None}


@pytest.mark.parametrize("copied", ["1.4", "1.5"])
def test_a_merge_with_a_copy_of_one_of_its_sources_adds_nothing(tmp_path, copied):
    """The two files of the first merge are told apart, not taken for copies of each other."""
    sources = {version: _dataset(tmp_path / version, version, run) for version, run in (("1.4", "run_a"), ("1.5", "run_b"))}
    _merged(tmp_path / "merged", *sources.values())
    for order in ((tmp_path / "merged", sources[copied]), (sources[copied], tmp_path / "merged")):
        files = _merged(tmp_path / f"again_{order[0].name}", *order, on_collision="dedupe-identical")
        assert _definitions(files) == {"run_a": b"1.4", "run_b": None}


@pytest.fixture(params=["definition", "composite"])
def halves(request, tmp_path):
    """A dataset with one run in two files, whose footers state another definition of unique or another identity composite."""
    folder = tmp_path / "halves"
    folder.mkdir()
    differs = {"version": "1.4"} if request.param == "definition" else {"composite": ("peptidoform", "charge", "run_file_name")}
    _write_feature(folder / "a.feature.parquet", **{"version": "1.5", **differs}, run="run_a", charge=2)
    _write_feature(folder / "b.feature.parquet", version="1.5", run="run_a", charge=3)
    return folder


def _rows(files):
    """The source, run and charge of every merged row."""
    columns = ("source_dataset", "run_file_name", "charge")
    return sorted(tuple(row[column] for column in columns) for path in files for row in pq.read_table(path).to_pylist())


@pytest.mark.parametrize("on_collision", ["error", "namespace", "dedupe-identical"])
def test_a_run_in_two_files_of_a_dataset_is_one_analysis_of_it(tmp_path, halves, on_collision):
    """The files go to two merged files, and their rows stay those of one dataset."""
    other = _dataset(tmp_path / "other", "1.5", "run_b")
    files = _merged(tmp_path / "merged", halves, other, on_collision=on_collision)
    run = "{0}:{1}" if on_collision == "namespace" else "{1}"
    rows = [("halves", "run_a", 2), ("halves", "run_a", 3), ("other", "run_b", 2)]
    assert _rows(files) == [(source, run.format(source, name), charge) for source, name, charge in rows]


@pytest.mark.parametrize("copy_first", [False, True])
def test_a_copy_is_told_from_a_part_by_the_whole_dataset(tmp_path, halves, copy_first):
    """A copy of both files adds nothing; one of only one file lacks rows of the run, so the two are not copies.

    It is compared with every dataset before it, not only the last.
    """
    copy = shutil.copytree(halves, tmp_path / "copy")
    sources = [halves, _dataset(tmp_path / "other", "1.5", "run_b"), copy]
    if copy_first:
        sources.reverse()
    files = _merged(tmp_path / "merged", *sources, on_collision="dedupe-identical")
    assert sorted(_rows(files), key=lambda row: row[1:]) == [
        (sources[0].name, "run_a", 2),
        (sources[0].name, "run_a", 3),
        ("other", "run_b", 2),
    ]
    (copy / "b.feature.parquet").unlink()
    with pytest.raises(ValueError, match="in a run"):
        _merged(tmp_path / "refused", *sources, on_collision="dedupe-identical")


def test_the_other_views_name_the_rows_of_both_files_under_a_namespace(tmp_path, halves):
    """The rows of both files get the ids of one dataset, which its traces name too."""
    ids = [pq.read_table(path)["feature_id"][0].as_py() for path in sorted(halves.glob("*.parquet"))]
    with XicWriter(halves / "a.xic.parquet") as writer:
        writer.write_batch(
            [{**make_xic_record(feature_id, run_file_name="run_a"), "xic_id": str(feature_id)} for feature_id in ids]
        )
    other = _dataset(tmp_path / "other", "1.5", "run_a")
    files = _merged(tmp_path / "merged", halves, other, structures=["feature", "xic"], on_collision="namespace")
    rows = [row for path in files for row in pq.read_table(path).to_pylist() if row["source_dataset"] == "halves"]
    traces = pq.read_table(tmp_path / "merged" / "merged.xic.parquet")
    assert {row["feature_id"] for row in rows} == {
        feature_id for named in traces["feature_ids"].to_pylist() for feature_id in named
    }
    assert not {row["feature_id"] for row in rows} & set(ids)


def test_every_view_keeps_the_copy_of_the_same_dataset(tmp_path):
    """The features are written by definition and the protein groups are not, but both keep the first copy."""
    runs = {"other": ("1.4", "run_b"), "first": ("1.5", "run_a"), "second": ("1.4", "run_a")}
    sources = [_dataset(tmp_path / name, version, run) for name, (version, run) in runs.items()]
    for source, (_, run) in zip(sources, runs.values()):
        with PgWriter(source / "exp.pg.parquet") as writer:
            writer.write_batch([make_pg_record(run_file_name=run)])
    _merged(tmp_path / "merged", *sources, on_collision="dedupe-identical")
    for view in ("feature", "pg"):
        files = (tmp_path / "merged").glob(f"*.{view}.parquet")
        assert sorted(name for path in files for name in pq.read_table(path)["source_dataset"].to_pylist()) == ["first", "other"]


def test_a_merge_does_not_leave_files_of_an_earlier_one_to_be_read_with_its_own(tmp_path):
    """A merge of 1.4 and 1.5 gave one file before each definition had its own; one of the same files replaces them."""
    old, new, newer = (
        _dataset(tmp_path / run, version, run) for run, version in (("run_a", "1.4"), ("run_b", "1.5"), ("run_c", "1.5"))
    )
    output = tmp_path / "merged"
    for _ in range(2):
        (earlier,) = _merged(output, new, newer)
    with pytest.raises(FileExistsError, match="merged.feature.parquet of an earlier merge"):
        _merged(output, old, new)
    assert list(output.iterdir()) == [earlier]
    earlier.unlink()
    assert len(_merged(output, old, new)) == 2
    with pytest.raises(FileExistsError, match="merged-1.feature.parquet, .*merged-2.feature.parquet of an earlier merge"):
        _merged(output, new, newer)
    assert len(_merged(output, new, newer, prefix="other")) == 3
    oldest = _dataset(tmp_path / "run_d", "1.0", "run_d")
    assert len(_merged(tmp_path / "three", oldest, old, new)) == 3
    with pytest.raises(FileExistsError, match="three/merged-3.feature.parquet of an earlier merge"):
        _merged(tmp_path / "three", old, new)


def test_a_merge_does_not_leave_a_view_of_an_earlier_one_that_it_does_not_write(tmp_path):
    """The protein groups of other datasets would be read beside the features of these."""
    sources = [_dataset(tmp_path / run, "1.5", run) for run in ("run_a", "run_b")]
    for source in sources:
        with PgWriter(source / "exp.pg.parquet") as writer:
            writer.write_batch([make_pg_record(run_file_name=source.name)])
    output = tmp_path / "merged"
    _merged(output, *sources)
    with pytest.raises(FileExistsError, match="merged.pg.parquet of an earlier merge"):
        _merged(output, *sources, structures=["feature"])
    assert len(_merged(output, *sources, structures=["feature", "pg"])) == 1


def test_a_merge_removes_the_file_of_a_definition_that_it_has_no_rows_of(tmp_path):
    """A copy adds no row, so the file its definition had after an earlier merge is no part of this one."""
    first, other = _dataset(tmp_path / "first", "1.4", "run_a"), _dataset(tmp_path / "other", "1.5", "run_b")
    output = tmp_path / "merged"
    assert _definitions(_merged(output, first, other)) == {"run_a": b"1.4", "run_b": None}
    copy = shutil.copytree(first, tmp_path / "copy")
    _restamp(copy / NAME, qpx_version=b"1.5")
    assert _definitions(_merged(output, first, copy, on_collision="dedupe-identical")) == {"run_a": b"1.4"}


def test_a_file_without_any_footer_key_is_merged_too(tmp_path, halves):
    """Files are listed by name, not by their keys; without a version its definition is the first one."""
    _write_feature(halves / "c.feature.parquet", version="1.5", run="run_c")
    table = pq.read_table(halves / "c.feature.parquet")
    pq.write_table(table.replace_schema_metadata(None), halves / "c.feature.parquet")
    files = _merged(tmp_path / "merged", halves, _dataset(tmp_path / "other", "1.5", "run_b"))
    rows = [("halves", "run_a", 2), ("halves", "run_a", 3), ("halves", "run_c", 2), ("other", "run_b", 2)]
    assert _rows(files) == rows
    assert {_definition(path) for path in files if ("halves", "run_c", 2) in _rows([path])} == {b"1.0"}


def _add_shard(source, _output):
    with qpx.open_dataset(str(source)) as dataset:
        return dataset.save_structure(dataset.feature.to_arrow(), "feature", prefix="c")


def _add_shard_of_the_folder(source, _output):
    """The table of both files has the metadata of the first."""
    with qpx.open_dataset(str(source)) as dataset:
        return dataset.save_structure(pq.read_table(source), "feature", prefix="c")


@pytest.mark.parametrize("write", [_map_genes, _add_shard, _add_shard_of_the_folder], ids=lambda f: f.__name__)
def test_one_file_is_not_written_from_files_whose_footers_disagree(tmp_path, halves, write):
    """It could state only one of the definitions or composites."""
    (tmp_path / "new").mkdir()
    with pytest.raises(ValueError, match="different identity composites or definitions of unique"):
        write(halves, tmp_path / "new")
    assert sorted(path.name for path in tmp_path.rglob("*.parquet")) == ["a.feature.parquet", "b.feature.parquet"]


def test_a_file_of_several_is_written_back_from_its_own_rows(tmp_path):
    """Opened under its prefix, it keeps its own definition, not that of the file beside it."""
    sources = [_dataset(tmp_path / version, version, run) for version, run in (("1.5", "run_a"), ("1.4", "run_b"))]
    _merged(tmp_path / "merged", *sources)
    for prefix, definition in (("merged-1", None), ("merged-2", b"1.4")):
        with qpx.open_dataset(str(tmp_path / "merged"), file_prefix=prefix) as dataset:
            assert _definition(dataset.save_structure(dataset.feature.to_arrow(), "feature")) == definition
