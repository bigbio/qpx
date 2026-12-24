"""Physical merge, write-back and partitioned writes keep a dataset's rows, ids and footers."""

import logging
import shutil

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest

import qpx
from qpx.writers import (
    FeatureWriter,
    FragmentWriter,
    OntologyWriter,
    PepMapWriter,
    PgWriter,
    ProvenanceWriter,
    PsmWriter,
    RunWriter,
    XicExtraction,
    XicWriter,
)
from tests.conftest import (
    make_feature_record,
    make_ontology_record,
    make_provenance_record,
    make_psm_record,
    make_xic_record,
)


def _copy(dataset_dir, tmp_path, name, accession):
    """A copy of the fixture dataset with its own accession, under its own directory."""
    target = tmp_path / name
    shutil.copytree(dataset_dir, target)
    path = next(target.glob("*.dataset.parquet"))
    table = pq.read_table(path)
    table = table.set_column(0, "project_accession", pa.array([accession] * table.num_rows, type=pa.string()))
    pq.write_table(table, path)
    return target


def _merge_with_traces(dataset_dir, tmp_path, extractions):
    """Merge two copies under namespaces, each with one trace of its first feature extracted as *extractions* say."""
    sources = []
    for (name, accession), extraction in zip((("one", "PXD000001"), ("two", "PXD000002")), extractions):
        target = _copy(dataset_dir, tmp_path, name, accession)
        feature_id = pq.read_table(target / "exp.feature.parquet", columns=["feature_id"]).column(0)[0].as_py()
        with XicWriter(target / "exp.xic.parquet", extraction=extraction) as writer:
            writer.write_batch([make_xic_record(feature_id)])
        sources.append(qpx.open_dataset(str(target)))
    collection = qpx.DatasetCollection(sources)
    collection.merge(tmp_path / "merged", on_collision="namespace")
    collection.close()
    for source in sources:
        source.close()


@pytest.fixture
def two_copies(dataset_dir, tmp_path):
    first = qpx.open_dataset(str(_copy(dataset_dir, tmp_path, "one", "PXD000001")))
    second = qpx.open_dataset(str(_copy(dataset_dir, tmp_path, "two", "PXD000002")))
    collection = qpx.DatasetCollection([first, second])
    yield first, second, collection
    collection.close()
    first.close()
    second.close()


class TestMergeCollisions:
    def test_default_refuses_overlap_and_writes_nothing(self, two_copies, tmp_path):
        _, _, collection = two_copies
        output = tmp_path / "merged"

        with pytest.raises(ValueError, match=r"overlap.*run\(s\).*feature_id.*on_collision='namespace'"):
            collection.merge(output)

        assert not output.exists()

    def test_namespace_keeps_both_with_links_intact(self, two_copies, tmp_path):
        first, second, collection = two_copies
        output = tmp_path / "merged"

        collection.merge(output, on_collision="namespace")

        with qpx.open_dataset(str(output)) as merged:
            feature = merged.feature.to_df()
            assert len(feature) == first.feature.count() + second.feature.count()
            assert feature["feature_id"].is_unique
            assert set(feature["source_dataset"]) == {"PXD000001", "PXD000002"}
            assert all(run.startswith(("PXD000001:", "PXD000002:")) for run in feature["run_file_name"])
            runs = merged.run.to_df()
            assert set(feature["run_file_name"]) <= set(runs["run_file_name"])
            run_samples = {s["sample_accession"] for samples in runs["samples"] for s in samples}
            assert run_samples <= set(merged.sample.to_df()["sample_accession"])
            pg_runs = {run for runs_ in merged.pg.to_df()["grouped_runs"] for run in runs_}
            assert pg_runs <= set(runs["run_file_name"])
            results = merged.validate()
            assert not {name: result.errors for name, result in results.items() if result.errors}

    def test_namespace_does_not_inflate_quantities(self, two_copies, tmp_path):
        first, _, collection = two_copies
        output = tmp_path / "merged"

        collection.merge(output, on_collision="namespace")

        with qpx.open_dataset(str(output)) as merged:
            matrix = merged.pg.to_df()
            assert len(matrix) == 2 * first.pg.count()
            assert merged.dataset_meta.count() == 1

    def test_namespace_rewrites_the_id_lists(self, dataset_dir, tmp_path):
        """feature.pg_ids follows the pg ids into each source's namespace."""
        sources = []
        for name, accession in (("one", "PXD000001"), ("two", "PXD000002")):
            target = _copy(dataset_dir, tmp_path, name, accession)
            pg_id = pq.read_table(next(target.glob("*.pg.parquet")), columns=["pg_id"]).column("pg_id")[0].as_py()
            path = next(target.glob("*.feature.parquet"))
            table = pq.read_table(path)
            pg_ids = pa.array([[pg_id]] * table.num_rows, type=pa.list_(pa.int64()))
            index = table.schema.get_field_index("pg_ids")
            pq.write_table(table.set_column(index, table.schema.field(index), pg_ids), path)
            sources.append(qpx.open_dataset(str(target)))
        collection = qpx.DatasetCollection(sources)
        collection.merge(tmp_path / "merged", on_collision="namespace")
        collection.close()
        for source in sources:
            source.close()

        with qpx.open_dataset(str(tmp_path / "merged")) as merged:
            pg_rows = merged.pg.to_arrow().select(["pg_id", "grouped_runs", "anchor_run"]).to_pylist()
            pg_source = {row["pg_id"]: row["grouped_runs"][0].split(":")[0] for row in pg_rows}
            features = merged.feature.to_arrow().select(["run_file_name", "pg_ids"]).to_pylist()
        # The writer fills anchor_run from the namespaced runs.
        assert all(row["anchor_run"] == row["grouped_runs"][0] for row in pg_rows)
        assert {row["run_file_name"].split(":")[0] for row in features} == {"PXD000001", "PXD000002"}
        for row in features:
            assert [pg_source.get(pg_id) for pg_id in row["pg_ids"]] == [row["run_file_name"].split(":")[0]]

    def test_namespace_rewrites_the_trace_references(self, dataset_dir, tmp_path):
        """xic.feature_ids and feature_scores follow the feature ids into each source's namespace, and xic_id its runs."""
        _merge_with_traces(dataset_dir, tmp_path, [XicExtraction(), XicExtraction()])

        features = pq.read_table(next((tmp_path / "merged").glob("*.feature.parquet")), columns=["feature_id", "source_dataset"])
        feature_source = dict(zip(*(column.to_pylist() for column in features.columns)))
        traces = pq.read_table(next((tmp_path / "merged").glob("*.xic.parquet"))).to_pylist()
        assert sorted(row["xic_id"] for row in traces) == ["PXD000001:run_01|PEPTIDEK2|ms1", "PXD000002:run_01|PEPTIDEK2|ms1"]
        for row in traces:
            assert [feature_source.get(feature_id) for feature_id in row["feature_ids"]] == [row["source_dataset"]]
            assert [feature_source.get(score["feature_id"]) for score in row["feature_scores"]] == [row["source_dataset"]]

    def test_traces_keep_the_selection_their_sources_share(self, dataset_dir, tmp_path):
        """A footer key of the trace selection stays when every source states the same value."""
        _merge_with_traces(
            dataset_dir,
            tmp_path,
            [
                XicExtraction(selection="targets", qvalue_threshold=0.01),
                XicExtraction(selection="targets", qvalue_threshold=0.05),
            ],
        )

        footer = pq.read_schema(next((tmp_path / "merged").glob("*.xic.parquet"))).metadata
        assert footer[b"xic_selection"] == b"targets"
        assert b"xic_qvalue_threshold" not in footer
        assert footer[b"xic_rt_unit"] == b"seconds"

    @pytest.mark.parametrize("view", ["feature", "pg"])
    @pytest.mark.parametrize("other_bits", [12, 16, None])
    def test_merge_keeps_only_shared_mantissa_bits(self, dataset_dir, tmp_path, view, other_bits):
        """Keep a rounding declaration only when both input files state the same bytes."""
        sources = []
        column = "mass_error_ppm" if view == "feature" else "intensity"
        for (name, accession), bits in zip((("one", "PXD000001"), ("two", "PXD000002")), (12, other_bits)):
            target = _copy(dataset_dir, tmp_path, name, accession)
            path = target / f"exp.{view}.parquet"
            table = pq.read_table(path)
            with pq.ParquetWriter(path, table.schema) as writer:
                writer.write_table(table)
                if bits is not None:
                    writer.add_key_value_metadata({b"qpx.mantissa_bits": f'{{"{column}":{bits}}}'.encode()})
            sources.append(target)

        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(tmp_path / "merged", structures=[view], on_collision="namespace")

        footer = pq.read_schema(next((tmp_path / "merged").glob(f"*.{view}.parquet"))).metadata
        expected = f'{{"{column}":12}}'.encode() if other_bits == 12 else None
        assert footer.get(b"qpx.mantissa_bits") == expected

    @pytest.mark.parametrize("shard_bits", [12, 16, None])
    def test_merge_reads_the_rounding_of_every_shard(self, tmp_path, shard_bits):
        """The second file of a dataset can be rounded otherwise than its first."""
        for path, run, bits in (("one/a", "run_a", 12), ("one/b", "run_b", shard_bits), ("two/a", "run_c", 12)):
            path = tmp_path / f"{path}.feature.parquet"
            path.parent.mkdir(exist_ok=True)
            with FeatureWriter(path) as writer:
                writer.write_batch([make_feature_record(run_file_name=run)])
                if bits is not None:
                    writer.add_footer_metadata({b"qpx.mantissa_bits": f'{{"rt":{bits}}}'.encode()})
        datasets = [qpx.open_dataset(str(tmp_path / name)) for name in ("one", "two")]
        with qpx.DatasetCollection(datasets) as collection:
            collection.merge(tmp_path / "merged")
        footer = pq.read_metadata(tmp_path / "merged" / "merged.feature.parquet").metadata
        assert footer.get(b"qpx.mantissa_bits") == (b'{"rt":12}' if shard_bits == 12 else None)

    def test_dedupe_identical_drops_copies(self, two_copies, tmp_path):
        first, _, collection = two_copies
        output = tmp_path / "merged"

        collection.merge(output, on_collision="dedupe-identical")

        with qpx.open_dataset(str(output)) as merged:
            assert merged.feature.count() == first.feature.count()
            assert merged.pg.count() == first.pg.count()
            assert merged.sample.count() == first.sample.count()
            assert merged.run.count() == first.run.count()

    def test_namespace_keeps_every_field_of_a_run_sample(self, dataset_dir, tmp_path):
        """Namespacing renames the samples of a run and keeps their other fields, such as channel_role."""
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        for source in sources:
            runs = pq.read_table(source / "exp.run.parquet").to_pylist()
            for run in runs:
                for sample in run["samples"]:
                    sample.update(channel_role="reference", mixture="plex1")
            with RunWriter(source / "exp.run.parquet") as writer:
                writer.write_batch(runs)
        output = tmp_path / "merged"
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(output, on_collision="namespace")

        runs = pq.read_table(next(output.glob("*.run.parquet"))).to_pylist()
        samples = [sample for run in runs for sample in run["samples"]]
        assert len({sample["sample_accession"] for sample in samples}) == 4
        assert {(sample["channel_role"], sample["mixture"]) for sample in samples} == {("reference", "plex1")}

    def test_dedupe_identical_ignores_a_column_a_source_lacks(self, dataset_dir, tmp_path):
        """The writer rebuilds anchor_run, and an absent intensity list compares equal to a null list."""
        names = (("one", "PXD000001"), ("two", "PXD000002"), ("three", "PXD000003"))
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in names]
        path = sources[1] / "exp.pg.parquet"
        pq.write_table(pq.read_table(path).drop_columns(["anchor_run", "additional_intensities"]), path)
        output = tmp_path / "merged"
        datasets = [qpx.open_dataset(str(source)) for source in sources]
        with qpx.DatasetCollection(datasets) as collection:
            collection.merge(output, structures=["pg"], on_collision="dedupe-identical")
        for dataset in datasets:
            dataset.close()

        merged = pq.read_table(next(output.glob("*.pg.parquet")))
        assert merged.num_rows == pq.read_metadata(sources[0] / "exp.pg.parquet").num_rows

    def test_dedupe_identical_drops_copied_fragments_whose_key_holds_nulls(self, dataset_dir, tmp_path):
        """A DIA-NN 1.x fragment has a null ion_type in its key; its copy is still the same row."""
        feature = pq.read_table(next(dataset_dir.glob("*.feature.parquet"))).slice(0, 1).to_pylist()[0]
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        for source in sources:
            with FragmentWriter(source / "exp.fragment.parquet") as writer:
                writer.write_batch(
                    [
                        {
                            "feature_id": feature["feature_id"],
                            "run_file_name": feature["run_file_name"],
                            "peptidoform": feature["peptidoform"],
                            "charge": feature["charge"],
                            "label": "LFQ",
                            "fragment_index": index,
                            "intensity": 10.0 * index,
                        }
                        for index in (1, 2)
                    ]
                )
        output = tmp_path / "merged"
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(output, structures=["feature", "fragment"], on_collision="dedupe-identical")

        assert pq.read_table(next(output.glob("*.fragment.parquet"))).column("fragment_index").to_pylist() == [1, 2]

    def test_dedupe_identical_raises_on_a_difference(self, dataset_dir, tmp_path):
        other = _copy(dataset_dir, tmp_path, "other", "PXD000002")
        path = next(other.glob("*.feature.parquet"))
        table = pq.read_table(path)
        changed = [value + 1 for value in table.column("charge").to_pylist()]
        pq.write_table(
            table.set_column(
                table.schema.get_field_index("charge"),
                table.schema.field("charge"),
                pa.array(changed, type=table.schema.field("charge").type),
            ),
            path,
        )
        first, second = qpx.open_dataset(str(dataset_dir)), qpx.open_dataset(str(other))
        with qpx.DatasetCollection([first, second]) as collection:
            with pytest.raises(ValueError, match="not identical"):
                collection.merge(tmp_path / "merged", on_collision="dedupe-identical")

    @pytest.mark.parametrize("subset_first", [False, True])
    def test_dedupe_identical_raises_on_a_shared_run_one_dataset_has_fewer_rows_of(self, dataset_dir, tmp_path, subset_first):
        """A dataset with only some of another's rows of a run is not its copy, in either order."""
        subset = _copy(dataset_dir, tmp_path, "subset", "PXD000002")
        path = next(subset.glob("*.feature.parquet"))
        table = pq.read_table(path)
        runs = table.column("run_file_name").to_pylist()
        shared = next(run for run in runs if runs.count(run) > 1)
        pq.write_table(table.take([i for i, run in enumerate(runs) if i != runs.index(shared)]), path)
        sources = [subset, dataset_dir] if subset_first else [dataset_dir, subset]
        first, second = (qpx.open_dataset(str(source)) for source in sources)
        with qpx.DatasetCollection([first, second]) as collection:
            with pytest.raises(ValueError, match="not identical|lacks"):
                collection.merge(tmp_path / "merged", structures=["feature"], on_collision="dedupe-identical")
        first.close()
        second.close()

    @pytest.mark.parametrize(
        "scores", [[{"score_name": "diann_cscore", "score_value": 0.5, "higher_better": True}], []], ids=["nonempty", "empty"]
    )
    def test_dedupe_identical_checks_differences_even_if_a_third_source_lacks_the_column(self, dataset_dir, tmp_path, scores):
        """Two copies that disagree on a column raise, though a third lacks it; an empty list is not a null one."""
        names = (("one", "PXD000001"), ("two", "PXD000002"), ("three", "PXD000003"))
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in names]
        path = sources[1] / "exp.feature.parquet"
        table = pq.read_table(path)
        field = table.schema.field("additional_scores")
        values = table.column(field.name).to_pylist()
        values[0] = scores
        pq.write_table(table.set_column(table.schema.get_field_index(field.name), field, pa.array(values, type=field.type)), path)
        path = sources[2] / "exp.feature.parquet"
        pq.write_table(pq.read_table(path).drop_columns([field.name]), path)

        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.open_dataset(str(sources[2])) as third,
            qpx.DatasetCollection([first, second, third]) as collection,
            pytest.raises(ValueError, match="differ"),
        ):
            collection.merge(tmp_path / "merged", structures=["feature"], on_collision="dedupe-identical")

    def test_dedupe_identical_checks_values_in_extra_sample_columns(self, dataset_dir, tmp_path):
        """A column one copy lacks is null there, so a value the other copy has in it is a difference."""
        first_path = _copy(dataset_dir, tmp_path, "one", "PXD000001")
        second_path = _copy(dataset_dir, tmp_path, "two", "PXD000002")
        path = second_path / "exp.sample.parquet"
        table = pq.read_table(path).append_column("treatment", pa.array(["treated", None], type=pa.string()))
        pq.write_table(table, path)
        pq.write_table(table.drop_columns(["treatment"]), first_path / path.name)

        with (
            qpx.open_dataset(str(first_path)) as first,
            qpx.open_dataset(str(second_path)) as second,
            qpx.DatasetCollection([first, second]) as collection,
            pytest.raises(ValueError, match="differ"),
        ):
            collection.merge(tmp_path / "merged", structures=["sample"], on_collision="dedupe-identical")

    def test_dedupe_identical_refuses_two_analyses_of_one_run(self, dataset_dir, tmp_path):
        other = _copy(dataset_dir, tmp_path, "other", "PXD000002")
        path = next(other.glob("*.feature.parquet"))
        table = pq.read_table(path)
        ids = [value + 1 for value in table.column("feature_id").to_pylist()]
        pq.write_table(
            table.set_column(
                table.schema.get_field_index("feature_id"), table.schema.field("feature_id"), pa.array(ids, type=pa.int64())
            ),
            path,
        )
        first, second = qpx.open_dataset(str(dataset_dir)), qpx.open_dataset(str(other))
        with qpx.DatasetCollection([first, second]) as collection:
            with pytest.raises(ValueError, match="in a run an earlier dataset also has"):
                collection.merge(tmp_path / "merged", on_collision="dedupe-identical")

    def test_default_refuses_a_shared_composite_key(self, dataset_dir, tmp_path):
        """Fragments of two runs that share their whole key would be two rows of one id."""
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        for source, run in zip(sources, ("run_a", "run_b")):
            with FragmentWriter(source / "exp.fragment.parquet") as writer:
                writer.write_batch(
                    [{"feature_id": 1, "run_file_name": run, "peptidoform": "PEPTIDEK", "charge": 2, "fragment_index": 1}]
                )
        output = tmp_path / "merged"
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            with pytest.raises(ValueError, match=r"1 feature_id, label, ion_type, .* value\(s\) in fragment"):
                collection.merge(output, structures=["fragment"])
        assert not output.exists()

    @staticmethod
    def _sparse_fragments(source, feature_id, run):
        """Two fragments of a feature in a file without the optional key columns, as the specification allows."""
        pq.write_table(
            pa.table(
                {
                    "feature_id": pa.array([feature_id] * 2, pa.int64()),
                    "run_file_name": [run] * 2,
                    "peptidoform": ["PEPTIDEK"] * 2,
                    "charge": pa.array([2, 2], pa.int16()),
                    "fragment_index": pa.array([1, 2], pa.int32()),
                }
            ),
            source / "exp.fragment.parquet",
        )

    @pytest.mark.parametrize(
        ("ids", "runs", "mode", "rows"),
        [((1, 2), ("run_a", "run_b"), "error", 4), ((1, 1), ("run_a", "run_a"), "dedupe-identical", 2)],
        ids=["distinct", "copies"],
    )
    def test_merges_fragments_without_optional_key_columns(self, dataset_dir, tmp_path, ids, runs, mode, rows):
        """A key column a file leaves out is null in every row of it: distinct keys merge, copies are written once."""
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        for source, feature_id, run in zip(sources, ids, runs):
            self._sparse_fragments(source, feature_id, run)
        output = tmp_path / "merged"
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(output, structures=["fragment"], on_collision=mode)
        assert pq.read_metadata(next(output.glob("*.fragment.parquet"))).num_rows == rows

    @pytest.mark.parametrize("both_sparse", [True, False], ids=["both-sparse", "one-sparse"])
    def test_default_refuses_a_shared_key_of_fragments_without_optional_key_columns(self, dataset_dir, tmp_path, both_sparse):
        """A file without the optional key columns shares a key with one that holds them null."""
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        self._sparse_fragments(sources[0], 1, "run_a")
        if both_sparse:
            self._sparse_fragments(sources[1], 1, "run_b")
        else:
            with FragmentWriter(sources[1] / "exp.fragment.parquet") as writer:
                writer.write_batch(
                    [
                        {
                            "feature_id": 1,
                            "run_file_name": "run_b",
                            "peptidoform": "PEPTIDEK",
                            "charge": 2,
                            "fragment_index": index,
                        }
                        for index in (1, 2)
                    ]
                )
        output = tmp_path / "merged"
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            with pytest.raises(ValueError, match=r"2 feature_id, label, ion_type, .* value\(s\) in fragment"):
                collection.merge(output, structures=["fragment"])
        assert not output.exists()

    def test_a_merged_dataset_merges_again(self, dataset_dir, tmp_path):
        """A merged dataset has source_dataset already: merged again, its rows and steps keep the dataset they came from."""
        names = (("one", "PXD000001"), ("two", "PXD000002"), ("three", "PXD000003"))
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in names]
        for source in sources:
            with ProvenanceWriter(source / "exp.provenance.parquet") as writer:
                writer.write_batch([make_provenance_record()])
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(tmp_path / "merged", on_collision="namespace")
        output = tmp_path / "again"
        with (
            qpx.open_dataset(str(tmp_path / "merged")) as merged,
            qpx.open_dataset(str(sources[2])) as third,
            qpx.DatasetCollection([merged, third]) as again,
        ):
            again.merge(output, on_collision="namespace")

        with qpx.open_dataset(str(output)) as result:
            assert set(result.feature.to_df()["source_dataset"]) == {"PXD000001", "PXD000002", "PXD000003"}
            steps = pq.read_table(output / "merged.provenance.parquet").column("source_dataset").to_pylist()
            assert steps == ["PXD000001", "PXD000002", "PXD000001;PXD000002", "PXD000003", None]
            assert not {name: r.errors for name, r in result.validate().items() if r.errors}

    def test_unknown_mode_and_structure_raise(self, two_copies, tmp_path):
        _, _, collection = two_copies
        with pytest.raises(ValueError, match="on_collision must be"):
            collection.merge(tmp_path / "merged", on_collision="overwrite")
        with pytest.raises(ValueError, match=r"Unknown structure\(s\) \['featur'\]"):
            collection.merge(tmp_path / "merged", structures=["featur"], on_collision="namespace")


class TestMergeOutput:
    def test_metadata_views_follow_their_rules(self, two_copies, tmp_path):
        first, _, collection = two_copies
        output = tmp_path / "merged"

        collection.merge(output, on_collision="namespace")

        with qpx.open_dataset(str(output)) as merged:
            dataset = merged.dataset_meta.to_df().iloc[0]
            assert dataset["project_accession"] == "PXD000001;PXD000002"

    def test_dropped_views_are_named(self, dataset_dir, tmp_path, caplog):
        second = _copy(dataset_dir, tmp_path, "two", "PXD000002")
        next(second.glob("*.pg.parquet")).unlink()
        first, other = qpx.open_dataset(str(dataset_dir)), qpx.open_dataset(str(second))
        with qpx.DatasetCollection([first, other]) as collection, caplog.at_level(logging.WARNING):
            collection.merge(tmp_path / "merged", on_collision="namespace")
        assert "['pg']" in caplog.text

    def test_footers_and_row_groups_come_from_the_writers(self, two_copies, tmp_path):
        _, _, collection = two_copies
        output = tmp_path / "merged"

        collection.merge(output, on_collision="namespace")

        metadata = pq.read_schema(output / "merged.feature.parquet").metadata
        assert metadata[b"file_type"] == b"feature_file"
        assert b"qpx_version" in metadata and b"identity_composite" in metadata

    def test_joined_ontology_sources_and_pepmap_rows_are_sorted(self, dataset_dir, tmp_path):
        """Merging the same datasets writes the same files, whatever order the query returns its groups in."""
        sources = []
        for name, accession, source, peptidoforms in (
            ("one", "PXD000001", "z", ["YYYK", "ZZZK"]),
            ("two", "PXD000002", "a", ["BBBK", "AAAK"]),
        ):
            target = _copy(dataset_dir, tmp_path, name, accession)
            with OntologyWriter(target / "exp.ontology.parquet") as writer:
                writer.write_batch([{**make_ontology_record(), "source_column_name": source, "source_tool": source}])
            with PepMapWriter(target / "exp.pepmap.parquet") as writer:
                writer.write_batch(
                    [
                        {"sequence": p, "peptidoform": p, "pg_accessions": [{"accession": "P1"}], "is_unique": True}
                        for p in peptidoforms
                    ]
                )
            sources.append(qpx.open_dataset(str(target)))
        with qpx.DatasetCollection(sources) as collection:
            collection.merge(tmp_path / "merged", on_collision="namespace")
        for source in sources:
            source.close()

        ontology = pq.read_table(tmp_path / "merged" / "merged.ontology.parquet").to_pylist()
        assert [(row["source_column_name"], row["source_tool"]) for row in ontology] == [("a;z", "a;z")]
        pepmap = pq.read_table(tmp_path / "merged" / "merged.pepmap.parquet", columns=["peptidoform"]).column(0).to_pylist()
        assert pepmap == ["AAAK", "BBBK", "YYYK", "ZZZK"]

    def test_optional_columns_no_source_has_are_left_null(self, dataset_dir, tmp_path):
        """A pepmap without sequence_edits and a protein view of two columns are views the schema allows."""
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        for source, peptidoform in zip(sources, ("AAAK", "BBBK")):
            pepmap = [{"sequence": peptidoform, "peptidoform": peptidoform, "pg_accessions": [{"accession": "P1"}]}]
            pq.write_table(pa.Table.from_pylist(pepmap), source / "exp.pepmap.parquet")
            pq.write_table(
                pa.table({"accession": [f"P{peptidoform}"], "entry_name": ["X_HUMAN"]}), source / "exp.protein.parquet"
            )
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(tmp_path / "merged", structures=["pepmap", "protein"], on_collision="namespace")

        pepmap = pq.read_table(tmp_path / "merged" / "merged.pepmap.parquet")
        assert pepmap.column("peptidoform").to_pylist() == ["AAAK", "BBBK"]
        assert pepmap.column("sequence_edits").null_count == 2
        protein = pq.read_table(tmp_path / "merged" / "merged.protein.parquet")
        assert protein.column("accession").to_pylist() == ["PAAAK", "PBBBK"]
        assert protein.column("description").null_count == 2

    @pytest.mark.parametrize("view", ["pepmap", "protein"])
    def test_a_view_without_rows_removes_the_file_of_an_earlier_merge(self, tmp_path, view):
        """It has no file of its own, and the earlier one has rows that the sources do not."""
        row = {
            "pepmap": {"sequence": "AAAK", "peptidoform": "AAAK", "pg_accessions": [{"accession": "P1"}]},
            "protein": {"accession": "P1", "entry_name": "X_HUMAN"},
        }[view]
        source = tmp_path / "source"
        source.mkdir()
        table = pa.Table.from_pylist([row])
        for rows, files in ((table, [f"merged.{view}.parquet"]), (table.slice(1), [])):
            pq.write_table(rows, source / f"exp.{view}.parquet")
            with qpx.open_dataset(str(source)) as dataset, qpx.DatasetCollection([dataset]) as collection:
                collection.merge(tmp_path / "merged")
            assert [path.name for path in (tmp_path / "merged").iterdir()] == files

    @pytest.mark.parametrize("view", ["run", "feature"])
    def test_extension_columns_are_kept(self, dataset_dir, tmp_path, view):
        """An x_<namespace>_<name> column is part of the view it is in, whichever view that is."""
        sources = [_copy(dataset_dir, tmp_path, *copy) for copy in (("one", "PXD000001"), ("two", "PXD000002"))]
        for source in sources:
            path = source / f"exp.{view}.parquet"
            table = pq.read_table(path)
            pq.write_table(table.append_column("x_lab_note", pa.array(["kept"] * table.num_rows)), path)
        with (
            qpx.open_dataset(str(sources[0])) as first,
            qpx.open_dataset(str(sources[1])) as second,
            qpx.DatasetCollection([first, second]) as collection,
        ):
            collection.merge(tmp_path / "merged", structures=[view], on_collision="namespace")

        merged = pq.read_table(tmp_path / "merged" / f"merged.{view}.parquet")
        assert set(merged.column("x_lab_note").to_pylist()) == {"kept"}

    def test_a_missing_accession_is_a_different_term(self, dataset_dir, tmp_path, caplog):
        """A migrated row that gained no accession does not silently take the term of a new file, or lose it."""
        sources = []
        for name, accession, term in (("one", "PXD000001", None), ("two", "PXD000002", "MS:1000888")):
            target = _copy(dataset_dir, tmp_path, name, accession)
            with OntologyWriter(target / "exp.ontology.parquet") as writer:
                writer.write_batch([{**make_ontology_record(), "ontology_accession": term}])
            sources.append(qpx.open_dataset(str(target)))
        with qpx.DatasetCollection(sources) as collection, caplog.at_level(logging.WARNING):
            collection.merge(tmp_path / "merged", on_collision="namespace")
        for source in sources:
            source.close()

        assert "1 ontology field(s) have different terms" in caplog.text

    def test_different_composites_write_one_file_each(self, tmp_path, dataset_dir):
        one, two = tmp_path / "one", tmp_path / "two"
        one.mkdir()
        two.mkdir()
        record = make_feature_record(sequence="PEPTIDEK", anchor_protein="P12345", run_file_name="run_a")
        with FeatureWriter(one / "a.feature.parquet") as writer:
            writer.write_batch([dict(record)])
        with FeatureWriter(two / "b.feature.parquet", identity_composite=("peptidoform", "charge", "run_file_name")) as writer:
            writer.write_batch([{**record, "run_file_name": "run_b"}])
        first, second = qpx.open_dataset(str(one)), qpx.open_dataset(str(two))
        with qpx.DatasetCollection([first, second]) as collection:
            collection.merge(tmp_path / "merged")
        files = sorted(p.name for p in (tmp_path / "merged").iterdir())
        assert files == ["merged-1.feature.parquet", "merged-2.feature.parquet"]
        composites = {pq.read_schema(tmp_path / "merged" / name).metadata[b"identity_composite"] for name in files}
        assert len(composites) == 2
        with qpx.open_dataset(str(tmp_path / "merged")) as merged:
            assert merged.feature.count() == 2
            for prefix in (None, "merged-2", "../merged/merged-2"):
                with pytest.raises(ValueError, match="one of the 2 files feature is read from"):
                    merged.save_structure(merged.feature.to_arrow(), "feature", prefix=prefix)

    def test_a_merge_of_a_merge_keeps_each_composite_with_its_rows(self, tmp_path):
        """The footer of the first file of a merge does not speak for the second."""
        composites = {
            "run_a": ("peptidoform", "charge", "run_file_name", "rt"),
            "run_b": ("peptidoform", "charge", "run_file_name"),
        }
        composites["run_c"] = composites["run_a"]
        for run, composite in composites.items():
            (tmp_path / run).mkdir()
            with FeatureWriter(tmp_path / run / "x.feature.parquet", identity_composite=composite) as writer:
                writer.write_batch([make_feature_record(run_file_name=run)])
        for output, sources in (("merged", ("run_a", "run_b")), ("again", ("merged", "run_c"))):
            with qpx.DatasetCollection([qpx.open_dataset(str(tmp_path / source)) for source in sources]) as collection:
                collection.merge(tmp_path / output)
        written = {
            run: tuple(pq.read_schema(path).metadata[b"identity_composite"].decode().split(","))
            for path in (tmp_path / "again").glob("*.feature.parquet")
            for run in pq.read_table(path)["run_file_name"].to_pylist()
        }
        assert written == composites


class TestOpening:
    def test_missing_directory_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError, match="not found"):
            qpx.open_dataset(str(tmp_path / "typo"))

    @pytest.mark.parametrize("url", ["https://example.org/PXD000001", "http://example.org/x", "ftp://example.org/x"])
    def test_unsupported_scheme_raises(self, url):
        with pytest.raises(ValueError, match="only local directories and s3://"):
            qpx.open_dataset(url)

    def test_shards_with_different_columns_read_by_name(self, dataset_dir, tmp_path, caplog):
        target = tmp_path / "ds"
        shutil.copytree(dataset_dir, target)
        original = next(target.glob("*.feature.parquet"))
        table = pq.read_table(original)
        pq.write_table(table.slice(0, 1), original)
        pq.write_table(table.slice(1).drop_columns(["observed_mz"]), target / "extra.feature.parquet")

        with caplog.at_level(logging.WARNING), qpx.open_dataset(str(target)) as ds:
            frame = ds.feature.to_df()

        assert len(frame) == table.num_rows
        assert frame["observed_mz"].isna().sum() == table.num_rows - 1
        assert "read from 2 files as one view" in caplog.text

    def test_validate_reports_an_empty_directory(self, tmp_path):
        with qpx.open_dataset(str(tmp_path)) as ds:
            assert ds.validate()["dataset"].errors[0].check == "no_structures"

    def test_validate_refuses_a_two_row_dataset_view(self, dataset_dir):
        path = next(dataset_dir.glob("*.dataset.parquet"))
        table = pq.read_table(path)
        pq.write_table(pa.concat_tables([table, table]), path)
        with qpx.open_dataset(str(dataset_dir)) as ds:
            assert [issue.check for issue in ds.validate()["dataset"].errors] == ["row_count"]


class TestSaveStructure:
    def _producer_dataset(self, tmp_path):
        """A dataset whose feature composite is not the schema's, with a psm linked to a feature."""
        root = tmp_path / "ds"
        root.mkdir()
        composite = ("peptidoform", "charge", "run_file_name")
        record = make_feature_record(sequence="PEPTIDEK", anchor_protein="P12345", run_file_name="run_a")
        with FeatureWriter(root / "study.feature.parquet", identity_composite=composite, creator="tool") as writer:
            writer.write_batch([record])
        return root, composite

    def test_round_trip_keeps_rows_ids_composite_and_prefix(self, tmp_path):
        root, composite = self._producer_dataset(tmp_path)
        with qpx.open_dataset(str(root)) as ds:
            before = ds.feature.to_arrow()
            path = ds.save_structure(before, "feature")
        assert path.name == "study.feature.parquet"
        assert sorted(p.name for p in root.iterdir()) == ["study.feature.parquet"]
        metadata = pq.read_schema(path).metadata
        assert metadata[b"identity_composite"] == ",".join(composite).encode()
        assert metadata[b"creator"] == b"tool"
        with qpx.open_dataset(str(root)) as ds:
            after = ds.feature.to_arrow()
        assert after["feature_id"].to_pylist() == before["feature_id"].to_pylist()
        assert after["cv_params"].to_pylist() == before["cv_params"].to_pylist()

    def test_pg_round_trip_with_null_nested_structs(self, dataset_dir):
        with qpx.open_dataset(str(dataset_dir)) as ds:
            table = ds.pg.to_arrow()
            # DuckDB returns a null struct with null children; a required child refused it.
            counts = pa.array([None] * table.num_rows, type=table.schema.field("feature_counts").type)
            table = table.set_column(table.schema.get_field_index("feature_counts"), "feature_counts", counts)
            path = ds.save_structure(table, "pg")
        assert pq.read_table(path).num_rows == table.num_rows

    @pytest.mark.parametrize("form", ["to_arrow", "to_df", "to_pylist"])
    def test_the_columns_that_a_merge_or_a_tool_added_are_kept(self, tmp_path, form):
        """In a table, a DataFrame and records."""
        added = {"source_dataset": "a", "x_mytool_note": "b"}
        with FeatureWriter(tmp_path / "study.feature.parquet", extra_columns=list(added)) as writer:
            writer.write_batch([{**make_feature_record(), **added}])
        with qpx.open_dataset(str(tmp_path)) as ds:
            rows = ds.feature.to_df() if form == "to_df" else ds.feature.to_arrow()
            path = ds.save_structure(rows.to_pylist() if form == "to_pylist" else rows, "feature")
        assert pq.read_table(path, columns=list(added)).to_pylist() == [added]

    def test_a_typo_key_raises(self, tmp_path):
        with PgWriter(tmp_path / "x.pg.parquet") as writer:
            with pytest.raises(ValueError, match=r"keys outside the schema: \['anchr_protein'\]"):
                writer.write_batch([{"anchr_protein": "P1"}] * writer._buffered.batch_size)

    def test_an_unwritable_value_names_column_and_row(self, tmp_path):
        record = make_feature_record(sequence="PEPTIDEK", anchor_protein="P12345", run_file_name="run_a")
        with pytest.raises(ValueError, match=r"column 'charge', row 1 of the batch, value 'two'"):
            with FeatureWriter(tmp_path / "x.feature.parquet") as writer:
                writer.write_batch([record, {**record, "charge": "two"}])

    def test_derive_ids_gives_the_id_the_writer_keeps(self, tmp_path):
        record = make_feature_record(sequence="PEPTIDEK", anchor_protein="P12345", run_file_name="run_a")
        composite = ("peptidoform", "charge", "run_file_name")
        schema = FeatureWriter(tmp_path / "unused.parquet", override_provided_ids=False)._relaxed_id_schema()
        table = pa.Table.from_pylist([{**record, "feature_id": None}], schema=schema)
        derived = FeatureWriter.derive_ids(table, identity_composite=composite)["feature_id"].to_pylist()
        with FeatureWriter(tmp_path / "a.feature.parquet", identity_composite=composite) as writer:
            writer.write_batch([record])
        assert pq.read_table(tmp_path / "a.feature.parquet")["feature_id"].to_pylist() == derived


def test_scan_format_violation_is_logged_at_close(tmp_path, caplog):
    record = make_psm_record(scan=[1, 2, 3])
    with caplog.at_level(logging.WARNING), PsmWriter(tmp_path / "x.psm.parquet", scan_format="scan") as writer:
        writer.write_batch([record])
    assert "violate scan_format='scan'" in caplog.text


def test_quantify_reads_a_partitioned_feature_directory(tmp_path):
    from qpx.cli.transform.quantify import _qpx_feature_to_peptide_df

    record = make_feature_record(sequence="PEPTIDEK", anchor_protein="P12345", run_file_name="0042")
    with FeatureWriter(tmp_path / "a.feature.parquet") as writer:
        writer.write_batch([record])
    FeatureWriter.write_partitioned(pq.read_table(tmp_path / "a.feature.parquet"), tmp_path / "feature")

    peptides = _qpx_feature_to_peptide_df(tmp_path / "feature")

    assert set(peptides["SampleID"].astype(str)) == set(
        _qpx_feature_to_peptide_df(tmp_path / "a.feature.parquet")["SampleID"].astype(str)
    )
    assert any("0042" in str(sample) for sample in peptides["SampleID"])


class TestWritePartitioned:
    def _table(self, tmp_path, runs=("run_a", "run_b")):
        composite = ("peptidoform", "charge", "run_file_name")
        path = tmp_path / "source.feature.parquet"
        records = [
            make_feature_record(sequence="PEPTIDEK", anchor_protein="P12345", run_file_name=run, charge=charge)
            for run in runs
            for charge in (2, 3)
        ]
        with FeatureWriter(path, identity_composite=composite) as writer:
            writer.write_batch(records)
        return pq.read_table(path)

    def test_keeps_ids_and_declares_the_source_composite(self, tmp_path):
        table = self._table(tmp_path)
        output = tmp_path / "feature"

        FeatureWriter.write_partitioned(table, output)

        written = sorted(pq.read_table(next(output.glob("run_file_name=run_a/*.parquet")))["feature_id"].to_pylist())
        assert set(written) <= set(table["feature_id"].to_pylist())
        metadata = pq.read_schema(next(output.rglob("*.parquet"))).metadata
        assert metadata[b"identity_composite"] == b"peptidoform,charge,run_file_name"
        assert metadata[b"file_type"] == b"feature_file"

    def test_a_partitioned_view_is_read_with_the_footer_of_its_files(self, tmp_path):
        """Validation, file_metadata and merge read the footer of the files in the directory, not the directory."""
        dataset = tmp_path / "hive"
        FeatureWriter.write_partitioned(self._table(tmp_path), dataset / "feature")
        with qpx.open_dataset(str(dataset)) as first, qpx.open_dataset(str(dataset)) as second:
            assert first.feature.file_metadata["identity_composite"] == "peptidoform,charge,run_file_name"
            issues = first.validate(["feature"], check_identity=True)["feature"].issues
            assert not [issue for issue in issues if issue.check == "stale_identity"]
            with qpx.DatasetCollection([first, second]) as collection:
                collection.merge(tmp_path / "merged", structures=["feature"], on_collision="namespace")
        footer = pq.read_metadata(tmp_path / "merged" / "merged.feature.parquet").metadata
        assert footer[b"identity_composite"] == b"peptidoform,charge,run_file_name"

    def test_second_write_refused_by_default(self, tmp_path):
        table = self._table(tmp_path)
        output = tmp_path / "feature"
        FeatureWriter.write_partitioned(table, output)
        with pytest.raises(FileExistsError, match="mode='append'"):
            FeatureWriter.write_partitioned(table, output)

    def test_append_keeps_earlier_rows_in_shared_partitions(self, tmp_path):
        table = self._table(tmp_path)
        output = tmp_path / "feature"

        FeatureWriter.write_partitioned(table.slice(0, 3), output)
        FeatureWriter.write_partitioned(table.slice(3), output, mode="append")

        rows = sum(pq.read_metadata(path).num_rows for path in output.rglob("*.parquet"))
        assert rows == table.num_rows

    def test_replace_partitions_keeps_the_others(self, tmp_path):
        table = self._table(tmp_path)
        output = tmp_path / "feature"
        FeatureWriter.write_partitioned(table, output)
        run_a = table.filter(pc.equal(table["run_file_name"], "run_a"))

        FeatureWriter.write_partitioned(run_a.slice(0, 1), output, mode="replace_partitions")

        assert pq.read_metadata(next(output.glob("run_file_name=run_a/*.parquet"))).num_rows == 1
        assert len(list(output.glob("run_file_name=run_a/*.parquet"))) == 1
        assert pq.read_metadata(next(output.glob("run_file_name=run_b/*.parquet"))).num_rows == 2

    @pytest.mark.parametrize("run", ["2024-01-15", "0042"])
    def test_run_names_stay_strings_when_read(self, tmp_path, run):
        table = self._table(tmp_path, runs=(run,))
        root = tmp_path / "ds"
        root.mkdir()
        FeatureWriter.write_partitioned(table, root / "feature")
        with qpx.open_dataset(str(root)) as ds:
            assert set(ds.feature.to_df()["run_file_name"]) == {run}

    @pytest.mark.parametrize("partitioned", [False, True])
    def test_a_folder_name_with_glob_characters_is_read_as_it_is(self, tmp_path, partitioned):
        """Opened and merged, "run [1]" gives its own rows and footer, not those of "run 1" beside it, which it matches as a glob."""
        for folder, run in (("run [1]", "run_a"), ("run 1", "run_b")):
            table = self._table(tmp_path, runs=(run,))
            if run == "run_b":
                table = table.replace_schema_metadata(None)
            if partitioned:
                FeatureWriter.write_partitioned(table, tmp_path / folder / "feature")
            else:
                (tmp_path / folder).mkdir()
                pq.write_table(table, tmp_path / folder / "x.feature.parquet")
        with qpx.open_dataset(str(tmp_path / "run [1]")) as dataset, qpx.DatasetCollection([dataset]) as collection:
            assert set(dataset.feature.to_df()["run_file_name"]) == {"run_a"}
            collection.merge(tmp_path / "merged", structures=["feature"])
        merged = pq.read_table(tmp_path / "merged" / "merged.feature.parquet")
        assert merged["run_file_name"].to_pylist() == ["run_a", "run_a"]
        assert merged.schema.metadata[b"identity_composite"] == b"peptidoform,charge,run_file_name"


def test_merge_warns_when_pg_quantities_differ(dataset_dir, tmp_path, caplog):
    def with_method(name, accession, method):
        target = _copy(dataset_dir, tmp_path, name, accession)
        path = next(target.glob("*.pg.parquet"))
        table = pq.read_table(path)
        index = table.schema.get_field_index("cv_params")
        field = table.schema.field(index)
        entry = [{"cv_name": "quantification_method", "cv_value": method}]
        pq.write_table(table.set_column(index, field, pa.array([entry] * table.num_rows, field.type)), path)
        return qpx.open_dataset(str(target))

    with (
        with_method("q1", "PXD000001", "PG.Quantity") as first,
        with_method("q2", "PXD000002", "PG.MaxLFQ") as second,
        qpx.DatasetCollection([first, second]) as coll,
        caplog.at_level(logging.WARNING, logger="qpx.core.dataset_merge"),
    ):
        coll.merge(tmp_path / "merged", structures=["pg"], on_collision="namespace")
    assert "PG.Quantity" in caplog.text
    assert "PG.MaxLFQ" in caplog.text
