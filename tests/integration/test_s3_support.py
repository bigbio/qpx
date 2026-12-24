"""S3 support tests; the datasets they read are on a local server."""

import contextlib
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, unquote, urlsplit

import pyarrow.parquet as pq
import pytest

from qpx import Dataset, DatasetCollection
from qpx.writers import FeatureWriter
from tests.conftest import make_feature_record


class _S3Handler(BaseHTTPRequestHandler):
    """The requests by which DuckDB reads an S3 bucket, a folder of the server's ``root``: listings, HEAD and ranged GET.

    The bucket ``denied`` refuses them.
    """

    protocol_version = "HTTP/1.1"
    disable_nagle_algorithm = True  # The body follows the headers at once, not after 40 ms.

    def log_message(self, *args):
        """Keep the requests out of the test output."""

    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        url = urlsplit(self.path)
        path, query = self.server.root / unquote(url.path).strip("/"), parse_qs(url.query)
        if url.path.startswith("/denied"):
            self._reply(403, b"")
        elif "list-type" in query and path.is_dir():
            keys = [file.relative_to(path) for file in sorted(path.rglob("*")) if file.is_file()]
            listed = "".join(f"<Contents><Key>{key}</Key></Contents>" for key in keys if str(key).startswith(query["prefix"][0]))
            self._reply(200, f"<ListBucketResult>{listed}</ListBucketResult>".encode())
        elif not path.is_file():
            self._reply(404, b"")
        elif "Range" in self.headers:
            first, last = map(int, self.headers["Range"].removeprefix("bytes=").split("-"))
            size = path.stat().st_size
            self._reply(206, path.read_bytes()[first : last + 1], {"Content-Range": f"bytes {first}-{last}/{size}"})
        else:
            self._reply(200, path.read_bytes())

    def _reply(self, status, body, headers=None):
        self.send_response(status)
        for name, value in {"Content-Length": str(len(body)), "Accept-Ranges": "bytes", **(headers or {})}.items():
            self.send_header(name, value)
        self.end_headers()
        if self.command == "GET":
            self.wfile.write(body)


@contextlib.contextmanager
def _s3_server(root):
    """The configuration of an S3 server whose buckets are the folders of *root*."""
    with ThreadingHTTPServer(("127.0.0.1", 0), _S3Handler) as server:
        server.root = root
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            yield {"endpoint": f"127.0.0.1:{server.server_port}", "use_ssl": False, "anonymous": True}
        finally:
            server.shutdown()


@pytest.fixture
def s3(tmp_path):
    """The configuration of an S3 server whose buckets are the folders of ``tmp_path``."""
    with _s3_server(tmp_path) as config:
        yield config


class TestS3EngineConfig:
    def test_httpfs_setup_with_credentials(self):
        from qpx.core.engine import DuckDBEngine

        engine = DuckDBEngine(
            s3_config={
                "region": "us-east-1",
                "access_key_id": "test_key",
                "secret_access_key": "test_secret",
            }
        )
        # Verify httpfs is loaded
        result = engine.execute("SELECT * FROM duckdb_extensions() WHERE extension_name = 'httpfs' AND loaded = true").fetchone()
        assert result is not None
        engine.close()

    def test_no_httpfs_by_default(self):
        from qpx.core.engine import DuckDBEngine

        engine = DuckDBEngine()
        # httpfs should NOT be loaded by default
        result = engine.execute("SELECT * FROM duckdb_extensions() WHERE extension_name = 'httpfs' AND loaded = true").fetchone()
        assert result is None
        engine.close()

    def test_anonymous_s3_config(self):
        from qpx.core.engine import DuckDBEngine

        engine = DuckDBEngine(s3_config={"region": "us-east-1", "anonymous": True})
        result = engine.execute("SELECT * FROM duckdb_extensions() WHERE extension_name = 'httpfs' AND loaded = true").fetchone()
        assert result is not None
        # Cursors, which stream query rows, see the S3 settings too.
        setting = "SELECT current_setting('s3_region'), current_setting('s3_url_style')"
        assert engine.connection.cursor().execute(setting).fetchall() == [("us-east-1", "path")]
        engine.close()

    def test_s3_with_custom_endpoint(self):
        from qpx.core.engine import DuckDBEngine

        engine = DuckDBEngine(
            s3_config={
                "region": "us-east-1",
                "endpoint": "minio.example.com:9000",
                "access_key_id": "minioadmin",
                "secret_access_key": "minioadmin",
            }
        )
        result = engine.execute("SELECT * FROM duckdb_extensions() WHERE extension_name = 'httpfs' AND loaded = true").fetchone()
        assert result is not None
        engine.close()

    def test_s3_plain_http_endpoint_with_path_style(self):
        from qpx.core.engine import DuckDBEngine

        engine = DuckDBEngine(s3_config={"endpoint": "127.0.0.1:9000", "use_ssl": False, "url_style": "path"})
        setting = "SELECT current_setting('s3_endpoint'), current_setting('s3_use_ssl'), current_setting('s3_url_style')"
        assert engine.connection.cursor().execute(setting).fetchall() == [("127.0.0.1:9000", False, "path")]
        engine.close()


class TestS3DatasetDetection:
    @staticmethod
    def _s3_dataset(monkeypatch):
        """Open an S3 path without network access: discovery would list the bucket."""
        monkeypatch.setattr(Dataset, "_discover_s3", lambda self, requested: None)
        return Dataset("s3://bucket/dataset/")

    def test_is_s3_flag_set(self, monkeypatch):
        ds = self._s3_dataset(monkeypatch)
        assert ds._is_s3 is True
        ds.close()

    def test_local_path_not_s3(self, tmp_path):
        import qpx

        ds = qpx.open_dataset(str(tmp_path))
        assert ds._is_s3 is False
        ds.close()

    def test_a_collection_reads_s3_as_its_datasets_do(self, monkeypatch):
        """Its own engine takes their configuration, and one engine cannot take two."""
        monkeypatch.setattr(Dataset, "_discover_s3", lambda self, requested: None)
        config = {"endpoint": "127.0.0.1:9000", "use_ssl": False}
        one, two = (Dataset(f"s3://bucket/{name}/", s3_config=config) for name in ("one", "two"))
        config["endpoint"] = "127.0.0.1:9001"  # The next dataset may be opened with the dict of the last, changed.
        others = [Dataset("s3://bucket/two/", s3_config=other) for other in (config, None)]
        with DatasetCollection([one, two]) as collection:
            setting = "SELECT current_setting('s3_endpoint'), current_setting('s3_use_ssl')"
            assert collection.sql(setting).fetchall() == [("127.0.0.1:9000", False)]
        for other in others:
            with pytest.raises(ValueError, match="the same s3_config"):
                DatasetCollection([one, other])

    def test_s3_path_is_string(self, monkeypatch):
        """S3 paths should stay as strings, not become Path objects."""
        ds = self._s3_dataset(monkeypatch)
        assert isinstance(ds.path, str)
        ds.close()


def test_datasets_are_read_and_merged(tmp_path, s3):
    """A folder and a file prefix with glob characters stand for themselves, and a merge reads the footer of every file."""
    for name, run, version in (
        ("run [1]/x[1]", "a", b"1.4"),
        ("run [1]/x1", "sibling file", b"1.5"),
        ("run 1/x[1]", "sibling folder", b"1.5"),
        ("other/x", "b", b"1.5"),
    ):
        path = tmp_path / "bucket" / f"{name}.feature.parquet"
        path.parent.mkdir(parents=True, exist_ok=True)
        with FeatureWriter(path) as writer:
            writer.write_batch([make_feature_record(run_file_name=run)])
        table = pq.read_table(path)
        pq.write_table(table.replace_schema_metadata(table.schema.metadata | {b"qpx_version": version}), path)
    one = Dataset("s3://bucket/run [1]/", structures=["feature"], file_prefix="x[1]", s3_config=s3)
    other = Dataset("s3://bucket/other/", structures=["feature"], s3_config=s3)
    with DatasetCollection([one, other]) as collection:
        collection.merge(tmp_path / "merged")
    merged = [pq.read_table(path) for path in sorted((tmp_path / "merged").glob("*.feature.parquet"))]
    footers = [table.schema.metadata.get(b"qpx.unique_definition") for table in merged]
    assert [table["run_file_name"].to_pylist() for table in merged] == [["a"], ["b"]]
    assert footers == [b"1.3", None]


def test_a_dataset_is_read_from_its_own_server(tmp_path):
    """The servers have one bucket and key; DuckDB 1.5.0 read about one such dataset in four from the server before."""
    names = ["first", "second"]
    for name in names:
        with FeatureWriter(tmp_path / name / "bucket" / "dataset" / "x.feature.parquet") as writer:
            writer.write_batch([make_feature_record(run_file_name=name)])
    read = []
    with _s3_server(tmp_path / "first") as first, _s3_server(tmp_path / "second") as second:
        for server in [first, second] * 20:
            with Dataset("s3://bucket/dataset/", structures=["feature"], s3_config=server) as dataset:
                read += [run for (run,) in dataset.sql("SELECT run_file_name FROM feature").fetchall()]
    assert read == names * 20


@pytest.mark.parametrize(
    ("bucket", "prefix", "error"),
    [
        ("bucket", None, None),
        ("bucket", "x", None),
        ("bucket", "x[1]", None),
        ("denied", None, 403),
        ("denied", "x", 403),
        ("other", None, 404),
        ("other", "x[1]", 404),
    ],
)
def test_a_view_that_cannot_be_read_is_not_taken_for_one_that_is_missing(tmp_path, s3, bucket, prefix, error):
    """DuckDB raises an IOException for both; the view that the dataset does not have is not reported."""
    (tmp_path / "bucket").mkdir()
    with Dataset(f"s3://{bucket}/dataset/", structures=["feature"], file_prefix=prefix, s3_config=s3) as dataset:
        assert not dataset.available_structures
        reasons = dataset.skipped_structures
        assert list(reasons) == (["feature"] if error else [])
        assert all(f"HTTP {error}" in reason for reason in reasons.values())
