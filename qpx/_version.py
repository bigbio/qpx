from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("qpx")
except PackageNotFoundError:
    # A source tree that was never installed has no version of its own.
    __version__ = "0+unknown"
