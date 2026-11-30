"""QPX converter layer -- tool-specific adapters that produce QPX Parquet files.

Each converter:
    1. Creates its own DuckDB connection (NOT shared with Dataset)
    2. Loads tool output into DuckDB
    3. Transforms via SQL into QPX schema
    4. Pipes results into a Writer (FeatureWriter, PsmWriter, PgWriter, etc.)

A converter is imported when first named here, so a command loads only the converter it runs.
"""

from importlib import import_module
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    # For type checkers and linters; at run time each export is imported when first named.
    from qpx.converters.base import BaseConverter  # noqa: F401
    from qpx.converters.cdap.converter import CdapConverter  # noqa: F401
    from qpx.converters.cdap.feature_adapter import CdapFeatureAdapter  # noqa: F401
    from qpx.converters.cdap.pg_adapter import CdapPgAdapter  # noqa: F401
    from qpx.converters.cdap.psm_adapter import CdapPsmAdapter  # noqa: F401
    from qpx.converters.diann.converter import DiaNNConverter  # noqa: F401
    from qpx.converters.diann.feature_adapter import DiannFeatureAdapter  # noqa: F401
    from qpx.converters.diann.pg_adapter import DiannPgAdapter  # noqa: F401
    from qpx.converters.fragpipe.converter import FragPipeConverter  # noqa: F401
    from qpx.converters.fragpipe.feature_adapter import FragPipeFeatureAdapter  # noqa: F401
    from qpx.converters.fragpipe.pg_adapter import FragPipePgAdapter  # noqa: F401
    from qpx.converters.fragpipe.psm_adapter import FragPipePsmAdapter  # noqa: F401
    from qpx.converters.maxquant.converter import MaxQuantConverter  # noqa: F401
    from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter  # noqa: F401
    from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter  # noqa: F401
    from qpx.converters.maxquant.psm_adapter import MaxQuantPsmAdapter  # noqa: F401
    from qpx.converters.mzidentml.psm_adapter import MzIdentMLPsmAdapter  # noqa: F401
    from qpx.converters.orchestrator import BaseOrchestrator, build_dataset_record  # noqa: F401
    from qpx.converters.proteome_discoverer import ProteomeDiscovererConverter  # noqa: F401
    from qpx.converters.quantms_msstats.converter import QuantmsMsstatsConverter  # noqa: F401
    from qpx.converters.quantms_msstats.feature_adapter import QuantmsMsstatsFeatureAdapter  # noqa: F401
    from qpx.converters.sdrf import SdrfConverter  # noqa: F401
    from qpx.converters.spectronaut.converter import SpectronautConverter  # noqa: F401
    from qpx.converters.spectronaut.feature_adapter import SpectronautFeatureAdapter  # noqa: F401
    from qpx.converters.spectronaut.pg_adapter import SpectronautPgAdapter  # noqa: F401

_EXPORTS = {
    "BaseConverter": "qpx.converters.base",
    "CdapConverter": "qpx.converters.cdap.converter",
    "CdapFeatureAdapter": "qpx.converters.cdap.feature_adapter",
    "CdapPgAdapter": "qpx.converters.cdap.pg_adapter",
    "CdapPsmAdapter": "qpx.converters.cdap.psm_adapter",
    "DiaNNConverter": "qpx.converters.diann.converter",
    "DiannFeatureAdapter": "qpx.converters.diann.feature_adapter",
    "DiannPgAdapter": "qpx.converters.diann.pg_adapter",
    "FragPipeConverter": "qpx.converters.fragpipe.converter",
    "FragPipeFeatureAdapter": "qpx.converters.fragpipe.feature_adapter",
    "FragPipePgAdapter": "qpx.converters.fragpipe.pg_adapter",
    "FragPipePsmAdapter": "qpx.converters.fragpipe.psm_adapter",
    "MaxQuantConverter": "qpx.converters.maxquant.converter",
    "MaxQuantFeatureAdapter": "qpx.converters.maxquant.feature_adapter",
    "MaxQuantPgAdapter": "qpx.converters.maxquant.pg_adapter",
    "MaxQuantPsmAdapter": "qpx.converters.maxquant.psm_adapter",
    "MzIdentMLPsmAdapter": "qpx.converters.mzidentml.psm_adapter",
    "BaseOrchestrator": "qpx.converters.orchestrator",
    "build_dataset_record": "qpx.converters.orchestrator",
    "ProteomeDiscovererConverter": "qpx.converters.proteome_discoverer",
    "QuantmsMsstatsConverter": "qpx.converters.quantms_msstats.converter",
    "QuantmsMsstatsFeatureAdapter": "qpx.converters.quantms_msstats.feature_adapter",
    "SdrfConverter": "qpx.converters.sdrf",
    "SpectronautConverter": "qpx.converters.spectronaut.converter",
    "SpectronautFeatureAdapter": "qpx.converters.spectronaut.feature_adapter",
    "SpectronautPgAdapter": "qpx.converters.spectronaut.pg_adapter",
}
__all__ = list(_EXPORTS)


def __getattr__(name):
    if name not in _EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    return getattr(import_module(_EXPORTS[name]), name)
