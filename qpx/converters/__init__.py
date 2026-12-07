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
    from qpx.converters.mzidentml.converter import MzIdentMLConverter  # noqa: F401
    from qpx.converters.mzidentml.psm_adapter import MzIdentMLPsmAdapter  # noqa: F401
    from qpx.converters.mzidentml.topdown import MzIdentMLTopDownConverter  # noqa: F401
    from qpx.converters.openms_consensus.converter import OpenMSConsensusConverter  # noqa: F401
    from qpx.converters.orchestrator import BaseOrchestrator, build_dataset_record  # noqa: F401
    from qpx.converters.proteome_discoverer import ProteomeDiscovererConverter  # noqa: F401
    from qpx.converters.quantms_msstats.converter import QuantmsMsstatsConverter  # noqa: F401
    from qpx.converters.quantms_msstats.feature_adapter import QuantmsMsstatsFeatureAdapter  # noqa: F401
    from qpx.converters.sdrf import SdrfConverter  # noqa: F401
    from qpx.converters.spectronaut.converter import SpectronautConverter  # noqa: F401
    from qpx.converters.spectronaut.feature_adapter import SpectronautFeatureAdapter  # noqa: F401
    from qpx.converters.spectronaut.pg_adapter import SpectronautPgAdapter  # noqa: F401
    from qpx.converters.toppic.converter import ToppicConverter  # noqa: F401

# Each export and the import of its module.
_EXPORTS = {
    "BaseConverter": lambda: import_module("qpx.converters.base"),
    "CdapConverter": lambda: import_module("qpx.converters.cdap.converter"),
    "CdapFeatureAdapter": lambda: import_module("qpx.converters.cdap.feature_adapter"),
    "CdapPgAdapter": lambda: import_module("qpx.converters.cdap.pg_adapter"),
    "CdapPsmAdapter": lambda: import_module("qpx.converters.cdap.psm_adapter"),
    "DiaNNConverter": lambda: import_module("qpx.converters.diann.converter"),
    "DiannFeatureAdapter": lambda: import_module("qpx.converters.diann.feature_adapter"),
    "DiannPgAdapter": lambda: import_module("qpx.converters.diann.pg_adapter"),
    "FragPipeConverter": lambda: import_module("qpx.converters.fragpipe.converter"),
    "FragPipeFeatureAdapter": lambda: import_module("qpx.converters.fragpipe.feature_adapter"),
    "FragPipePgAdapter": lambda: import_module("qpx.converters.fragpipe.pg_adapter"),
    "FragPipePsmAdapter": lambda: import_module("qpx.converters.fragpipe.psm_adapter"),
    "MaxQuantConverter": lambda: import_module("qpx.converters.maxquant.converter"),
    "MaxQuantFeatureAdapter": lambda: import_module("qpx.converters.maxquant.feature_adapter"),
    "MaxQuantPgAdapter": lambda: import_module("qpx.converters.maxquant.pg_adapter"),
    "MaxQuantPsmAdapter": lambda: import_module("qpx.converters.maxquant.psm_adapter"),
    "MzIdentMLConverter": lambda: import_module("qpx.converters.mzidentml.converter"),
    "MzIdentMLPsmAdapter": lambda: import_module("qpx.converters.mzidentml.psm_adapter"),
    "MzIdentMLTopDownConverter": lambda: import_module("qpx.converters.mzidentml.topdown"),
    "OpenMSConsensusConverter": lambda: import_module("qpx.converters.openms_consensus.converter"),
    "BaseOrchestrator": lambda: import_module("qpx.converters.orchestrator"),
    "build_dataset_record": lambda: import_module("qpx.converters.orchestrator"),
    "ProteomeDiscovererConverter": lambda: import_module("qpx.converters.proteome_discoverer"),
    "QuantmsMsstatsConverter": lambda: import_module("qpx.converters.quantms_msstats.converter"),
    "QuantmsMsstatsFeatureAdapter": lambda: import_module("qpx.converters.quantms_msstats.feature_adapter"),
    "SdrfConverter": lambda: import_module("qpx.converters.sdrf"),
    "SpectronautConverter": lambda: import_module("qpx.converters.spectronaut.converter"),
    "SpectronautFeatureAdapter": lambda: import_module("qpx.converters.spectronaut.feature_adapter"),
    "SpectronautPgAdapter": lambda: import_module("qpx.converters.spectronaut.pg_adapter"),
    "ToppicConverter": lambda: import_module("qpx.converters.toppic.converter"),
}
__all__ = list(_EXPORTS)


def __getattr__(name):
    if name not in _EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    return getattr(_EXPORTS[name](), name)
