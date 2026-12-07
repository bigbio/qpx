"""QPX — quantitative proteomics data format library."""

from __future__ import annotations

import os
import sys

# OpenBLAS, which numpy bundles, starts a thread per CPU when it loads, and each thread spins for about 0.1 s
# before it sleeps: about 1.6 s of CPU time in every qpxc run on 24 CPUs. qpxc keeps OpenBLAS to one thread
# except in transform quantify, which runs BLAS through mokume; programs that import qpx keep their BLAS threads.
# OpenBLAS reads it when it loads, so it is set before the imports below load numpy (a module-level dunder may
# precede them); a value already set wins.
__openblas_num_threads__ = (
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    if os.path.basename(sys.argv[0]).removesuffix(".exe") == "qpxc" and sys.argv[1:3] != ["transform", "quantify"]
    else None
)

# --- Views ---
from qpx import views
from qpx._version import __version__

# --- Collections ---
from qpx.collection import DatasetCollection

# --- Data structure classes ---
from qpx.core.data.feature import Feature
from qpx.core.data.fragment import Fragment
from qpx.core.data.mz import MzSpectra
from qpx.core.data.pepmap import PepMap
from qpx.core.data.pg import PG
from qpx.core.data.protein import Protein
from qpx.core.data.proteoform import Proteoform
from qpx.core.data.proteoform_composition import ProteoformComposition
from qpx.core.data.prsm import Prsm
from qpx.core.data.psm import PSM
from qpx.core.data.run import Run
from qpx.core.data.sample import Sample

# --- Validation ---
from qpx.core.data.schema import ValidationIssue, ValidationResult
from qpx.core.data.site import Site
from qpx.core.data.xic import Xic
from qpx.dataset import Dataset
from qpx.writers.dataset import DatasetWriter

# --- Writing ---
from qpx.writers.feature import FeatureWriter
from qpx.writers.fragment import FragmentWriter
from qpx.writers.mz import MzWriter
from qpx.writers.ontology import OntologyWriter
from qpx.writers.pepmap import PepMapWriter
from qpx.writers.pg import PgWriter
from qpx.writers.protein import ProteinWriter
from qpx.writers.proteoform import ProteoformWriter
from qpx.writers.proteoform_composition import ProteoformCompositionWriter
from qpx.writers.provenance import ProvenanceWriter
from qpx.writers.prsm import PrsmWriter
from qpx.writers.psm import PsmWriter
from qpx.writers.run import RunWriter
from qpx.writers.sample import SampleWriter
from qpx.writers.site import SiteWriter
from qpx.writers.xic import XicWriter

__all__ = [
    "views",
    "__version__",
    "DatasetCollection",
    "Feature",
    "MzSpectra",
    "PepMap",
    "PG",
    "Fragment",
    "Protein",
    "Proteoform",
    "Prsm",
    "ProteoformComposition",
    "PSM",
    "Run",
    "Sample",
    "Site",
    "Xic",
    "ValidationIssue",
    "ValidationResult",
    "Dataset",
    "DatasetWriter",
    "FeatureWriter",
    "MzWriter",
    "OntologyWriter",
    "PepMapWriter",
    "PgWriter",
    "FragmentWriter",
    "ProteinWriter",
    "ProteoformWriter",
    "PrsmWriter",
    "ProteoformCompositionWriter",
    "ProvenanceWriter",
    "PsmWriter",
    "RunWriter",
    "SampleWriter",
    "SiteWriter",
    "XicWriter",
    "open_dataset",
    "read_feature",
    "read_psm",
    "read_pg",
    "read_mz",
    "read_sample",
    "read_run",
    "read_pepmap",
    "read_site",
    "read_proteoform",
    "read_prsm",
    "read_proteoform_composition",
    "read_xic",
    "read_protein",
    "read_fragment",
]

# --- Reading (data structures) ---


def open_dataset(path: str, structures: list[str] | None = None, **kwargs) -> Dataset:
    """Open a QPX dataset directory."""
    return Dataset(path, structures=structures, **kwargs)


def read_feature(path: str, **kwargs):
    """Open a single feature.parquet file as a standalone data structure."""
    return Feature.from_file(path, **kwargs)


def read_psm(path: str, **kwargs):
    """Open a single psm.parquet file."""
    return PSM.from_file(path, **kwargs)


def read_pg(path: str, **kwargs):
    """Open a single pg.parquet file."""
    return PG.from_file(path, **kwargs)


def read_mz(path: str, **kwargs):
    """Open a single mz.parquet file."""
    return MzSpectra.from_file(path, **kwargs)


def read_sample(path: str, **kwargs):
    """Open a single sample.parquet file."""
    return Sample.from_file(path, **kwargs)


def read_run(path: str, **kwargs):
    """Open a single run.parquet file."""
    return Run.from_file(path, **kwargs)


def read_pepmap(path: str, **kwargs):
    """Open a single pepmap.parquet file."""
    return PepMap.from_file(path, **kwargs)


def read_site(path: str, **kwargs):
    """Open a single site.parquet file."""
    return Site.from_file(path, **kwargs)


def read_proteoform(path: str, **kwargs):
    """Open a single proteoform.parquet file."""
    return Proteoform.from_file(path, **kwargs)


def read_prsm(path: str, **kwargs):
    """Open a single prsm.parquet file (top-down proteoform-spectrum matches)."""
    return Prsm.from_file(path, **kwargs)


def read_proteoform_composition(path: str, **kwargs):
    """Open a single proteoform_composition.parquet file (top-down proteoforms)."""
    return ProteoformComposition.from_file(path, **kwargs)


def read_xic(path: str, **kwargs):
    """Open a single xic.parquet file."""
    return Xic.from_file(path, **kwargs)


def read_protein(path: str, **kwargs):
    """Open a single protein.parquet file."""
    return Protein.from_file(path, **kwargs)


def read_fragment(path: str, **kwargs):
    """Open a single fragment.parquet file."""
    return Fragment.from_file(path, **kwargs)
