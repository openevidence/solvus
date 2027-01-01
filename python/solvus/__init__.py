"""SOLVUS: joint somatic cancer variant, CNV/ploidy/WGD, CCF, duplex ctDNA, and scCNV caller."""
from __future__ import annotations

try:
    from solvus import _core, _twin
except ImportError:
    import pysam as _pysam_preload  # noqa: F401
    from solvus import _core, _twin
from solvus._pbx import PbxError, PbxReader, is_pbx_source, read_pbx
from solvus.ploidy import infer_cnv_ploidy
from solvus.sccnv import call_sc_cnv, call_sc_cnv_pbx, load_pbx_sccnv
from solvus.somatic import call_somatic

__version__ = "0.17.0"
__all__ = [
    "__version__",
    "call_somatic",
    "infer_cnv_ploidy",
    "call_sc_cnv",
    "call_sc_cnv_pbx",
    "load_pbx_sccnv",
    "PbxReader",
    "PbxError",
    "is_pbx_source",
    "read_pbx",
    "_twin",
    "_core",
]
