"""SOLVUS: joint somatic cancer variant, CNV/ploidy/WGD, CCF, duplex ctDNA, and scCNV caller."""
from __future__ import annotations

from solvus import _core, _twin
from solvus.ploidy import infer_cnv_ploidy
from solvus.sccnv import call_sc_cnv
from solvus.somatic import call_somatic

__version__ = "0.9.0"
__all__ = [
    "__version__",
    "call_somatic",
    "infer_cnv_ploidy",
    "call_sc_cnv",
    "_twin",
    "_core",
]
