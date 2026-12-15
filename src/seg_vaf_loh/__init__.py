"""BAF-free, BAM-free locus-level LOH inference from summary .seg and MAF files."""

from .core import (
    compute_wt_loss_metrics,
    extract_seg_features,
    infer_loh_from_files,
    strip_germline_band,
)

__version__ = "0.1.0"
__all__ = [
    "extract_seg_features",
    "compute_wt_loss_metrics",
    "strip_germline_band",
    "infer_loh_from_files",
    "__version__",
]
