"""Command-line interface for seg-vaf-loh."""

from __future__ import annotations

import argparse
import sys
from . import __version__
from .core import infer_loh_from_files


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="seg-vaf-loh",
        description=(
            "Exploratory summary-data LOH ranking scores (wt_loss_sig and conditional w_seg) "
            "from continuous .seg and somatic VAF tables."
        ),
    )
    p.add_argument("--seg", required=True, help="Path to CBS/cBioPortal/GENIE/GDC continuous .seg file.")
    p.add_argument(
        "--targets",
        required=True,
        help="Path to TSV/CSV of target somatic mutations (sample_id/Tumor_Sample_Barcode, chrom/Chromosome, pos/Start_Position, vaf or read counts).",
    )
    p.add_argument("--out", required=True, help="Output TSV or CSV path.")
    p.add_argument(
        "--w-thresh",
        type=float,
        default=0.50,
        help="Exploratory threshold for exploratory_wseg_flag (default: 0.50; NOT a calibrated prevalence cutoff).",
    )
    p.add_argument("--ploidy-col", default=None, help="Optional autosomal length-weighted median copy number (B) column in --targets for unit-step ploidy adjustment.")
    p.add_argument("--purity-col", default=None, help="Optional external purity column name in --targets.")
    p.add_argument(
        "--purity-scale",
        choices=["fraction", "percent"],
        default="fraction",
        help="Explicit unit scale for --purity-col ('fraction' in (0,1] or 'percent' in (0,100]; default: fraction).",
    )
    p.add_argument(
        "--overlap-policy",
        choices=["narrowest", "nan", "error"],
        default="narrowest",
        help="How to handle overlapping segments at target position (default: narrowest).",
    )
    p.add_argument("--targets-csv", action="store_true", help="Set if --targets is comma-delimited instead of tab-delimited.")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    scored = infer_loh_from_files(
        seg_path=args.seg,
        targets_path=args.targets,
        output_path=args.out,
        targets_sep="," if args.targets_csv else "\t",
        w_thresh=args.w_thresh,
        ploidy_col=args.ploidy_col,
        external_purity_col=args.purity_col,
        external_purity_scale=args.purity_scale,
        overlap_policy=args.overlap_policy,
    )
    n_tot = len(scored)
    n_sig = int(scored["wt_loss_sig"].notna().sum())
    n_wseg = int(scored["w_seg"].notna().sum()) if "w_seg" in scored.columns else 0
    n_flag = int((scored["exploratory_wseg_flag"] == 1).sum()) if "exploratory_wseg_flag" in scored.columns else 0
    n_ov = int(scored["overlapping_seg_flag"].sum()) if "overlapping_seg_flag" in scored.columns else 0
    print(
        f"[seg-vaf-loh v{__version__}] Scored {n_tot} rows | wt_loss_sig: {n_sig} | "
        f"w_seg: {n_wseg} | exploratory w_seg <= {args.w_thresh:.2f} flags: {n_flag} | "
        f"overlapping segs: {n_ov} -> {args.out}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
