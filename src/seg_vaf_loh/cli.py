"""Command-line interface for seg-vaf-loh."""

from __future__ import annotations

import argparse
import sys
from .core import infer_loh_from_files


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="seg-vaf-loh",
        description="BAF-free, BAM-free locus-level LOH inference from summary .seg and MAF/variant tables.",
    )
    p.add_argument("--seg", required=True, help="Path to CBS/cBioPortal/GENIE continuous .seg file.")
    p.add_argument(
        "--targets",
        required=True,
        help="Path to TSV/CSV of target somatic mutations (sample_id/Tumor_Sample_Barcode, chrom/Chromosome, pos/Start_Position, vaf or read counts).",
    )
    p.add_argument("--out", required=True, help="Output TSV or CSV path.")
    p.add_argument("--w-thresh", type=float, default=0.50, help="Pre-frozen w_seg threshold for calling LOH (default: 0.50).")
    p.add_argument("--purity-col", default=None, help="Optional external/pathology purity column name in --targets.")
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
        external_purity_col=args.purity_col,
    )
    n_tot = len(scored)
    n_sig = int(scored["wt_loss_sig"].notna().sum())
    n_wseg = int(scored["w_seg"].notna().sum()) if "w_seg" in scored.columns else 0
    n_loh = int((scored["loh_call_wseg"] == 1).sum()) if "loh_call_wseg" in scored.columns else 0
    print(
        f"[seg-vaf-loh] Scored {n_tot} rows | wt_loss_sig evaluable: {n_sig} | "
        f"w_seg evaluable: {n_wseg} | w_seg <= {args.w_thresh:.2f} LOH calls: {n_loh} -> {args.out}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
