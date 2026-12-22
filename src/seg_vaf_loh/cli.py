"""Command-line interface for seg-vaf-loh."""

from __future__ import annotations

import argparse
import sys
import pandas as pd
from . import __version__
from .core import audit_seg_scale, infer_loh_from_files


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="seg-vaf-loh",
        description=(
            "Exploratory summary-data allelic-imbalance screening scores (wt_loss_sig and "
            "abstention-guarded w_seg) from continuous .seg and somatic VAF tables."
        ),
    )
    p.add_argument("--seg", required=True, help="Path to CBS/cBioPortal/GENIE/GDC continuous log2 .seg file.")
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
    p.add_argument(
        "--screen-sig-thresh",
        type=float,
        default=0.60,
        help="Allelic-imbalance screening threshold on wt_loss_sig (default: 0.60; crossed by WGD 3:1/4:1 retained-WT loci at high purity).",
    )
    p.add_argument(
        "--loss-step-min",
        type=float,
        default=-1.00,
        help="Lower dlog2 bound for >=5 Mb autosomal deletion steps (default: -1.00, exact diploid unit-loss lower bound).",
    )
    p.add_argument(
        "--loss-step-max",
        type=float,
        default=-0.15,
        help="Upper dlog2 bound for >=5 Mb autosomal deletion steps (default: -0.15).",
    )
    p.add_argument(
        "--loss-step-quantile",
        type=float,
        default=0.50,
        help="Length-weighted quantile across eligible deletion steps (default: 0.50 median).",
    )
    p.add_argument(
        "--allow-zero-vaf",
        action="store_true",
        help="Allow vaf == 0.0 to be scored instead of setting NaN + zero_vaf_flag (default: False).",
    )
    p.add_argument(
        "--check-seg-qc",
        action="store_true",
        help="Run audit_seg_scale() on --seg before scoring and fail fast if continuous log2 scale QC fails.",
    )
    p.add_argument("--ploidy-col", default=None, help="Optional autosomal length-weighted median copy number (B) column in --targets for abstention-guarded unit-step ploidy adjustment.")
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
    if args.check_seg_qc:
        seg_qc_df = pd.read_csv(args.seg, sep="\t", comment="#", low_memory=False)
        qc = audit_seg_scale(seg_qc_df)
        print(f"[seg-vaf-loh v{__version__}] .seg QC: pass={qc['qc_pass']} status={qc['qc_status']} "
              f"(n_auto={qc['n_autosomal_rows']}, uniq={qc['n_unique_values']}, med={qc['median_seg_mean']}, min={qc['min_seg_mean']})")
        if not qc["qc_pass"]:
            return 2

    scored = infer_loh_from_files(
        seg_path=args.seg,
        targets_path=args.targets,
        output_path=args.out,
        targets_sep="," if args.targets_csv else "\t",
        w_thresh=args.w_thresh,
        screen_sig_thresh=args.screen_sig_thresh,
        ploidy_col=args.ploidy_col,
        external_purity_col=args.purity_col,
        external_purity_scale=args.purity_scale,
        overlap_policy=args.overlap_policy,
        loss_step_bounds=(args.loss_step_min, args.loss_step_max),
        loss_step_quantile=args.loss_step_quantile,
        allow_zero_vaf=args.allow_zero_vaf,
    )
    n_tot = len(scored)
    n_sig = int(scored["wt_loss_sig"].notna().sum())
    n_scr = int(scored["allelic_imbalance_screen_flag"].sum()) if "allelic_imbalance_screen_flag" in scored.columns else 0
    n_gain = int(scored["segment_gain_flag"].sum()) if "segment_gain_flag" in scored.columns else 0
    n_zv = int(scored["zero_vaf_flag"].sum()) if "zero_vaf_flag" in scored.columns else 0
    n_wseg = int(scored["w_seg"].notna().sum()) if "w_seg" in scored.columns else 0
    n_abstain = int((scored["w_seg_status"] == "abstain_exceeds_diploid_unit_limit").sum()) if "w_seg_status" in scored.columns else 0
    n_flag = int((scored["exploratory_wseg_flag"] == 1).sum()) if "exploratory_wseg_flag" in scored.columns else 0
    n_ov = int(scored["overlapping_seg_flag"].sum()) if "overlapping_seg_flag" in scored.columns else 0
    print(
        f"[seg-vaf-loh v{__version__}] Scored {n_tot} rows | wt_loss_sig: {n_sig} | "
        f"screen_flag (sig>={args.screen_sig_thresh:.2f}): {n_scr} | seg_gain: {n_gain} | "
        f"zero_vaf_rejected: {n_zv} | w_seg: {n_wseg} (abstain_deep: {n_abstain}, <= {args.w_thresh:.2f}: {n_flag}) | "
        f"overlapping segs: {n_ov} -> {args.out}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
