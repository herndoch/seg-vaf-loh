"""
Runnable demonstration of `seg-vaf-loh` v0.4.3 (requires numpy, pandas, and installed seg-vaf-loh):
  1. Exact algebraic recovery under a diploid background (B = 2, L = 1)
  2. Structural WGD/aneuploidy bias (w_seg - W = 2 - B) at B = 3 and B = 4
  3. Exact recovery restored on valid unit-step WGD genomes when external baseline (`ploidy_col`) is supplied
  4. Strict v0.4.3 abstention (`NaN`) on non-unit multi-copy WGD deletion steps (`p_seg_ploidy_status != "valid"`)
"""
import numpy as np
import pandas as pd
from seg_vaf_loh import score_dataframe


def build_synthetic_case(sid: str, p: float, B: int, L: int, M: int, W: int):
    D = lambda x: 2.0 * (1.0 - p) + p * x
    C = M + W
    R_loc = D(C) / D(B)
    R_step = D(L) / D(B)
    vaf = (p * M) / D(C)
    segs = [
        {"GDC_Aliquot_ID": sid, "Chromosome": "chr1", "Start": 1, "End": 200_000_000, "Segment_Mean": 0.0},
        {"GDC_Aliquot_ID": sid, "Chromosome": "chr2", "Start": 1, "End": 40_000_000, "Segment_Mean": np.log2(R_step)},
        {"GDC_Aliquot_ID": sid, "Chromosome": "chr7", "Start": 110_000_000, "End": 120_000_000, "Segment_Mean": np.log2(R_loc)},
    ]
    tgt = {
        "sample_id": sid, "chrom": "chr7", "pos": 116_411_990,
        "vaf": vaf, "true_B": B, "true_M": M, "true_W": W,
    }
    return segs, tgt


def main():
    cases = [
        ("DIP_2to0_CNLOH", 0.50, 2, 1, 2, 0),
        ("DIP_3to0_GAINLOH", 0.50, 2, 1, 3, 0),
        ("DIP_1to1_RETAINED", 0.50, 2, 1, 1, 1),
        ("TRIP_1to1_BIASED", 0.50, 3, 2, 1, 1),
        ("WGD4_2to2_UNITSTEP", 0.50, 4, 3, 2, 2),
        ("WGD4_3to1_2COPY_ABSTAIN", 0.90, 4, 2, 3, 1),
    ]
    all_segs, all_tgts = [], []
    for args in cases:
        s, t = build_synthetic_case(*args)
        all_segs.extend(s)
        all_tgts.append(t)

    res = score_dataframe(pd.DataFrame(all_tgts), pd.DataFrame(all_segs), ploidy_col="true_B")
    cols = [
        "sample_id", "true_B", "true_M", "true_W",
        "wt_loss_sig", "allelic_imbalance_screen_flag",
        "p_seg", "w_seg", "w_seg_ploidy", "w_seg_ploidy_status",
    ]
    print(res[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
