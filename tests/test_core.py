"""Comprehensive unit, WGD-bias, ploidy-recovery, edge-case, and CLI tests for seg_vaf_loh (v0.3.0)."""

import math
import os
import tempfile
import unittest
import numpy as np
import pandas as pd

from seg_vaf_loh import (
    compute_wt_loss_metrics,
    extract_seg_features,
    infer_loh_from_files,
    score_dataframe,
    strip_germline_band,
)
from seg_vaf_loh.cli import main as cli_main


def _make_synthetic_genome(
    sid: str,
    purity: float,
    m_copies: int,
    w_copies: int,
    bg_copies: int = 2,
    loss_step_copies: int = 1,
    shift_log2: float = 0.0,
):
    """Build noiseless CBS .seg rows + target variant row with arbitrary background ploidy B."""
    c_total = m_copies + w_copies
    d_bg = 2.0 * (1.0 - purity) + purity * bg_copies
    d_loc = 2.0 * (1.0 - purity) + purity * c_total
    d_step = 2.0 * (1.0 - purity) + purity * loss_step_copies

    r_locus = d_loc / d_bg
    r_step = d_step / d_bg
    vaf = (purity * m_copies) / d_loc

    seg_rows = []
    for ch in range(1, 11):
        seg_rows.append({
            "ID": sid, "chrom": str(ch), "loc.start": 1, "loc.end": 50_000_000,
            "seg.mean": 0.0 + shift_log2,
        })
    seg_rows.append({
        "ID": sid, "chrom": "11", "loc.start": 1, "loc.end": 20_000_000,
        "seg.mean": math.log2(r_step) + shift_log2,
    })
    seg_rows.append({
        "ID": sid, "chrom": "7", "loc.start": 100_000_000, "loc.end": 130_000_000,
        "seg.mean": math.log2(r_locus) + shift_log2,
    })
    tgt_row = {"sample_id": sid, "chrom": "chr7", "pos": 116_411_990, "vaf": vaf}
    return seg_rows, tgt_row


class TestSegVafLoh(unittest.TestCase):
    def test_exact_algebraic_recovery_diploid_baseline(self):
        """Under strictly diploid baseline (B=2, L=1), w_seg recovers exact W across all copy states."""
        configs = [
            ("S_1_0", 0.50, 1, 0, True),
            ("S_2_0", 0.45, 2, 0, True),
            ("S_3_0", 0.60, 3, 0, True),
            ("S_4_0", 0.30, 4, 0, True),
            ("S_1_1", 0.55, 1, 1, False),
            ("S_2_1", 0.50, 2, 1, False),
            ("S_3_1", 0.40, 3, 1, False),
            ("S_2_2", 0.65, 2, 2, False),
        ]
        all_seg, all_tgt = [], []
        for sid, p, m, w, _ in configs:
            s_rows, t_row = _make_synthetic_genome(sid, p, m, w, bg_copies=2, loss_step_copies=1)
            all_seg.extend(s_rows)
            all_tgt.append(t_row)

        feat = extract_seg_features(pd.DataFrame(all_seg), pd.DataFrame(all_tgt))
        res = compute_wt_loss_metrics(feat).set_index("sample_id")

        for sid, p, m, w, exp_flag in configs:
            row = res.loc[sid]
            self.assertAlmostEqual(row["p_seg"], p, places=6)
            self.assertAlmostEqual(row["wt_loss_sig"], p * (1.0 - w / 2.0), places=6)
            self.assertAlmostEqual(row["w_seg"], float(w), places=6)
            self.assertAlmostEqual(row["est_mutant_copies_diploid_ref"], float(m), places=6)
            self.assertEqual(bool(row["exploratory_wseg_flag"]), exp_flag)

    def test_wgd_and_aneuploidy_structural_bias_exact_identity(self):
        """Explicitly verify structural bias w_seg - W = 2 - B in triploid (B=3) and tetraploid (B=4) genomes."""
        # Triploid B=3, L=2, local 1:1 (W=1) at p=0.5 -> w_seg = 2 - (3-1)/(3-2) = 0.0 (1-copy bias!)
        s3, t3 = _make_synthetic_genome("TRI_1_1", 0.50, 1, 1, bg_copies=3, loss_step_copies=2)
        # Tetraploid B=4, L=3, local 2:2 (W=2) at p=0.5 -> w_seg = 2 - (4-2)/(4-3) = 0.0 (2-copy bias!)
        s4, t4 = _make_synthetic_genome("TET_2_2", 0.50, 2, 2, bg_copies=4, loss_step_copies=3)
        # Tetraploid B=4, L=2, local 3:1 (W=1) at p=0.5 -> exact mathematical boundary w_seg = 0.50!
        s4b, t4b = _make_synthetic_genome("TET_3_1", 0.50, 3, 1, bg_copies=4, loss_step_copies=2)

        res = compute_wt_loss_metrics(
            extract_seg_features(pd.DataFrame(s3 + s4 + s4b), pd.DataFrame([t3, t4, t4b]))
        ).set_index("sample_id")

        self.assertAlmostEqual(res.loc["TRI_1_1", "w_seg"], 0.0, places=6)
        self.assertAlmostEqual(res.loc["TET_2_2", "w_seg"], 0.0, places=6)
        self.assertAlmostEqual(res.loc["TET_3_1", "w_seg"], 0.5, places=6)
        # Boundary tolerance guarantees exact 0.50 evaluates consistently as <= 0.50 (1.0)
        self.assertEqual(res.loc["TET_3_1", "exploratory_wseg_flag"], 1.0)

    def test_baseline_shift_invariance(self):
        s0, t0 = _make_synthetic_genome("S0", 0.50, 2, 0, shift_log2=0.0)
        s1, t1 = _make_synthetic_genome("S1", 0.50, 2, 0, shift_log2=0.35)
        res = compute_wt_loss_metrics(
            extract_seg_features(pd.DataFrame(s0 + s1), pd.DataFrame([t0, t1]))
        ).set_index("sample_id")
        for col in ["R_seg", "p_seg", "wt_loss_sig", "w_seg"]:
            self.assertAlmostEqual(res.loc["S0", col], res.loc["S1", col], places=10)

    def test_missing_loss_step_returns_nan_wseg_but_valid_wt_loss_sig(self):
        seg_df = pd.DataFrame([
            {"ID": "Q1", "chrom": "1", "loc.start": 1, "loc.end": 100_000_000, "seg.mean": 0.0},
            {"ID": "Q1", "chrom": "7", "loc.start": 100_000_000, "loc.end": 130_000_000, "seg.mean": 0.0},
        ])
        tgt_df = pd.DataFrame([{"sample_id": "Q1", "chrom": "7", "pos": 116_411_990, "vaf": 0.50}])
        res = compute_wt_loss_metrics(extract_seg_features(seg_df, tgt_df)).iloc[0]
        self.assertFalse(bool(res["p_seg_defined"]))
        self.assertTrue(np.isnan(res["p_seg"]))
        self.assertTrue(np.isnan(res["w_seg"]))
        self.assertAlmostEqual(res["wt_loss_sig"], 0.50, places=6)

    def test_invalid_vaf_sanitized_to_nan(self):
        """Out-of-range VAFs (<0 or >1) must yield NaN instead of bogus flags."""
        s1, _ = _make_synthetic_genome("V1", 0.50, 2, 0)
        tgt = pd.DataFrame([
            {"sample_id": "V1", "chrom": "7", "pos": 116_411_990, "vaf": 1.20},
            {"sample_id": "V1", "chrom": "7", "pos": 116_411_990, "vaf": -0.10},
        ])
        res = compute_wt_loss_metrics(extract_seg_features(pd.DataFrame(s1), tgt))
        self.assertTrue(res["wt_loss_sig"].isna().all())
        self.assertTrue(res["w_seg"].isna().all())
        self.assertTrue(res["exploratory_wseg_flag"].isna().all())

    def test_mixed_external_purity_units_raises_error(self):
        """Mixed fractions and percentages must raise ValueError instead of silent corruption."""
        df = pd.DataFrame({"vaf": [0.5, 0.5], "R_seg": [1.0, 1.0], "ext_p": [0.40, 40.0]})
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, external_purity_col="ext_p", external_purity_scale="fraction")
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, external_purity_col="ext_p", external_purity_scale="percent")

    def test_overlapping_segments_order_independent(self):
        """Overlapping segments must produce identical R_seg regardless of row order and set flag."""
        seg_a = pd.DataFrame([
            {"ID": "O1", "chrom": "1", "loc.start": 1, "loc.end": 100_000_000, "seg.mean": 0.0},
            {"ID": "O1", "chrom": "7", "loc.start": 100_000_000, "loc.end": 130_000_000, "seg.mean": 0.0},
            {"ID": "O1", "chrom": "7", "loc.start": 115_000_000, "loc.end": 118_000_000, "seg.mean": 1.0},
        ])
        seg_b = seg_a.iloc[[0, 2, 1]].reset_index(drop=True)
        tgt = pd.DataFrame([{"sample_id": "O1", "chrom": "7", "pos": 116_411_990, "vaf": 0.50}])

        ra = extract_seg_features(seg_a, tgt, overlap_policy="narrowest").iloc[0]
        rb = extract_seg_features(seg_b, tgt, overlap_policy="narrowest").iloc[0]
        self.assertTrue(bool(ra["overlapping_seg_flag"]))
        self.assertAlmostEqual(ra["R_seg"], rb["R_seg"], places=10)
        self.assertAlmostEqual(ra["R_seg"], 2.0, places=10)  # narrowest segment has seg.mean=1.0 -> R=2.0

        r_nan = extract_seg_features(seg_a, tgt, overlap_policy="nan").iloc[0]
        self.assertTrue(np.isnan(r_nan["R_seg"]))
        with self.assertRaises(ValueError):
            extract_seg_features(seg_a, tgt, overlap_policy="error")

    def test_native_gdc_headers_and_depth_fallbacks(self):
        """Native GDC .seg headers (GDC_Aliquot, Chromosome, Start, End, Segment_Mean) & row-wise depth fallback."""
        s_rows, _ = _make_synthetic_genome("GDC-ALIQ-1", 0.50, 2, 0)
        gdc_seg = pd.DataFrame(s_rows).rename(columns={
            "ID": "GDC_Aliquot", "chrom": "Chromosome", "loc.start": "Start", "loc.end": "End", "seg.mean": "Segment_Mean"
        })
        with tempfile.TemporaryDirectory() as tmp:
            seg_p = os.path.join(tmp, "gdc_native.seg")
            maf_p = os.path.join(tmp, "targets.tsv")
            gdc_seg.to_csv(seg_p, sep="\t", index=False)
            pd.DataFrame([
                # Row 0: missing t_depth -> falls back to alt + ref = 50/100 = 0.50
                {"Tumor_Sample_Barcode": "GDC-ALIQ-1", "Chromosome": "chr7", "Start_Position": 116_411_990,
                 "t_alt_count": 50, "t_ref_count": 50, "t_depth": np.nan},
                # Row 1: zero t_depth & missing ref -> strictly NaN (not inf!)
                {"Tumor_Sample_Barcode": "GDC-ALIQ-1", "Chromosome": "chr7", "Start_Position": 116_411_990,
                 "t_alt_count": 10, "t_ref_count": np.nan, "t_depth": 0},
            ]).to_csv(maf_p, sep="\t", index=False)
            scored = infer_loh_from_files(seg_p, maf_p)
            self.assertAlmostEqual(scored.loc[0, "vaf"], 0.50, places=6)
            self.assertAlmostEqual(scored.loc[0, "w_seg"], 0.0, places=6)
            self.assertTrue(np.isnan(scored.loc[1, "vaf"]))
            self.assertTrue(np.isnan(scored.loc[1, "wt_loss_sig"]))

    def test_s1_germline_band_stripping(self):
        vafs = [0.12, 0.18, 0.48, 0.51, 0.49, 0.97]
        strict = [False, False, False, False, True, False]
        kept = strip_germline_band(vafs, strict)
        np.testing.assert_allclose(sorted(kept), [0.12, 0.18, 0.49])

    def test_cli_end_to_end_smoke(self):
        s_rows, _ = _make_synthetic_genome("SYN-01", 0.60, 2, 0)
        s_rows2, _ = _make_synthetic_genome("SYN-02", 0.60, 2, 1)
        with tempfile.TemporaryDirectory() as tmp:
            seg_p = os.path.join(tmp, "test.seg")
            maf_p = os.path.join(tmp, "targets.tsv")
            out_p = os.path.join(tmp, "scored.tsv")
            pd.DataFrame(s_rows + s_rows2).to_csv(seg_p, sep="\t", index=False)
            pd.DataFrame([
                {"Tumor_Sample_Barcode": "SYN-01", "Chromosome": "7", "Start_Position": 116_411_990, "t_alt_count": 60, "t_depth": 100},
                {"Tumor_Sample_Barcode": "SYN-02", "Chromosome": "7", "Start_Position": 116_411_990, "t_alt_count": 46, "t_depth": 100},
            ]).to_csv(maf_p, sep="\t", index=False)
            rc = cli_main(["--seg", seg_p, "--targets", maf_p, "--out", out_p])
            self.assertEqual(rc, 0)
            scored = pd.read_csv(out_p, sep="\t").set_index("sample_id")
            self.assertEqual(scored.loc["SYN-01", "exploratory_wseg_flag"], 1.0)
            self.assertEqual(scored.loc["SYN-02", "exploratory_wseg_flag"], 0.0)

    def test_ploidy_adjusted_recovery_and_gdc_aliquot_id(self):
        """Supplying ploidy_col (B) removes exact w_seg - W = 2 - B bias and parses GDC_Aliquot_ID."""
        rows_s, rows_t = [], []
        for sid, p, B, L, M, W in [
            ("DIP_1_1", 0.50, 2, 1, 1, 1),
            ("TRIP_1_1", 0.50, 3, 2, 1, 1),
            ("TET_2_2", 0.50, 4, 3, 2, 2),
            ("TET_3_0", 0.50, 4, 3, 3, 0),
        ]:
            s, t = _make_synthetic_genome(sid, p, M, W, bg_copies=B, loss_step_copies=L)
            t["true_B"] = B
            t["true_W"] = W
            t["true_p"] = p
            rows_s.extend(s)
            rows_t.append(t)
        gdc_seg = pd.DataFrame(rows_s).rename(columns={
            "ID": "GDC_Aliquot_ID", "chrom": "Chromosome", "loc.start": "Start", "loc.end": "End", "seg.mean": "Segment_Mean"
        })
        res = score_dataframe(pd.DataFrame(rows_t), gdc_seg, ploidy_col="true_B").set_index("sample_id")
        for sid, row in res.iterrows():
            self.assertAlmostEqual(row["w_seg_ploidy"], row["true_W"], places=6)
            self.assertAlmostEqual(row["p_seg_ploidy"], row["true_p"], places=6)
        self.assertEqual(res.loc["TET_2_2", "exploratory_wseg_flag"], 1.0)
        self.assertEqual(res.loc["TET_2_2", "exploratory_wseg_ploidy_flag"], 0.0)
        self.assertEqual(res.loc["TET_3_0", "exploratory_wseg_ploidy_flag"], 1.0)

    def test_blank_and_whitespace_ids_never_join(self):
        """Blank or whitespace-only IDs must never join across missing keys."""
        seg = pd.DataFrame([
            {"ID": "   ", "chrom": "1", "loc.start": 1, "loc.end": 200_000_000, "seg.mean": 0.0},
            {"ID": "", "chrom": "7", "loc.start": 110_000_000, "loc.end": 120_000_000, "seg.mean": -0.5},
        ])
        tgt = pd.DataFrame([
            {"sample_id": "  ", "chrom": "7", "pos": 116_411_990, "vaf": 0.50},
            {"sample_id": None, "chrom": "7", "pos": 116_411_990, "vaf": 0.50},
        ])
        res = score_dataframe(tgt, seg)
        self.assertTrue(res["R_seg"].isna().all())
        self.assertTrue(res["wt_loss_sig"].isna().all())

    def test_leading_zero_ids_preserved_when_streaming(self):
        """Numeric-looking IDs with leading zeros (e.g. '00123') must not be coerced to int."""
        s_rows, _ = _make_synthetic_genome("00123", 0.50, 2, 0)
        with tempfile.TemporaryDirectory() as tmp:
            seg_p = os.path.join(tmp, "lz.seg")
            maf_p = os.path.join(tmp, "lz.tsv")
            pd.DataFrame(s_rows).to_csv(seg_p, sep="\t", index=False)
            pd.DataFrame([
                {"sample_id": "00123", "chrom": "7", "pos": 116_411_990, "vaf": 0.50}
            ]).to_csv(maf_p, sep="\t", index=False)
            scored = infer_loh_from_files(seg_p, maf_p)
            self.assertEqual(scored.loc[0, "sample_id"], "00123")
            self.assertAlmostEqual(scored.loc[0, "w_seg"], 0.0, places=6)

    def test_integral_float_chromosomes_and_sex_chrom_guardrail(self):
        """Integral float chroms (e.g. 7.0) match chr7; non-autosomal X returns NaN + flag."""
        s_rows, _ = _make_synthetic_genome("C1", 0.50, 2, 0)
        seg = pd.DataFrame(s_rows)
        seg["chrom"] = seg["chrom"].astype(float)  # 1.0, 2.0, 7.0
        tgt = pd.DataFrame([
            {"sample_id": "C1", "chrom": "chr7", "pos": 116_411_990, "vaf": 0.50},
            {"sample_id": "C1", "chrom": "chrX", "pos": 10_000_000, "vaf": 0.50},
        ])
        with self.assertWarns(UserWarning):
            res = score_dataframe(tgt, seg)
        self.assertAlmostEqual(res.loc[0, "w_seg"], 0.0, places=6)
        self.assertFalse(bool(res.loc[0, "non_autosomal_flag"]))
        self.assertTrue(bool(res.loc[1, "non_autosomal_flag"]))
        self.assertTrue(np.isnan(res.loc[1, "wt_loss_sig"]))

    def test_generated_column_collision_rejected(self):
        """Existing user columns named like generated outputs (e.g. p_seg / R_seg) raise ValueError."""
        s_rows, t = _make_synthetic_genome("COL1", 0.50, 2, 0)
        t["p_seg"] = 0.42
        with self.assertRaises(ValueError):
            score_dataframe(pd.DataFrame([t]), pd.DataFrame(s_rows))

    def test_infinite_external_purity_and_missing_ploidy_col_rejected(self):
        """Infinite external purity and missing ploidy_col must raise ValueError upfront."""
        df = pd.DataFrame([{"vaf": 0.50, "R_seg": 1.0, "ext_p": float("inf")}])
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, external_purity_col="ext_p")
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, ploidy_col="nonexistent_B")

    def test_proposition2_exact_integer_observational_equivalence(self):
        """Proposition 2 counterexample: distinct integer states (W=2 vs W=0) yield identical summaries."""
        # State A: B=4, p=1/2, L=3, C=4, M=2, W=2 -> R=1, VAF=1/3, R_step=5/6
        # State B: B=4, p=1/5, L=2, C=4, M=4, W=0 -> R=1, VAF=1/3, R_step=5/6
        sA, tA = _make_synthetic_genome("STATE_A", 0.50, 2, 2, bg_copies=4, loss_step_copies=3)
        sB, tB = _make_synthetic_genome("STATE_B", 0.20, 4, 0, bg_copies=4, loss_step_copies=2)
        tA["B"], tB["B"] = 4, 4
        res = score_dataframe(pd.DataFrame([tA, tB]), pd.DataFrame(sA + sB), ploidy_col="B").set_index("sample_id")
        for col in ("R_seg", "vaf", "wt_loss_sig", "p_seg", "w_seg", "w_seg_ploidy", "p_seg_ploidy"):
            self.assertAlmostEqual(res.loc["STATE_A", col], res.loc["STATE_B", col], places=10)
        self.assertAlmostEqual(res.loc["STATE_B", "w_seg_ploidy"], 2.0, places=10)  # false negative for true W=0!

    def test_vaf_precedence_inconsistent_counts_extreme_r_and_ploidy_status(self):
        """Invalid explicit VAF stays NaN, inconsistent counts flagged, extreme R flagged, ploidy status emitted."""
        s_rows, _ = _make_synthetic_genome("E1", 0.60, 2, 0, bg_copies=4, loss_step_copies=2)
        # Add extreme amplicon on chr8 (R_seg ~ 2^10.885 = 1891)
        s_rows.append({"ID": "E1", "chrom": "8", "loc.start": 1, "loc.end": 5_000_000, "seg.mean": math.log2(1891.29)})
        tgt = pd.DataFrame([
            # Row 0: invalid explicit VAF=1.5 should NOT fall back to counts; counts alt>dp flagged
            {"sample_id": "E1", "chrom": "7", "pos": 116_411_990, "vaf": 1.5, "t_alt_count": 60, "t_depth": 50, "B": 4},
            # Row 1: extreme amplicon R_seg=1891 stays finite and triggers extreme_r_flag
            {"sample_id": "E1", "chrom": "8", "pos": 2_000_000, "vaf": 0.40, "t_alt_count": 40, "t_depth": 100, "B": 4},
        ])
        res = score_dataframe(tgt, pd.DataFrame(s_rows), ploidy_col="B")
        self.assertTrue(np.isnan(res.loc[0, "vaf"]))
        self.assertTrue(bool(res.loc[0, "count_inconsistent_flag"]))
        self.assertTrue(bool(res.loc[1, "extreme_r_flag"]))
        self.assertTrue(np.isfinite(res.loc[1, "wt_loss_sig"]))
        # p_seg for B=4, L=2, p=0.60 is 2*0.6*2 / (0.8 + 2.4) = 0.75 -> denom = 1 - 0.75 = 0.25 -> p_raw=3.0 > 1 -> gt_1
        self.assertEqual(res.loc[1, "p_seg_ploidy_status"], "gt_1")
        self.assertTrue(np.isnan(res.loc[1, "p_seg_ploidy"]))
        self.assertAlmostEqual(res.loc[1, "p_seg_ploidy_raw"], 3.0, places=6)

    def test_all_shipped_benchmark_csvs_parse_cleanly(self):
        """Every CSV under benchmarks/ must parse cleanly with uniform column counts."""
        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        bench_dir = os.path.join(repo_root, "benchmarks")
        csv_paths = []
        for root, _, files in os.walk(bench_dir):
            for fn in files:
                if fn.endswith(".csv"):
                    csv_paths.append(os.path.join(root, fn))
        self.assertGreater(len(csv_paths), 0)
        for p in csv_paths:
            df = pd.read_csv(p)
            self.assertGreater(len(df), 0, msg=f"Empty CSV: {p}")
            self.assertGreater(len(df.columns), 2, msg=f"Bad schema: {p}")


if __name__ == "__main__":
    unittest.main()
