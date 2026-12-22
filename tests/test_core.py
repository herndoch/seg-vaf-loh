"""Comprehensive unit, WGD-bias, abstention, non-identifiability, .seg-QC, collision-guard, and CLI tests for seg_vaf_loh (v0.4.3)."""

import csv
import math
import os
import tempfile
import unittest
import numpy as np
import pandas as pd

from seg_vaf_loh import (
    audit_seg_scale,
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
            self.assertEqual(row["p_seg_status"], "valid")
            self.assertEqual(row["w_seg_status"], "valid")
            self.assertAlmostEqual(row["wt_loss_sig"], p * (1.0 - w / 2.0), places=6)
            self.assertAlmostEqual(row["w_seg"], float(w), places=6)
            self.assertAlmostEqual(row["est_mutant_copies_diploid_ref"], float(m), places=6)
            self.assertEqual(bool(row["exploratory_wseg_flag"]), exp_flag)

    def test_wgd_and_aneuploidy_structural_bias_exact_identity(self):
        """Explicitly verify structural bias w_seg - W = 2 - B in triploid (B=3) and tetraploid (B=4) genomes."""
        s3, t3 = _make_synthetic_genome("TRI_1_1", 0.50, 1, 1, bg_copies=3, loss_step_copies=2)
        s4, t4 = _make_synthetic_genome("TET_2_2", 0.50, 2, 2, bg_copies=4, loss_step_copies=3)
        s4b, t4b = _make_synthetic_genome("TET_3_1", 0.50, 3, 1, bg_copies=4, loss_step_copies=2)

        res = compute_wt_loss_metrics(
            extract_seg_features(pd.DataFrame(s3 + s4 + s4b), pd.DataFrame([t3, t4, t4b]))
        ).set_index("sample_id")

        self.assertAlmostEqual(res.loc["TRI_1_1", "w_seg"], 0.0, places=6)
        self.assertAlmostEqual(res.loc["TET_2_2", "w_seg"], 0.0, places=6)
        self.assertAlmostEqual(res.loc["TET_3_1", "w_seg"], 0.5, places=6)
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
        self.assertEqual(res["p_seg_status"], "missing_step")
        self.assertEqual(res["w_seg_status"], "abstain_missing_step")
        self.assertTrue(np.isnan(res["p_seg"]))
        self.assertTrue(np.isnan(res["w_seg"]))
        self.assertAlmostEqual(res["wt_loss_sig"], 0.50, places=6)

    def test_invalid_vaf_sanitized_to_nan(self):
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
        df = pd.DataFrame({"vaf": [0.5, 0.5], "R_seg": [1.0, 1.0], "ext_p": [0.40, 40.0]})
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, external_purity_col="ext_p", external_purity_scale="fraction")
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, external_purity_col="ext_p", external_purity_scale="percent")

    def test_overlapping_segments_order_independent(self):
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
        self.assertAlmostEqual(ra["R_seg"], 2.0, places=10)

        r_nan = extract_seg_features(seg_a, tgt, overlap_policy="nan").iloc[0]
        self.assertTrue(np.isnan(r_nan["R_seg"]))
        with self.assertRaises(ValueError):
            extract_seg_features(seg_a, tgt, overlap_policy="error")

    def test_native_gdc_headers_and_depth_fallbacks(self):
        s_rows, _ = _make_synthetic_genome("GDC-ALIQ-1", 0.50, 2, 0)
        gdc_seg = pd.DataFrame(s_rows).rename(columns={
            "ID": "GDC_Aliquot", "chrom": "Chromosome", "loc.start": "Start", "loc.end": "End", "seg.mean": "Segment_Mean"
        })
        with tempfile.TemporaryDirectory() as tmp:
            seg_p = os.path.join(tmp, "gdc_native.seg")
            maf_p = os.path.join(tmp, "targets.tsv")
            gdc_seg.to_csv(seg_p, sep="\t", index=False)
            pd.DataFrame([
                {"Tumor_Sample_Barcode": "GDC-ALIQ-1", "Chromosome": "chr7", "Start_Position": 116_411_990,
                 "t_alt_count": 50, "t_ref_count": 50, "t_depth": np.nan},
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
            self.assertEqual(row["w_seg_ploidy_status"], "valid")
            self.assertAlmostEqual(row["w_seg_ploidy"], row["true_W"], places=6)
            self.assertAlmostEqual(row["p_seg_ploidy"], row["true_p"], places=6)
        self.assertEqual(res.loc["TET_2_2", "exploratory_wseg_flag"], 1.0)
        self.assertEqual(res.loc["TET_2_2", "exploratory_wseg_ploidy_flag"], 0.0)
        self.assertEqual(res.loc["TET_3_0", "exploratory_wseg_ploidy_flag"], 1.0)

    def test_blank_and_whitespace_ids_never_join(self):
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
        s_rows, _ = _make_synthetic_genome("C1", 0.50, 2, 0)
        seg = pd.DataFrame(s_rows)
        seg["chrom"] = seg["chrom"].astype(float)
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
        s_rows, t = _make_synthetic_genome("COL1", 0.50, 2, 0)
        t["p_seg"] = 0.42
        with self.assertRaises(ValueError):
            score_dataframe(pd.DataFrame([t]), pd.DataFrame(s_rows))

    def test_infinite_external_purity_and_missing_ploidy_col_rejected(self):
        df = pd.DataFrame([{"vaf": 0.50, "R_seg": 1.0, "ext_p": float("inf")}])
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, external_purity_col="ext_p")
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df, ploidy_col="nonexistent_B")

    def test_proposition2_exact_integer_observational_equivalence(self):
        """Proposition 2 counterexample: distinct integer states (W=2 vs W=0) yield identical valid summaries."""
        sA, tA = _make_synthetic_genome("STATE_A", 0.50, 2, 2, bg_copies=4, loss_step_copies=3)
        sB, tB = _make_synthetic_genome("STATE_B", 0.20, 4, 0, bg_copies=4, loss_step_copies=2)
        tA["B"], tB["B"] = 4, 4
        res = score_dataframe(pd.DataFrame([tA, tB]), pd.DataFrame(sA + sB), ploidy_col="B").set_index("sample_id")
        for col in ("R_seg", "vaf", "wt_loss_sig", "p_seg", "w_seg", "w_seg_ploidy", "p_seg_ploidy"):
            self.assertAlmostEqual(res.loc["STATE_A", col], res.loc["STATE_B", col], places=10)
        self.assertAlmostEqual(res.loc["STATE_B", "w_seg_ploidy"], 2.0, places=10)

    def test_vaf_precedence_inconsistent_counts_extreme_r_and_ploidy_abstention(self):
        """Invalid explicit VAF stays NaN, inconsistent counts flagged, extreme R flagged, and non-unit WGD step abstains."""
        s_rows, _ = _make_synthetic_genome("E1", 0.60, 2, 0, bg_copies=4, loss_step_copies=2)
        s_rows.append({"ID": "E1", "chrom": "8", "loc.start": 1, "loc.end": 5_000_000, "seg.mean": math.log2(1891.29)})
        tgt = pd.DataFrame([
            {"sample_id": "E1", "chrom": "7", "pos": 116_411_990, "vaf": 1.5, "t_alt_count": 60, "t_depth": 50, "B": 4},
            {"sample_id": "E1", "chrom": "8", "pos": 2_000_000, "vaf": 0.40, "t_alt_count": 40, "t_depth": 100, "B": 4},
        ])
        res = score_dataframe(tgt, pd.DataFrame(s_rows), ploidy_col="B")
        self.assertTrue(np.isnan(res.loc[0, "vaf"]))
        self.assertTrue(bool(res.loc[0, "count_inconsistent_flag"]))
        self.assertTrue(bool(res.loc[1, "extreme_r_flag"]))
        self.assertTrue(np.isfinite(res.loc[1, "wt_loss_sig"]))
        # p_seg for B=4, L=2, p=0.60 is 0.75 -> p_raw=3.0 > 1 -> gt_1 AND w_seg_ploidy ABSTAINS (NaN)!
        self.assertEqual(res.loc[1, "p_seg_ploidy_status"], "gt_1")
        self.assertEqual(res.loc[1, "w_seg_ploidy_status"], "abstain_non_unit_step_gt_1")
        self.assertTrue(np.isnan(res.loc[1, "p_seg_ploidy"]))
        self.assertTrue(np.isnan(res.loc[1, "w_seg_ploidy"]))
        self.assertTrue(np.isnan(res.loc[1, "exploratory_wseg_ploidy_flag"]))
        self.assertAlmostEqual(res.loc[1, "p_seg_ploidy_raw"], 3.0, places=6)

    def test_generated_metric_column_alias_collisions_across_all_entrypoints(self):
        df_b = pd.DataFrame([{"vaf": 0.10, "R_seg": 1.0, "p_seg": 0.40, "w_seg": 4.0}])
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df_b, ploidy_col="w_seg")
        res_b = compute_wt_loss_metrics(df_b, ploidy_col="w_seg", allow_overwrite=True)
        self.assertAlmostEqual(res_b.loc[0, "w_seg_ploidy"], 3.50, places=6)

        df_e = pd.DataFrame([{"vaf": 0.10, "R_seg": 1.0, "wt_loss_sig": 0.50}])
        with self.assertRaises(ValueError):
            compute_wt_loss_metrics(df_e, external_purity_col="wt_loss_sig")
        res_e = compute_wt_loss_metrics(df_e, external_purity_col="wt_loss_sig", allow_overwrite=True)
        self.assertAlmostEqual(res_e.loc[0, "w_ext_purity"], 1.60, places=6)

        s_rows, t_base = _make_synthetic_genome("AL1", 0.40, 1, 1, bg_copies=2, loss_step_copies=1)
        t_pl = dict(t_base, vaf=0.10, w_seg=4.0)
        with self.assertRaises(ValueError):
            score_dataframe(pd.DataFrame([t_pl]), pd.DataFrame(s_rows), ploidy_col="w_seg")
        res_sd_pl = score_dataframe(pd.DataFrame([t_pl]), pd.DataFrame(s_rows), ploidy_col="w_seg", allow_overwrite=True)
        self.assertAlmostEqual(res_sd_pl.loc[0, "w_seg_ploidy"], 3.50, places=6)

        t_ex = dict(t_base, vaf=0.10, wt_loss_sig=0.50)
        with self.assertRaises(ValueError):
            score_dataframe(pd.DataFrame([t_ex]), pd.DataFrame(s_rows), external_purity_col="wt_loss_sig")
        res_sd_ex = score_dataframe(pd.DataFrame([t_ex]), pd.DataFrame(s_rows), external_purity_col="wt_loss_sig", allow_overwrite=True)
        self.assertAlmostEqual(res_sd_ex.loc[0, "w_ext_purity"], 1.60, places=6)

        with tempfile.TemporaryDirectory() as tmp:
            seg_p = os.path.join(tmp, "alias.seg")
            pd.DataFrame(s_rows).to_csv(seg_p, sep="\t", index=False)

            pl_p = os.path.join(tmp, "pl.tsv")
            pd.DataFrame([t_pl]).to_csv(pl_p, sep="\t", index=False)
            with self.assertRaises(ValueError):
                infer_loh_from_files(seg_p, pl_p, ploidy_col="w_seg")
            res_f_pl = infer_loh_from_files(seg_p, pl_p, ploidy_col="w_seg", allow_overwrite=True)
            self.assertAlmostEqual(res_f_pl.loc[0, "w_seg_ploidy"], 3.50, places=6)

            ex_p = os.path.join(tmp, "ex.tsv")
            pd.DataFrame([t_ex]).to_csv(ex_p, sep="\t", index=False)
            with self.assertRaises(ValueError):
                infer_loh_from_files(seg_p, ex_p, external_purity_col="wt_loss_sig")
            res_f_ex = infer_loh_from_files(seg_p, ex_p, external_purity_col="wt_loss_sig", allow_overwrite=True)
            self.assertAlmostEqual(res_f_ex.loc[0, "w_ext_purity"], 1.60, places=6)

    def test_all_shipped_benchmark_csvs_parse_cleanly(self):
        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        bench_dir = os.path.join(repo_root, "benchmarks")
        csv_paths = []
        for root, _, files in os.walk(bench_dir):
            for fn in files:
                if fn.endswith(".csv"):
                    csv_paths.append(os.path.join(root, fn))
        self.assertGreater(len(csv_paths), 0)
        for p in csv_paths:
            with open(p, "r", encoding="utf-8", newline="") as fh:
                rows = list(csv.reader(fh))
            self.assertGreater(len(rows), 1, msg=f"Empty CSV: {p}")
            expected_width = len(rows[0])
            self.assertGreater(expected_width, 2, msg=f"Bad header width in {p}")
            for line_no, r in enumerate(rows[1:], start=2):
                self.assertEqual(len(r), expected_width, msg=f"Ragged row {line_no} in {p}: {len(r)} != {expected_width}")
            df = pd.read_csv(p)
            self.assertEqual(len(df.columns), expected_width, msg=f"Pandas width mismatch: {p}")

    def test_v043_high_purity_diploid_unit_step_up_to_100pct(self):
        """v0.4.3 default loss_step_bounds=(-1.00,-0.15) recovers exact p_seg and W up to p=1.00."""
        all_seg, all_tgt = [], []
        for sid, p, m, w in [
            ("PURE_HET_95", 0.95, 1, 1),
            ("PURE_HET_100", 1.00, 1, 1),
            ("PURE_20_100", 1.00, 2, 0),
            ("PURE_10_95", 0.95, 1, 0),
        ]:
            s_rows, t_row = _make_synthetic_genome(sid, p, m, w, bg_copies=2, loss_step_copies=1)
            all_seg.extend(s_rows)
            all_tgt.append(t_row)
        res = score_dataframe(pd.DataFrame(all_tgt), pd.DataFrame(all_seg)).set_index("sample_id")
        self.assertAlmostEqual(res.loc["PURE_HET_95", "p_seg"], 0.95, places=6)
        self.assertAlmostEqual(res.loc["PURE_HET_95", "w_seg"], 1.0, places=6)
        self.assertAlmostEqual(res.loc["PURE_HET_100", "p_seg"], 1.00, places=6)
        self.assertAlmostEqual(res.loc["PURE_HET_100", "w_seg"], 1.0, places=6)
        self.assertFalse(bool(res.loc["PURE_HET_100", "allelic_imbalance_screen_flag"]))
        self.assertTrue(bool(res.loc["PURE_20_100", "allelic_imbalance_screen_flag"]))
        self.assertTrue(bool(res.loc["PURE_20_100", "high_imbalance_vaf_flag"]))
        self.assertEqual(res.loc["PURE_20_100", "imbalance_screen_stratum"], "high_imbalance_near_neutral_seg")
        self.assertEqual(res.loc["PURE_10_95", "imbalance_screen_stratum"], "high_imbalance_loss_seg")

    def test_v043_homozygous_deletion_excluded_by_default_and_abstains_when_widened(self):
        """Red-team counterexample: -1.20 diploid homozygous deletion at p=0.5647 must NOT emit bogus w_seg=0.871."""
        p_true = 1.0 - (2.0 ** -1.20)  # 0.564724718...
        s_rows, t_row = _make_synthetic_genome("HOMDEL_120", p_true, 2, 0, bg_copies=2, loss_step_copies=0)
        # 1) Default bounds (-1.00, -0.15): excluded from loss step -> missing_step abstention
        res_def = score_dataframe(pd.DataFrame([t_row]), pd.DataFrame(s_rows)).iloc[0]
        self.assertEqual(int(res_def["n_clipped_deep_loss_segs"]), 1)
        self.assertEqual(res_def["p_seg_status"], "missing_step")
        self.assertTrue(np.isnan(res_def["p_seg"]))
        self.assertTrue(np.isnan(res_def["w_seg"]))
        # 2) Even if caller widens bounds to (-1.25, -0.15), default abstain_if_p_seg_gt_one=True STILL abstains!
        res_wide = score_dataframe(
            pd.DataFrame([t_row]), pd.DataFrame(s_rows), loss_step_bounds=(-1.25, -0.15)
        ).iloc[0]
        self.assertGreater(res_wide["p_seg_raw"], 1.12)
        self.assertEqual(res_wide["p_seg_status"], "abstain_exceeds_diploid_unit_limit")
        self.assertEqual(res_wide["w_seg_status"], "abstain_exceeds_diploid_unit_limit")
        self.assertTrue(np.isnan(res_wide["p_seg"]))
        self.assertTrue(np.isnan(res_wide["w_seg"]))

    def test_v043_multi_copy_wgd_steps_abstain_on_w_seg_ploidy(self):
        """Red-team counterexamples: 2-, 3-, and 4-copy WGD steps must abstain (NaN) on w_seg_ploidy instead of emitting bogus numbers."""
        cases = [
            # (sid, purity, B, L, M, W, expected_status_under_wide_bounds)
            ("WGD_2COPY_P90", 0.90, 4, 2, 3, 1, "abstain_non_unit_step_gt_1"),
            ("WGD_3COPY_P55", 0.55, 4, 1, 3, 1, "abstain_exceeds_diploid_unit_limit"),
            ("WGD_4COPY_P40", 0.40, 4, 0, 4, 0, "abstain_exceeds_diploid_unit_limit"),
        ]
        all_s, all_t = [], []
        for sid, p, B, L, M, W, _ in cases:
            s, t = _make_synthetic_genome(sid, p, M, W, bg_copies=B, loss_step_copies=L)
            t["B"] = B
            all_s.extend(s)
            all_t.append(t)

        # Under default (-1.00, -0.15) bounds
        res_def = score_dataframe(pd.DataFrame(all_t), pd.DataFrame(all_s), ploidy_col="B").set_index("sample_id")
        for sid, *_ in cases:
            self.assertTrue(np.isnan(res_def.loc[sid, "w_seg_ploidy"]), msg=f"{sid} failed to abstain under default bounds")
            self.assertTrue(np.isnan(res_def.loc[sid, "exploratory_wseg_ploidy_flag"]))

        # Under widened (-1.25, -0.15) bounds: still 100% abstains!
        res_wide = score_dataframe(
            pd.DataFrame(all_t), pd.DataFrame(all_s), ploidy_col="B", loss_step_bounds=(-1.25, -0.15)
        ).set_index("sample_id")
        for sid, _, _, _, _, _, exp_st in cases:
            self.assertEqual(res_wide.loc[sid, "w_seg_ploidy_status"], exp_st)
            self.assertTrue(np.isnan(res_wide.loc[sid, "w_seg_ploidy"]))
            self.assertTrue(np.isnan(res_wide.loc[sid, "exploratory_wseg_ploidy_flag"]))

    def test_v043_explicit_wgd_31_and_41_retained_wt_screening_behavior(self):
        """Documented red-team behavior: at B=4, W=1 (3:1 and 4:1) crosses 0.60 at p>=2/3 and 0.75 at p=1.0."""
        s1, t1 = _make_synthetic_genome("WGD_31_P67", 2.0 / 3.0, 3, 1, bg_copies=4, loss_step_copies=3)
        s2, t2 = _make_synthetic_genome("WGD_31_P100", 1.00, 3, 1, bg_copies=4, loss_step_copies=3)
        s3, t3 = _make_synthetic_genome("WGD_41_P100", 1.00, 4, 1, bg_copies=4, loss_step_copies=3)
        s4, t4 = _make_synthetic_genome("WGD_22_P100", 1.00, 2, 2, bg_copies=4, loss_step_copies=3)
        res = score_dataframe(pd.DataFrame([t1, t2, t3, t4]), pd.DataFrame(s1 + s2 + s3 + s4)).set_index("sample_id")

        self.assertAlmostEqual(res.loc["WGD_31_P67", "wt_loss_sig"], 0.60, places=6)
        self.assertTrue(bool(res.loc["WGD_31_P67", "allelic_imbalance_screen_flag"]))
        self.assertAlmostEqual(res.loc["WGD_31_P100", "wt_loss_sig"], 0.75, places=6)
        self.assertTrue(bool(res.loc["WGD_31_P100", "high_imbalance_vaf_flag"]))
        self.assertEqual(res.loc["WGD_31_P100", "imbalance_screen_stratum"], "high_imbalance_near_neutral_seg")
        self.assertEqual(res.loc["WGD_41_P100", "imbalance_screen_stratum"], "high_imbalance_gain_seg")
        self.assertAlmostEqual(res.loc["WGD_22_P100", "wt_loss_sig"], 0.50, places=6)
        self.assertFalse(bool(res.loc["WGD_22_P100", "allelic_imbalance_screen_flag"]))

    def test_v043_loss_step_quantile_and_deep_clip_count(self):
        s_rows, t_row = _make_synthetic_genome("MIX_SUBCLONAL", 0.90, 1, 1, bg_copies=2, loss_step_copies=1)
        for ch in ["12", "13", "14"]:
            s_rows.append({"ID": "MIX_SUBCLONAL", "chrom": ch, "loc.start": 1, "loc.end": 20_000_000, "seg.mean": -0.25})
        s_rows.append({"ID": "MIX_SUBCLONAL", "chrom": "15", "loc.start": 1, "loc.end": 10_000_000, "seg.mean": -1.20})
        res_med = score_dataframe(pd.DataFrame([t_row]), pd.DataFrame(s_rows), loss_step_quantile=0.50).iloc[0]
        res_q25 = score_dataframe(pd.DataFrame([t_row]), pd.DataFrame(s_rows), loss_step_quantile=0.25).iloc[0]
        self.assertEqual(int(res_med["n_clipped_deep_loss_segs"]), 1)
        self.assertGreater(res_q25["p_seg"], res_med["p_seg"])
        self.assertAlmostEqual(res_q25["p_seg"], 0.90, places=6)
        self.assertAlmostEqual(res_q25["w_seg"], 1.0, places=6)

    def test_v043_zero_vaf_guardrail_blocks_silent_deletion_scoring(self):
        s_rows, _ = _make_synthetic_genome("ZV1", 0.60, 1, 0)
        tgt = pd.DataFrame([
            {"sample_id": "ZV1", "chrom": "7", "pos": 116_411_990, "t_alt_count": 0, "t_ref_count": 100},
        ])
        res = score_dataframe(tgt, pd.DataFrame(s_rows)).iloc[0]
        self.assertTrue(bool(res["zero_vaf_flag"]))
        self.assertTrue(np.isnan(res["wt_loss_sig"]))
        self.assertEqual(res["imbalance_screen_stratum"], "unscored")
        res_allow = score_dataframe(tgt, pd.DataFrame(s_rows), allow_zero_vaf=True).iloc[0]
        self.assertTrue(bool(res_allow["zero_vaf_flag"]))
        self.assertTrue(np.isfinite(res_allow["wt_loss_sig"]))

    def test_v043_audit_seg_scale_catches_all_four_public_portal_failure_modes(self):
        """audit_seg_scale() passes continuous log2 .seg and catches discrete, shifted-UHN, non-negative, and compressed inputs."""
        rng = np.random.default_rng(7)
        good_seg = pd.DataFrame({
            "ID": ["S1"] * 200, "chrom": ["1"] * 200,
            "loc.start": np.arange(1, 201), "loc.end": np.arange(2, 202),
            "seg.mean": rng.normal(0.0, 0.35, size=200),
        })
        self.assertTrue(audit_seg_scale(good_seg)["qc_pass"])

        # 1) Discrete integer coded (OncoSG / DKFZ)
        disc_seg = good_seg.copy()
        disc_seg["seg.mean"] = rng.choice([-2.0, -1.0, 0.0, 1.0, 2.0], size=200)
        q_disc = audit_seg_scale(disc_seg)
        self.assertFalse(q_disc["qc_pass"])
        self.assertIn("fail_discrete_coded_seg", q_disc["qc_status"])

        # 2) Shifted non-log2 scale (GENIE UHN med=+1.585)
        uhn_seg = good_seg.copy()
        uhn_seg["seg.mean"] = rng.normal(1.585, 0.40, size=200)
        q_uhn = audit_seg_scale(uhn_seg)
        self.assertFalse(q_uhn["qc_pass"])
        self.assertIn("fail_non_log2_baseline_shift", q_uhn["qc_status"])

        # 3) Strictly non-negative (mixed_allen_2018 min=+0.00009)
        allen_seg = good_seg.copy()
        allen_seg["seg.mean"] = np.abs(rng.normal(0.03, 0.04, size=200)) + 0.0001
        q_allen = audit_seg_scale(allen_seg)
        self.assertFalse(q_allen["qc_pass"])
        self.assertIn("fail_non_negative_or_no_losses", q_allen["qc_status"])

        # 4) Compressed near-constant
        comp_seg = good_seg.copy()
        comp_seg["seg.mean"] = rng.normal(0.0, 0.005, size=200)
        q_comp = audit_seg_scale(comp_seg)
        self.assertFalse(q_comp["qc_pass"])
        self.assertIn("fail_compressed_range", q_comp["qc_status"])

        # 5) Zero-centered continuous .seg with >60% exact 0.0 neutral segments (e.g., pan_pdo_wcm_2026) MUST PASS
        zero_neutral_seg = good_seg.copy()
        vals_zn = rng.normal(0.0, 0.40, size=200)
        vals_zn[:130] = 0.0
        zero_neutral_seg["seg.mean"] = vals_zn
        q_zn = audit_seg_scale(zero_neutral_seg)
        self.assertTrue(q_zn["qc_pass"], msg=f"Zero-centered continuous .seg falsely failed: {q_zn}")

    def test_v043_cli_flags_and_check_seg_qc_gate(self):
        """CLI runs cleanly on valid .seg and fails fast (rc=2) when --check-seg-qc sees invalid discrete .seg."""
        rng = np.random.default_rng(11)
        s_rows, t_row = _make_synthetic_genome("CLI_P95", 0.95, 1, 1)
        # Add realistic continuous segments so QC passes
        for i in range(40):
            s_rows.append({"ID": "CLI_BG", "chrom": "2", "loc.start": i * 1000 + 1, "loc.end": i * 1000 + 500, "seg.mean": float(rng.normal(0.0, 0.25))})
        with tempfile.TemporaryDirectory() as tmp:
            seg_p = os.path.join(tmp, "t.seg")
            bad_seg_p = os.path.join(tmp, "bad.seg")
            maf_p = os.path.join(tmp, "t.tsv")
            out_p = os.path.join(tmp, "o.tsv")
            pd.DataFrame(s_rows).to_csv(seg_p, sep="\t", index=False)
            bad_df = pd.DataFrame(s_rows)
            bad_df["seg.mean"] = 1.60  # non-log2 & non-negative
            bad_df.to_csv(bad_seg_p, sep="\t", index=False)
            pd.DataFrame([t_row]).to_csv(maf_p, sep="\t", index=False)

            rc_ok = cli_main([
                "--seg", seg_p, "--targets", maf_p, "--out", out_p,
                "--loss-step-min", "-1.00", "--loss-step-quantile", "0.50",
                "--screen-sig-thresh", "0.60", "--check-seg-qc",
            ])
            self.assertEqual(rc_ok, 0)
            out = pd.read_csv(out_p, sep="\t").iloc[0]
            self.assertAlmostEqual(out["p_seg"], 0.95, places=6)
            self.assertAlmostEqual(out["w_seg"], 1.0, places=6)
            self.assertFalse(bool(out["allelic_imbalance_screen_flag"]))

            rc_bad = cli_main([
                "--seg", bad_seg_p, "--targets", maf_p, "--out", out_p, "--check-seg-qc",
            ])
            self.assertEqual(rc_bad, 2)


if __name__ == "__main__":
    unittest.main()
