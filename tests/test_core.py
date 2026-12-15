"""Unit and end-to-end tests for seg_vaf_loh."""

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
    strip_germline_band,
)
from seg_vaf_loh.cli import main as cli_main


def _make_synthetic_sample(sid: str, purity: float, m_copies: int, w_copies: int, shift_log2: float = 0.0):
    """Build noiseless CBS .seg rows + target variant row for exact algebraic verification."""
    c_total = m_copies + w_copies
    r_locus = (purity * c_total + 2.0 * (1.0 - purity)) / 2.0
    vaf = (purity * m_copies) / (purity * c_total + 2.0 * (1.0 - purity))
    # Diploid background chromosomes (1..10) + one 20 Mb hemizygous deletion step on chr3
    r_hemi = (purity * 1.0 + 2.0 * (1.0 - purity)) / 2.0
    seg_rows = []
    for ch in range(1, 11):
        seg_rows.append({
            "ID": sid, "chrom": str(ch), "loc.start": 1, "loc.end": 50_000_000,
            "seg.mean": 0.0 + shift_log2,
        })
    # Add 20 Mb hemizygous loss step on chr11
    seg_rows.append({
        "ID": sid, "chrom": "11", "loc.start": 1, "loc.end": 20_000_000,
        "seg.mean": math.log2(r_hemi) + shift_log2,
    })
    # Target locus on chr7 at pos 116,411,990
    seg_rows.append({
        "ID": sid, "chrom": "7", "loc.start": 100_000_000, "loc.end": 130_000_000,
        "seg.mean": math.log2(r_locus) + shift_log2,
    })
    tgt_row = {"sample_id": sid, "chrom": "chr7", "pos": 116_411_990, "vaf": vaf}
    return seg_rows, tgt_row


class TestSegVafLoh(unittest.TestCase):
    def test_exact_algebraic_recovery_all_copy_states(self):
        """Verify exact recovery of W=0 (1:0, 2:0, 3:0, 4:0), W=1 (1:1, 2:1, 3:1), and W=2 (2:2)."""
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
            s_rows, t_row = _make_synthetic_sample(sid, p, m, w)
            all_seg.extend(s_rows)
            all_tgt.append(t_row)

        feat = extract_seg_features(pd.DataFrame(all_seg), pd.DataFrame(all_tgt))
        res = compute_wt_loss_metrics(feat).set_index("sample_id")

        for sid, p, m, w, exp_loh in configs:
            row = res.loc[sid]
            self.assertAlmostEqual(row["p_seg"], p, places=6)
            self.assertAlmostEqual(row["wt_loss_sig"], p * (1.0 - w / 2.0), places=6)
            self.assertAlmostEqual(row["w_seg"], float(w), places=6)
            self.assertAlmostEqual(row["est_mutant_copies_seg"], float(m), places=6)
            self.assertEqual(bool(row["loh_call_wseg"]), exp_loh)

    def test_baseline_shift_invariance(self):
        """Shifting all seg.mean values by +0.35 must leave recentered R_seg, p_seg, and w_seg invariant."""
        s0, t0 = _make_synthetic_sample("S0", 0.50, 2, 0, shift_log2=0.0)
        s1, t1 = _make_synthetic_sample("S1", 0.50, 2, 0, shift_log2=0.35)
        res = compute_wt_loss_metrics(extract_seg_features(pd.DataFrame(s0 + s1), pd.DataFrame([t0, t1]))).set_index("sample_id")
        for col in ["R_seg", "p_seg", "wt_loss_sig", "w_seg"]:
            self.assertAlmostEqual(res.loc["S0", col], res.loc["S1", col], places=10)

    def test_missing_loss_step_returns_nan_wseg_but_valid_wt_loss_sig(self):
        """When a tumor has no >=5 Mb deletion step, w_seg is NaN while wt_loss_sig remains exact."""
        seg_df = pd.DataFrame([
            {"ID": "Q1", "chrom": "1", "loc.start": 1, "loc.end": 100_000_000, "seg.mean": 0.0},
            {"ID": "Q1", "chrom": "7", "loc.start": 100_000_000, "loc.end": 130_000_000, "seg.mean": 0.0},
        ])
        tgt_df = pd.DataFrame([{"sample_id": "Q1", "chrom": "7", "pos": 116_411_990, "vaf": 0.50}])
        res = compute_wt_loss_metrics(extract_seg_features(seg_df, tgt_df)).iloc[0]
        self.assertTrue(np.isnan(res["p_seg"]))
        self.assertTrue(np.isnan(res["w_seg"]))
        self.assertAlmostEqual(res["wt_loss_sig"], 0.50, places=6)

    def test_s1_germline_band_stripping(self):
        """S1 removes private het/hom germline calls while rescuing strict somatic hotspots inside 0.42-0.58."""
        vafs = [0.12, 0.18, 0.48, 0.51, 0.49, 0.97]
        strict = [False, False, False, False, True, False]
        kept = strip_germline_band(vafs, strict)
        np.testing.assert_allclose(sorted(kept), [0.12, 0.18, 0.49])

    def test_cli_end_to_end_smoke(self):
        """End-to-end file streaming and CLI execution with MAF-style alias headers."""
        s_rows, _ = _make_synthetic_sample("SYN-01", 0.60, 2, 0)
        s_rows2, _ = _make_synthetic_sample("SYN-02", 0.60, 2, 1)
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
            self.assertEqual(scored.loc["SYN-01", "loh_call_wseg"], 1.0)
            self.assertEqual(scored.loc["SYN-02", "loh_call_wseg"], 0.0)


if __name__ == "__main__":
    unittest.main()
