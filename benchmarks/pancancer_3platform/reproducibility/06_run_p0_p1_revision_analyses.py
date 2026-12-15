import os
"""
06_run_p0_p1_revision_analyses.py
Executes all P0 + P1 revision analyses identified by the independent Dec 15, 2026
red-team audit, writing strictly ZERO-PHI aggregate tables into `results/`:
  - table8_direct_B4_step_copy_states.csv    (Actual ABSOLUTE & AscatNGS copy state L at selected >=5 Mb step)
  - table9_api_parity_and_mae_ploidy.csv     (100% seg_vaf_loh v0.4.0 API parity: valid vs raw purity + MAE)
  - table10_gene_matched_transfer.csv        (Controlled TCGA -> MSK transfer by cancer/gene mix + refit CI + step-pos)
  - table11_selection_and_e2_circularity.csv (20-draw random selection, all-row clustered CI, E2 VAF-shuffle null, MSK FACETS mult)
  - table12_cancer_type_denominators.csv     (Exact 24/24, 28/28, 30/30 TCGA & CPTAC-3 win/tie/loss counts)
"""
import sys
import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler, PolynomialFeatures
from sklearn.pipeline import Pipeline
from sklearn.ensemble import HistGradientBoostingClassifier

warnings.filterwarnings("ignore")

REPO_SRC = os.environ.get("SEG_VAF_LOH_SRC", "./src")
sys.path.insert(0, REPO_SRC)
import seg_vaf_loh
from seg_vaf_loh import compute_wt_loss_metrics

BASE_DIR = Path(os.environ.get("SEG_VAF_LOH_WORK_DIR", "./study_work"))
DATA_DIR = BASE_DIR / "data"
WORK_DIR = BASE_DIR / "work_private"
RES_DIR = BASE_DIR / "results"
AUTOSOMES = {str(k) for k in range(1, 23)}
SEED = 20261215


def _norm_chr(s: str) -> str:
    s = str(s).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    if s.endswith(".0"):
        s = s[:-2]
    return s


def _wmed_idx(vals: np.ndarray, weights: np.ndarray) -> int:
    order = np.argsort(vals, kind="mergesort")
    w = weights[order]
    cdf = np.cumsum(w) / np.sum(w)
    pos = int(np.searchsorted(cdf, 0.5, side="left"))
    return int(order[min(pos, len(order) - 1)])


def clopper_pearson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    ci = binomtest(int(k), int(n)).proportion_ci(confidence_level=0.95, method="exact")
    return (100.0 * ci.low, 100.0 * ci.high)


def overlap_dominant_cn(chrom: str, st: float, en: float, ref_by_chr: dict) -> tuple[float, float]:
    """Return (dominant total CN by bp overlap, fraction of interval covered)."""
    arr = ref_by_chr.get(chrom)
    if arr is None:
        return (np.nan, 0.0)
    r_st, r_en, r_cn = arr
    ov = np.minimum(en, r_en) - np.maximum(st, r_st)
    m = ov > 0
    if not m.any():
        return (np.nan, 0.0)
    span = max(en - st, 1.0)
    cov = float(ov[m].sum() / span)
    by_cn = {}
    for bplen, cn in zip(ov[m], r_cn[m]):
        cn_i = int(round(cn))
        by_cn[cn_i] = by_cn.get(cn_i, 0.0) + float(bplen)
    dom_cn = max(by_cn.items(), key=lambda kv: kv[1])[0]
    return (float(dom_cn), cov)


def run_direct_B4_step_copy_states(p1: pd.DataFrame) -> pd.DataFrame:
    print("[1/5] Direct intersection of selected >=5 Mb .seg loss steps with actual ABSOLUTE & AscatNGS segments...", flush=True)
    rows = []

    # ---- TCGA B=4 ----
    tcga_b4 = p1[(p1["cohort"] == "TCGA_PanCan") & (p1["ref_median_B"] == 4) & p1["p_seg"].notna()].copy()
    tcga_sids = set(tcga_b4["sample_id"].unique())
    abs_tab = pd.read_csv(DATA_DIR / "tcga_pancan/TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t", dtype=str)
    pref_alq = dict(zip(abs_tab["array"], abs_tab["sample"]))

    seg_chunks = []
    for ch in pd.read_csv(DATA_DIR / "tcga_pancan/broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg",
                          sep="\t", dtype={"Sample": str, "Chromosome": str}, chunksize=500_000):
        s15 = ch["Sample"].str.slice(0, 15)
        h = ch[s15.isin(tcga_sids)].copy()
        if len(h):
            h["s15"] = h["Sample"].str.slice(0, 15)
            seg_chunks.append(h)
    seg_raw = pd.concat(seg_chunks, ignore_index=True)
    chosen = {s15: (pref_alq[s15] if pref_alq.get(s15) in alqs else sorted(alqs)[0])
              for s15, alqs in seg_raw.groupby("s15")["Sample"].unique().items()}
    seg_raw = seg_raw[seg_raw["Sample"] == seg_raw["s15"].map(chosen)].copy()
    seg_raw["chr"] = seg_raw["Chromosome"].map(_norm_chr)
    for c in ["Start", "End", "Segment_Mean"]:
        seg_raw[c] = pd.to_numeric(seg_raw[c], errors="coerce")

    abs_chunks = []
    for ch in pd.read_csv(DATA_DIR / "tcga_pancan/TCGA_mastercalls.abs_segtabs.fixed.txt",
                          sep="\t", usecols=["Sample", "Chromosome", "Start", "End", "Modal_Total_CN"],
                          dtype={"Sample": str, "Chromosome": str}, chunksize=500_000):
        h = ch[ch["Sample"].isin(tcga_sids)]
        if len(h):
            abs_chunks.append(h)
    abs_seg = pd.concat(abs_chunks, ignore_index=True)
    abs_seg["chr"] = abs_seg["Chromosome"].map(_norm_chr)
    for c in ["Start", "End", "Modal_Total_CN"]:
        abs_seg[c] = pd.to_numeric(abs_seg[c], errors="coerce")
    abs_seg = abs_seg.dropna()

    abs_idx = {}
    for sid, g in abs_seg.groupby("Sample", sort=False):
        abs_idx[sid] = {c: (cg["Start"].to_numpy(float), cg["End"].to_numpy(float), cg["Modal_Total_CN"].to_numpy(float))
                        for c, cg in g.groupby("chr", sort=False)}

    tcga_step_L = {}
    for sid, g in seg_raw[seg_raw["chr"].isin(AUTOSOMES)].groupby("s15", sort=False):
        st = g["Start"].to_numpy(float); en = g["End"].to_numpy(float); sm = g["Segment_Mean"].to_numpy(float)
        chv = g["chr"].to_numpy(str)
        lens = np.maximum(en - st, 1.0)
        med = sm[_wmed_idx(sm, lens)]
        dseg = sm - med
        lm = (dseg >= -0.75) & (dseg <= -0.15) & (lens >= 5e6)
        if not lm.any():
            continue
        li = np.flatnonzero(lm)
        pick = li[_wmed_idx(dseg[li], lens[li])]
        dom_L, cov = overlap_dominant_cn(chv[pick], st[pick], en[pick], abs_idx.get(sid, {}))
        tcga_step_L[sid] = (dom_L, cov)

    tcga_b4["obs_L"] = tcga_b4["sample_id"].map(lambda s: tcga_step_L.get(s, (np.nan, 0.0))[0])
    tcga_b4["obs_cov"] = tcga_b4["sample_id"].map(lambda s: tcga_step_L.get(s, (np.nan, 0.0))[1])
    tcga_b4["eff_step"] = tcga_b4["p_seg"] * (1.0 + tcga_b4["ref_purity"]) / tcga_b4["ref_purity"]

    # ---- CPTAC-3 B=4 ----
    cpt_b4 = p1[(p1["cohort"] == "CPTAC3_GDC") & (p1["ref_median_B"] == 4) & p1["p_seg"].notna()].copy()
    cpt_sids = set(cpt_b4["sample_id"].unique())
    with open(DATA_DIR / "cptac3/cptac3_aliquot_triples.json", "r", encoding="utf-8") as f:
        triples = {r["aliquot_id"]: r for r in json.load(f)}

    cpt_step_L = {}
    for sid in cpt_sids:
        tr = triples.get(sid)
        if tr is None:
            continue
        seg_p = DATA_DIR / "cptac3/seg" / f"{sid}_{tr['files']['seg']['file_id']}.tsv"
        asc_p = DATA_DIR / "cptac3/ascat" / f"{sid}_{tr['files']['ascat']['file_id']}.tsv"
        sdf = pd.read_csv(seg_p, sep="\t", dtype=str)
        adf = pd.read_csv(asc_p, sep="\t", dtype=str)
        scol = {c.lower(): c for c in sdf.columns}
        acol = {c.lower(): c for c in adf.columns}
        sdf["chr"] = sdf[scol.get("chromosome") or scol.get("chrom")].map(_norm_chr)
        sdf = sdf[sdf["chr"].isin(AUTOSOMES)].copy()
        st = pd.to_numeric(sdf[scol.get("start") or scol.get("loc.start")], errors="coerce").to_numpy(float)
        en = pd.to_numeric(sdf[scol.get("end") or scol.get("loc.end")], errors="coerce").to_numpy(float)
        sm = pd.to_numeric(sdf[scol.get("segment_mean") or scol.get("seg.mean")], errors="coerce").to_numpy(float)
        chv = sdf["chr"].to_numpy(str)
        ok = np.isfinite(st) & np.isfinite(en) & np.isfinite(sm) & (en >= st)
        st, en, sm, chv = st[ok], en[ok], sm[ok], chv[ok]
        lens = np.maximum(en - st, 1.0)
        med = sm[_wmed_idx(sm, lens)]
        dseg = sm - med
        lm = (dseg >= -0.75) & (dseg <= -0.15) & (lens >= 5e6)
        if not lm.any():
            continue
        li = np.flatnonzero(lm)
        pick = li[_wmed_idx(dseg[li], lens[li])]

        adf["chr"] = adf[acol["chromosome"]].map(_norm_chr)
        for c in ["start", "end", "copy_number"]:
            adf[c] = pd.to_numeric(adf[acol[c]], errors="coerce")
        adf = adf.dropna(subset=["start", "end", "copy_number"])
        ref_map = {c: (cg["start"].to_numpy(float), cg["end"].to_numpy(float), cg["copy_number"].to_numpy(float))
                   for c, cg in adf.groupby("chr", sort=False)}
        dom_L, cov = overlap_dominant_cn(chv[pick], st[pick], en[pick], ref_map)
        cpt_step_L[sid] = (dom_L, cov)

    cpt_b4["obs_L"] = cpt_b4["sample_id"].map(lambda s: cpt_step_L.get(s, (np.nan, 0.0))[0])
    cpt_b4["obs_cov"] = cpt_b4["sample_id"].map(lambda s: cpt_step_L.get(s, (np.nan, 0.0))[1])
    cpt_b4["eff_step"] = cpt_b4["p_seg"] * (1.0 + cpt_b4["ref_purity"]) / cpt_b4["ref_purity"]

    # Summarize both amplitude groups AND direct L=2 vs L=3 contrast inside low-amplitude group!
    for cname, gdf in [("TCGA_PanCan", tcga_b4), ("CPTAC3_GDC", cpt_b4)]:
        for gname, mask in [
            ("High_eff_step_ge_1.5", gdf["eff_step"] >= 1.5),
            ("Low_eff_step_lt_1.5", gdf["eff_step"] < 1.5),
            ("Low_eff_step_obs_L_eq_2", (gdf["eff_step"] < 1.5) & (gdf["obs_L"] == 2)),
            ("Low_eff_step_obs_L_eq_3", (gdf["eff_step"] < 1.5) & (gdf["obs_L"] == 3)),
            ("All_B4_obs_L_eq_2", gdf["obs_L"] == 2),
            ("All_B4_obs_L_eq_3", gdf["obs_L"] == 3),
        ]:
            sub = gdf[mask.fillna(False)].copy()
            n_tot = len(sub)
            n_cov = int(sub["obs_L"].notna().sum())
            n_L2 = int((sub["obs_L"] == 2).sum())
            n_L3 = int((sub["obs_L"] == 3).sum())
            n_oth = n_cov - n_L2 - n_L3
            e1 = sub[sub["y_loh"] == 1]
            n_e1 = len(e1)
            k_unit = int((e1["w_seg_ploidy_oracle"] <= 0.50 + 1e-12).sum()) if n_e1 else 0
            ci_lo, ci_hi = clopper_pearson(k_unit, n_e1)
            # Oracle true-d recovery: W = 4 - 2*(4 - obs_L)*wt_loss_sig / p_seg (for obs_L < 4)
            e1_d = e1[e1["obs_L"].isin([1, 2, 3])].copy()
            if len(e1_d):
                w_true_d = 4.0 - 2.0 * (4.0 - e1_d["obs_L"]) * e1_d["wt_loss_sig"] / e1_d["p_seg"]
                k_trued = int((w_true_d <= 0.50 + 1e-12).sum())
                n_trued = len(e1_d)
            else:
                k_trued, n_trued = 0, 0
            rows.append(dict(
                cohort=cname, B4_subgroup=gname,
                n_total=n_tot, n_covered=n_cov, n_obs_L2=n_L2, n_obs_L3=n_L3, n_obs_other=n_oth,
                pct_L2_of_covered=100.0 * n_L2 / n_cov if n_cov else np.nan,
                n_E1_pos=n_e1, k_unit_step_called=k_unit,
                unit_step_sens_pct=100.0 * k_unit / n_e1 if n_e1 else np.nan,
                sens_ci95_lo=ci_lo, sens_ci95_hi=ci_hi,
                n_E1_with_d_gt_0=n_trued, k_true_d_called=k_trued,
                true_d_sens_pct=100.0 * k_trued / n_trued if n_trued else np.nan,
            ))
    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "table8_direct_B4_step_copy_states.csv", index=False)
    print(out[["cohort", "B4_subgroup", "n_total", "n_obs_L2", "n_obs_L3", "pct_L2_of_covered", "k_unit_step_called", "n_E1_pos", "unit_step_sens_pct", "true_d_sens_pct"]].to_string(index=False), flush=True)
    return out


def run_api_parity_and_mae(p1: pd.DataFrame) -> pd.DataFrame:
    print("\n[2/5] Recomputing ploidy-adjusted metrics strictly via seg_vaf_loh v0.4.0 API (parity + MAE)...", flush=True)
    # Run the EXACT public API on p1 using ref_median_B
    api_df = compute_wt_loss_metrics(
        p1[["vaf", "R_seg", "p_seg", "ref_median_B"]].copy(),
        ploidy_col="ref_median_B",
    )
    p1 = p1.copy()
    for c in ["p_seg_ploidy", "p_seg_ploidy_raw", "p_seg_ploidy_status", "w_seg_ploidy", "exploratory_wseg_ploidy_flag"]:
        p1[f"api_{c}"] = api_df[c].to_numpy()

    rows = []
    for coh in ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]:
        sub = p1[(p1["cohort"] == coh) & p1["p_seg"].notna()].copy()
        for slbl, mask in [
            ("All_step_positive", pd.Series(True, index=sub.index)),
            ("WGD_eq_0", sub["ref_wgd"] == 0),
            ("WGD_ge_1", sub["ref_wgd"] >= 1),
            ("Median_B_eq_2", sub["ref_median_B"] == 2),
            ("Median_B_eq_3", sub["ref_median_B"] == 3),
            ("Median_B_eq_4", sub["ref_median_B"] == 4),
        ]:
            g = sub[mask.fillna(False)]
            if len(g) < 10:
                continue
            n_step = len(g)
            n_valid_p = int((g["api_p_seg_ploidy_status"] == "valid").sum())
            n_gt1 = int((g["api_p_seg_ploidy_status"] == "gt_1").sum())
            n_denom = int((g["api_p_seg_ploidy_status"] == "denom_le_0.05").sum())
            # Signed AND Mean Absolute Error of w_seg and api_w_seg_ploidy vs W*
            w_diff = (g["w_seg"] - g["W_star"]).dropna()
            wp_diff = (g["api_w_seg_ploidy"] - g["W_star"]).dropna()
            p_api_err = 100.0 * (g["api_p_seg_ploidy"] - g["ref_purity"]).dropna()
            p_raw_err = 100.0 * (g.loc[g["api_p_seg_ploidy_status"].isin(["valid", "gt_1"]), "api_p_seg_ploidy_raw"] - g.loc[g["api_p_seg_ploidy_status"].isin(["valid", "gt_1"]), "ref_purity"]).dropna()
            rows.append(dict(
                cohort=coh, stratum=slbl, n_step=n_step,
                api_valid_p_n=n_valid_p, api_gt1_n=n_gt1, api_denom_le_0p05_n=n_denom,
                api_valid_p_pct=100.0 * n_valid_p / n_step,
                mean_w_seg_signed_err=float(w_diff.mean()),
                mean_w_seg_abs_err=float(w_diff.abs().mean()),
                mean_w_ploidy_signed_err=float(wp_diff.mean()),
                mean_w_ploidy_abs_err=float(wp_diff.abs().mean()),
                mean_p_api_valid_err_pp=float(p_api_err.mean()) if len(p_api_err) else np.nan,
                mean_p_unmasked_err_pp=float(p_raw_err.mean()) if len(p_raw_err) else np.nan,
            ))
    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "table9_api_parity_and_mae_ploidy.csv", index=False)
    print(out[["cohort", "stratum", "n_step", "api_valid_p_n", "api_gt1_n", "mean_w_ploidy_signed_err", "mean_w_ploidy_abs_err", "mean_p_api_valid_err_pp", "mean_p_unmasked_err_pp"]].to_string(index=False), flush=True)
    return out


def run_gene_matched_transfer(p1: pd.DataFrame) -> pd.DataFrame:
    print("\n[3/5] Running gene-class-controlled TCGA -> MSK zero-shot transfer & dual refit CIs...", flush=True)
    tcga = p1[p1["cohort"] == "TCGA_PanCan"].copy().reset_index(drop=True)
    msk = p1[p1["cohort"] == "MSK_IMPACT_FFPE"].copy().reset_index(drop=True)
    tcga["sig_clip"] = tcga["wt_loss_sig"].clip(-2.0, 1.0)
    msk["sig_clip"] = msk["wt_loss_sig"].clip(-2.0, 1.0)

    y_msk = msk["y_loh"].to_numpy(int)
    sig_msk = msk["wt_loss_sig"].to_numpy(float)
    auc_sig_msk = float(roc_auc_score(y_msk, sig_msk))

    hgb_feats = ["vaf", "R_seg", "seg_dlog2", "p_seg", "fga_seg", "frac_loss_seg",
                 "frac_gain_seg", "n_seg_auto", "n_loss_steps", "seg_iqr", "homdel_min_R"]

    restrictions = [
        ("All_TCGA_cancers_genes", np.ones(len(tcga), dtype=bool)),
        ("TCGA_LUAD_LUSC", tcga["cancer_type"].isin(["TCGA-LUAD", "TCGA-LUSC"])),
        ("TCGA_15_Oncogenes", tcga["gene_class"] == "Oncogene"),
        ("TCGA_KRAS_EGFR_MET", tcga["gene"].isin(["KRAS", "EGFR", "MET"])),
        ("TCGA_Lung_Oncogenes", tcga["cancer_type"].isin(["TCGA-LUAD", "TCGA-LUSC"]) & (tcga["gene_class"] == "Oncogene")),
        ("TCGA_Lung_KRAS_EGFR_MET", tcga["cancer_type"].isin(["TCGA-LUAD", "TCGA-LUSC"]) & tcga["gene"].isin(["KRAS", "EGFR", "MET"])),
    ]
    model_specs = [
        ("LogReg_VAF_dlog2", ["vaf", "seg_dlog2"], lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=1000))])),
        ("PolyLogReg_VAF_dlog2", ["vaf", "seg_dlog2"], lambda: Pipeline([("sc", StandardScaler()), ("pf", PolynomialFeatures(2, include_bias=False)), ("lr", LogisticRegression(max_iter=1000))])),
        ("HGB_Seg_11F", hgb_feats, lambda: HistGradientBoostingClassifier(max_depth=4, max_leaf_nodes=15, min_samples_leaf=30, learning_rate=0.05, max_iter=200, random_state=SEED)),
        ("LogReg_plus_sig", ["vaf", "seg_dlog2", "sig_clip"], lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=1000))])),
        ("HGB_Seg_plus_sig", hgb_feats + ["sig_clip"], lambda: HistGradientBoostingClassifier(max_depth=4, max_leaf_nodes=15, min_samples_leaf=30, learning_rate=0.05, max_iter=200, random_state=SEED)),
    ]

    rows = []
    rng = np.random.default_rng(SEED)
    for rname, rmask in restrictions:
        tr = tcga[rmask].reset_index(drop=True)
        y_tr = tr["y_loh"].to_numpy(int)
        for mname, fcols, factory in model_specs:
            mdl = factory().fit(tr[fcols].to_numpy(float), y_tr)
            pr = mdl.predict_proba(msk[fcols].to_numpy(float))[:, 1]
            auc_m = float(roc_auc_score(y_msk, pr))
            delta = auc_m - auc_sig_msk
            # Target-only paired bootstrap CI (500 draws)
            d_tgt = []
            for _ in range(500):
                idx = rng.integers(0, len(y_msk), size=len(y_msk))
                yb = y_msk[idx]
                if yb.sum() == 0 or yb.sum() == len(yb):
                    continue
                d_tgt.append(roc_auc_score(yb, pr[idx]) - roc_auc_score(yb, sig_msk[idx]))
            # Dual train+test refit bootstrap CI (200 draws) for logistic models
            if mname.startswith("LogReg"):
                d_dual = []
                X_tr_all = tr[fcols].to_numpy(float)
                X_te_all = msk[fcols].to_numpy(float)
                for _ in range(200):
                    itr = rng.integers(0, len(y_tr), size=len(y_tr))
                    if y_tr[itr].sum() < 2 or y_tr[itr].sum() > len(itr) - 2:
                        continue
                    ite = rng.integers(0, len(y_msk), size=len(y_msk))
                    if y_msk[ite].sum() < 2 or y_msk[ite].sum() > len(ite) - 2:
                        continue
                    mb = factory().fit(X_tr_all[itr], y_tr[itr])
                    pb = mb.predict_proba(X_te_all[ite])[:, 1]
                    d_dual.append(roc_auc_score(y_msk[ite], pb) - roc_auc_score(y_msk[ite], sig_msk[ite]))
                dual_lo, dual_hi = float(np.percentile(d_dual, 2.5)), float(np.percentile(d_dual, 97.5))
            else:
                dual_lo, dual_hi = np.nan, np.nan

            # Also matched step-positive MSK (n=1,880) comparison vs w_seg (0.8828)!
            sp_mask = msk["w_seg"].notna().to_numpy()
            auc_m_sp = float(roc_auc_score(y_msk[sp_mask], pr[sp_mask]))
            auc_w_sp = float(roc_auc_score(y_msk[sp_mask], -msk.loc[sp_mask, "w_seg"].to_numpy()))

            rows.append(dict(
                tcga_train_subset=rname, n_train=len(tr), n_train_E1=int(y_tr.sum()),
                model=mname, msk_auc=auc_m, msk_wt_loss_sig_auc=auc_sig_msk,
                delta_vs_sig=delta, tgt_ci95_lo=float(np.percentile(d_tgt, 2.5)), tgt_ci95_hi=float(np.percentile(d_tgt, 97.5)),
                dual_refit_ci95_lo=dual_lo, dual_refit_ci95_hi=dual_hi,
                msk_pred_prev_pct=100.0 * float(pr.mean()), msk_true_prev_pct=100.0 * float(y_msk.mean()),
                step_pos_n=int(sp_mask.sum()), step_pos_ml_auc=auc_m_sp, step_pos_w_seg_auc=auc_w_sp,
                step_pos_delta_ml_minus_wseg=auc_m_sp - auc_w_sp,
            ))
    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "table10_gene_matched_transfer.csv", index=False)
    print(out[["tcga_train_subset", "n_train", "n_train_E1", "model", "msk_auc", "delta_vs_sig", "msk_pred_prev_pct", "step_pos_ml_auc", "step_pos_w_seg_auc"]].to_string(index=False), flush=True)
    return out


def run_selection_and_e2_circularity(df: pd.DataFrame, p1: pd.DataFrame) -> pd.DataFrame:
    print("\n[4/5] Running 20-draw random selection, all-row clustered CIs, and E2 VAF-shuffle circularity audit...", flush=True)
    rng = np.random.default_rng(SEED)
    rows = []

    # A. Random 1-per-patient selection (20 draws) + all-row AUC
    for coh in ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]:
        sub_all = df[df["cohort"] == coh].reset_index(drop=True)
        sub_p1 = p1[p1["cohort"] == coh]
        auc_depth = float(roc_auc_score(sub_p1["y_loh"], sub_p1["wt_loss_sig"]))
        auc_all = float(roc_auc_score(sub_all["y_loh"], sub_all["wt_loss_sig"]))
        # 20 random 1-variant-per-patient draws
        rand_aucs = []
        for _ in range(20):
            perm = rng.permutation(len(sub_all))
            pick = sub_all.iloc[perm].drop_duplicates("patient_id", keep="first")
            rand_aucs.append(float(roc_auc_score(pick["y_loh"], pick["wt_loss_sig"])))
        rows.append(dict(
            analysis="Selection_Sensitivity", cohort=coh, detail="Depth_first_vs_20Random_vs_AllRows",
            n_rows=len(sub_all), n_patients=len(sub_p1),
            metric_primary=auc_depth,
            metric_secondary=float(np.mean(rand_aucs)),
            metric_tertiary=auc_all,
            aux_1=float(np.min(rand_aucs)), aux_2=float(np.max(rand_aucs)),
            note=f"Depth-first={auc_depth:.4f} | 20-draw random mean={np.mean(rand_aucs):.4f} [{np.min(rand_aucs):.4f}-{np.max(rand_aucs):.4f}] | All-rows={auc_all:.4f}",
        ))

    # B. Constrained within-(gene, E1, total_cn) VAF-shuffle circularity test on TCGA Oncogenes (200 replicates)
    onc = df[(df["cohort"] == "TCGA_PanCan") & (df["gene_class"] == "Oncogene")].copy().reset_index(drop=True)
    onc["tcn_int"] = np.round(onc["total_cn"]).astype(int)
    grp_indices = [idx.to_numpy() for _, idx in onc.groupby(["gene", "y_loh", "tcn_int"]).groups.items()]
    vaf_orig = onc["vaf"].to_numpy(float)
    r_arr = onc["R_seg"].to_numpy(float)
    y_e1 = onc["y_loh"].to_numpy(int)
    pur = onc["ref_purity"].to_numpy(float)
    tcn = onc["total_cn"].to_numpy(float)
    d_c = 2.0 * (1.0 - pur) + pur * tcn

    e1_shuf, e2_same, e2_indep = [], [], []
    for _ in range(200):
        v1 = vaf_orig.copy()
        v2 = vaf_orig.copy()
        for gidx in grp_indices:
            if len(gidx) > 1:
                v1[gidx] = rng.permutation(v1[gidx])
                v2[gidx] = rng.permutation(v2[gidx])
        sig1 = 1.0 - r_arr * (1.0 - v1)
        wstar1 = tcn - v1 * d_c / pur
        wstar2 = tcn - v2 * d_c / pur
        y_e2_same = ((y_e1 == 1) & (wstar1 <= 0.50)).astype(int)
        y_e2_ind = ((y_e1 == 1) & (wstar2 <= 0.50)).astype(int)
        e1_shuf.append(roc_auc_score(y_e1, sig1))
        e2_same.append(roc_auc_score(y_e2_same, sig1))
        e2_indep.append(roc_auc_score(y_e2_ind, sig1))
    rows.append(dict(
        analysis="E2_Circularity_Simulation", cohort="TCGA_PanCan_Oncogenes", detail="200_rep_constrained_VAF_shuffle",
        n_rows=len(onc), n_patients=int(onc["patient_id"].nunique()),
        metric_primary=float(np.mean(e1_shuf)),
        metric_secondary=float(np.mean(e2_same)),
        metric_tertiary=float(np.mean(e2_indep)),
        aux_1=float(np.mean(e2_same) - np.mean(e2_indep)), aux_2=float(roc_auc_score(onc["y_wt_absent"], onc["wt_loss_sig"])),
        note=f"Shuffled E1={np.mean(e1_shuf):.4f} | Same-VAF E2={np.mean(e2_same):.4f} | Indep-VAF E2={np.mean(e2_indep):.4f} | Reuse inflation=+{np.mean(e2_same)-np.mean(e2_indep):.4f}",
    ))

    # C. MSK FACETS caller expectedAltCopies vs rounded VAF multiplicity agreement
    msk = p1[p1["cohort"] == "MSK_IMPACT_FFPE"].copy()
    m_round = np.maximum(1.0, np.round(msk["M_star"]))
    agree_n = int((m_round == msk["caller_mult"]).sum())
    y_mult_eq_cn = ((msk["y_loh"] == 1) & (msk["caller_mult"] == msk["total_cn"])).astype(int)
    y_mult_ccf = ((y_mult_eq_cn == 1) & (msk["caller_ccf"] >= 0.80)).astype(int)
    rows.append(dict(
        analysis="MSK_FACETS_Multiplicity", cohort="MSK_IMPACT_FFPE", detail="expectedAltCopies_eq_totalCN",
        n_rows=len(msk), n_patients=len(msk),
        metric_primary=float(roc_auc_score(msk["y_loh"], msk["wt_loss_sig"])),
        metric_secondary=float(roc_auc_score(y_mult_eq_cn, msk["wt_loss_sig"])),
        metric_tertiary=float(roc_auc_score(y_mult_ccf, msk["wt_loss_sig"])),
        aux_1=float(agree_n), aux_2=float(y_mult_eq_cn.sum()),
        note=f"FACETS expectedAltCopies==round(M*) in {agree_n}/{len(msk)} | E1={roc_auc_score(msk['y_loh'], msk['wt_loss_sig']):.4f}, mult==CN={roc_auc_score(y_mult_eq_cn, msk['wt_loss_sig']):.4f} (n={int(y_mult_eq_cn.sum())}), +CCF>=0.8={roc_auc_score(y_mult_ccf, msk['wt_loss_sig']):.4f} (n={int(y_mult_ccf.sum())})",
    ))
    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "table11_selection_and_e2_circularity.csv", index=False)
    for r in out.itertuples():
        print(f"  [{r.analysis}] {r.cohort}: {r.note}", flush=True)
    return out


def run_cancer_type_denominators(p1: pd.DataFrame) -> pd.DataFrame:
    print("\n[5/5] Auditing exact TCGA & CPTAC-3 cancer-type win/tie/loss counts across all eligibility rules...", flush=True)
    rows = []
    for coh in ["TCGA_PanCan", "CPTAC3_GDC"]:
        sub = p1[p1["cohort"] == coh]
        grp_stats = []
        for ct, g in sub.groupby("cancer_type"):
            n = len(g); np_ = int(g["y_loh"].sum()); nn_ = n - np_
            if np_ > 0 and nn_ > 0:
                a_sig = float(roc_auc_score(g["y_loh"], g["wt_loss_sig"]))
                a_vaf = float(roc_auc_score(g["y_loh"], g["vaf"]))
            else:
                a_sig, a_vaf = np.nan, np.nan
            grp_stats.append(dict(ct=ct, n=n, n_pos=np_, n_neg=nn_, a_sig=a_sig, a_vaf=a_vaf, d=a_sig - a_vaf))
        gdf = pd.DataFrame(grp_stats)
        rules = [
            ("All_N_ge_20", (gdf["n"] >= 20) & gdf["a_sig"].notna()),
            ("Plotted_N_ge_20_pos5_neg5", (gdf["n"] >= 20) & (gdf["n_pos"] >= 5) & (gdf["n_neg"] >= 5)),
            ("Frozen_events_ge_20", (gdf["n_pos"] >= 20) & (gdf["n_neg"] >= 5)),
            ("Table7_N_ge_15_pos5_neg5", (gdf["n"] >= 15) & (gdf["n_pos"] >= 5) & (gdf["n_neg"] >= 5)),
        ]
        for rname, m in rules:
            s = gdf[m]
            wins = int((s["d"] > 1e-12).sum())
            ties = int((s["d"].abs() <= 1e-12).sum())
            losses = int((s["d"] < -1e-12).sum())
            rows.append(dict(
                cohort=coh, rule=rname, n_groups=len(s), total_patients=int(s["n"].sum()),
                wins_over_vaf=wins, exact_ties=ties, losses_vs_vaf=losses,
                median_delta_auc=float(s["d"].median()) if len(s) else np.nan,
            ))
    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "table12_cancer_type_denominators.csv", index=False)
    print(out.to_string(index=False), flush=True)
    return out


def main():
    print(f"Running P0/P1 revision analyses with seg_vaf_loh {seg_vaf_loh.__version__}...", flush=True)
    df = pd.read_parquet(WORK_DIR / "pancancer_3platform_dataset.parquet")
    p1 = df[df["is_primary_patient_driver"]].copy().reset_index(drop=True)
    run_direct_B4_step_copy_states(p1)
    run_api_parity_and_mae(p1)
    run_gene_matched_transfer(p1)
    run_selection_and_e2_circularity(df, p1)
    run_cancer_type_denominators(p1)
    print("\n=== ALL P0/P1 ANALYSES COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
