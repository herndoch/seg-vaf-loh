import os
"""
09_run_rev3_addendum_analyses.py
Computes all Revision 3 addendum analyses directly from local datasets and writes
strictly ZERO-PHI aggregate tables into `results/`:
  1. Upgrades `table8_direct_B4_step_copy_states.csv` with:
     - E1-negative denominators, False Positives, FPR, PPV for both unit-step & oracle true-d
     - Sensitivity/FPR restricted to >=90% reference overlap & untied selected amplitude
     - Sensitivity restricted to valid adjusted-purity inversions (p_seg_ploidy_status == 'valid')
     - Mean, median, 5%-trimmed mean, and MAE of (w_seg_ploidy - W*) within L=2 and L=3
  2. Creates `table13_rev3_paired_cis_and_clustered_bootstraps.csv` containing:
     - Step-positive MSK (n=1,880) 2,000-resample paired bootstrap CIs: w_seg vs wt_loss_sig
       and vs ALL 30 TCGA-trained transfer models (explicitly exposing 0.8723 & 0.8696!)
     - 2,000-resample patient-clustered bootstrap 95% CIs on all 21,396 rows & gene classes
     - Matched-denominator B=2, C=2 & C>=3 step-positive vs all-row comparisons
     - Frozen-feature original-protocol ML control (raw R_seg & 5-feature HGB)
     - Exact MSK rounded B==4 (16/130) vs continuous ploidy >= 3.5 (20/139) reconciliation
  3. Clarifies `max(1, round(M*))` floor notation in `table11_selection_and_e2_circularity.csv`.
"""
import sys
import json
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, trim_mean
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler, PolynomialFeatures
from sklearn.pipeline import Pipeline
from sklearn.ensemble import HistGradientBoostingClassifier

warnings.filterwarnings("ignore")

REPO_SRC = os.environ.get("SEG_VAF_LOH_SRC", "./src")
sys.path.insert(0, REPO_SRC)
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


def _wmed_idx_and_tie(vals: np.ndarray, weights: np.ndarray) -> tuple[int, bool]:
    order = np.argsort(vals, kind="mergesort")
    w = weights[order]
    cdf = np.cumsum(w) / np.sum(w)
    pos = int(np.searchsorted(cdf, 0.5, side="left"))
    idx = int(order[min(pos, len(order) - 1)])
    chosen_v = vals[idx]
    is_tied = int(np.sum(np.isclose(vals, chosen_v, rtol=0, atol=1e-12))) > 1
    return idx, is_tied


def clopper_pearson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    ci = binomtest(int(k), int(n)).proportion_ci(confidence_level=0.95, method="exact")
    return (100.0 * ci.low, 100.0 * ci.high)


def overlap_dominant_cn_detail(chrom: str, st: float, en: float, ref_by_chr: dict) -> tuple[float, float, float]:
    """Return (dominant CN by bp overlap, total fraction covered, fraction covered by dominant CN)."""
    arr = ref_by_chr.get(chrom)
    if arr is None:
        return (np.nan, 0.0, 0.0)
    r_st, r_en, r_cn = arr
    ov = np.minimum(en, r_en) - np.maximum(st, r_st)
    m = ov > 0
    if not m.any():
        return (np.nan, 0.0, 0.0)
    span = max(en - st, 1.0)
    cov_tot = float(ov[m].sum() / span)
    by_cn = {}
    for bplen, cn in zip(ov[m], r_cn[m]):
        cn_i = int(round(cn))
        by_cn[cn_i] = by_cn.get(cn_i, 0.0) + float(bplen)
    dom_cn, dom_bp = max(by_cn.items(), key=lambda kv: kv[1])
    return (float(dom_cn), cov_tot, float(dom_bp / span))


def build_upgraded_table8(p1: pd.DataFrame) -> pd.DataFrame:
    print("[1/4] Upgrading Table 8 with FPR, PPV, >=90% overlap check, valid-purity check & trimmed means...", flush=True)
    # Run v0.4.1 API on p1 to get exact p_seg_ploidy_status
    api_in = pd.DataFrame({
        "vaf": p1["vaf"].to_numpy(float),
        "R_seg": p1["R_seg"].to_numpy(float),
        "p_seg": p1["p_seg"].to_numpy(float),
        "ref_median_B": p1["ref_median_B"].to_numpy(float),
    }, index=p1.index)
    api_out = compute_wt_loss_metrics(api_in, ploidy_col="ref_median_B")
    p1 = p1.copy()
    p1["api_p_status"] = api_out["p_seg_ploidy_status"].to_numpy()
    p1["api_w_ploidy"] = api_out["w_seg_ploidy"].to_numpy(float)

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

    tcga_info = {}
    for sid, g in seg_raw[seg_raw["chr"].isin(AUTOSOMES)].groupby("s15", sort=False):
        st = g["Start"].to_numpy(float); en = g["End"].to_numpy(float); sm = g["Segment_Mean"].to_numpy(float)
        chv = g["chr"].to_numpy(str)
        lens = np.maximum(en - st, 1.0)
        med = sm[_wmed_idx_and_tie(sm, lens)[0]]
        dseg = sm - med
        lm = (dseg >= -0.75) & (dseg <= -0.15) & (lens >= 5e6)
        if not lm.any():
            continue
        li = np.flatnonzero(lm)
        loc_idx, is_tied = _wmed_idx_and_tie(dseg[li], lens[li])
        pick = li[loc_idx]
        dom_L, cov_tot, cov_dom = overlap_dominant_cn_detail(chv[pick], st[pick], en[pick], abs_idx.get(sid, {}))
        tcga_info[sid] = (dom_L, cov_tot, cov_dom, is_tied)

    tcga_b4["obs_L"] = tcga_b4["sample_id"].map(lambda s: tcga_info.get(s, (np.nan, 0.0, 0.0, False))[0])
    tcga_b4["obs_cov"] = tcga_b4["sample_id"].map(lambda s: tcga_info.get(s, (np.nan, 0.0, 0.0, False))[1])
    tcga_b4["obs_dom_cov"] = tcga_b4["sample_id"].map(lambda s: tcga_info.get(s, (np.nan, 0.0, 0.0, False))[2])
    tcga_b4["step_tied"] = tcga_b4["sample_id"].map(lambda s: tcga_info.get(s, (np.nan, 0.0, 0.0, False))[3])
    tcga_b4["eff_step"] = tcga_b4["p_seg"] * (1.0 + tcga_b4["ref_purity"]) / tcga_b4["ref_purity"]

    # ---- CPTAC-3 B=4 ----
    cpt_b4 = p1[(p1["cohort"] == "CPTAC3_GDC") & (p1["ref_median_B"] == 4) & p1["p_seg"].notna()].copy()
    cpt_sids = set(cpt_b4["sample_id"].unique())
    with open(DATA_DIR / "cptac3/cptac3_aliquot_triples.json", "r", encoding="utf-8") as f:
        triples = {r["aliquot_id"]: r for r in json.load(f)}

    cpt_info = {}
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
        med = sm[_wmed_idx_and_tie(sm, lens)[0]]
        dseg = sm - med
        lm = (dseg >= -0.75) & (dseg <= -0.15) & (lens >= 5e6)
        if not lm.any():
            continue
        li = np.flatnonzero(lm)
        loc_idx, is_tied = _wmed_idx_and_tie(dseg[li], lens[li])
        pick = li[loc_idx]

        adf["chr"] = adf[acol.get("chromosome") or acol.get("chrom")].map(_norm_chr)
        adf = adf[adf["chr"].isin(AUTOSOMES)].copy()
        ast = pd.to_numeric(adf[acol["start"]], errors="coerce")
        aen = pd.to_numeric(adf[acol["end"]], errors="coerce")
        acn = pd.to_numeric(adf[acol["copy_number"]], errors="coerce")
        adf = adf.assign(ast=ast, aen=aen, acn=acn).dropna(subset=["ast", "aen", "acn"])
        ref_idx = {c: (cg["ast"].to_numpy(float), cg["aen"].to_numpy(float), cg["acn"].to_numpy(float))
                   for c, cg in adf.groupby("chr", sort=False)}
        dom_L, cov_tot, cov_dom = overlap_dominant_cn_detail(chv[pick], st[pick], en[pick], ref_idx)
        cpt_info[sid] = (dom_L, cov_tot, cov_dom, is_tied)

    cpt_b4["obs_L"] = cpt_b4["sample_id"].map(lambda s: cpt_info.get(s, (np.nan, 0.0, 0.0, False))[0])
    cpt_b4["obs_cov"] = cpt_b4["sample_id"].map(lambda s: cpt_info.get(s, (np.nan, 0.0, 0.0, False))[1])
    cpt_b4["obs_dom_cov"] = cpt_b4["sample_id"].map(lambda s: cpt_info.get(s, (np.nan, 0.0, 0.0, False))[2])
    cpt_b4["step_tied"] = cpt_b4["sample_id"].map(lambda s: cpt_info.get(s, (np.nan, 0.0, 0.0, False))[3])
    cpt_b4["eff_step"] = cpt_b4["p_seg"] * (1.0 + cpt_b4["ref_purity"]) / cpt_b4["ref_purity"]

    rows = []
    for coh_name, df_b4 in [("TCGA_PanCan", tcga_b4), ("CPTAC3_GDC", cpt_b4)]:
        df_b4["w_unit_adj"] = df_b4["w_seg"] + 2.0
        d_obs = 4.0 - df_b4["obs_L"]
        df_b4["w_true_d"] = np.where(d_obs > 0, 4.0 - d_obs * (2.0 - df_b4["w_seg"]), np.nan)
        df_b4["err_unit"] = df_b4["w_unit_adj"] - df_b4["W_star"]

        subgroups = [
            ("High_eff_step_ge_1.5", df_b4["eff_step"] >= 1.5),
            ("Low_eff_step_lt_1.5", df_b4["eff_step"] < 1.5),
            ("Low_eff_step_obs_L_eq_2", (df_b4["eff_step"] < 1.5) & (df_b4["obs_L"] == 2)),
            ("Low_eff_step_obs_L_eq_3", (df_b4["eff_step"] < 1.5) & (df_b4["obs_L"] == 3)),
            ("All_B4_obs_L_eq_2", df_b4["obs_L"] == 2),
            ("All_B4_obs_L_eq_3", df_b4["obs_L"] == 3),
            ("All_B4_obs_L_eq_2_cov90_untied", (df_b4["obs_L"] == 2) & (df_b4["obs_dom_cov"] >= 0.90) & (~df_b4["step_tied"])),
            ("All_B4_obs_L_eq_2_valid_p", (df_b4["obs_L"] == 2) & (df_b4["api_p_status"] == "valid")),
        ]
        for sname, mask in subgroups:
            sub = df_b4[mask]
            cov = sub[sub["obs_L"].notna()]
            n_cov = len(cov)
            n_l2 = int((cov["obs_L"] == 2).sum())
            n_l3 = int((cov["obs_L"] == 3).sum())
            n_oth = int(n_cov - n_l2 - n_l3)

            pos = sub[sub["y_loh"] == 1]
            neg = sub[sub["y_loh"] == 0]
            k_tp_u = int((pos["w_unit_adj"] <= 0.50 + 1e-12).sum())
            k_fp_u = int((neg["w_unit_adj"] <= 0.50 + 1e-12).sum())
            u_sens = 100.0 * k_tp_u / len(pos) if len(pos) else np.nan
            u_fpr = 100.0 * k_fp_u / len(neg) if len(neg) else np.nan
            u_ppv = 100.0 * k_tp_u / (k_tp_u + k_fp_u) if (k_tp_u + k_fp_u) else np.nan
            lo, hi = clopper_pearson(k_tp_u, len(pos))

            pos_d = pos[pos["w_true_d"].notna()]
            neg_d = neg[neg["w_true_d"].notna()]
            k_tp_d = int((pos_d["w_true_d"] <= 0.50 + 1e-12).sum())
            k_fp_d = int((neg_d["w_true_d"] <= 0.50 + 1e-12).sum())
            d_sens = 100.0 * k_tp_d / len(pos_d) if len(pos_d) else np.nan
            d_fpr = 100.0 * k_fp_d / len(neg_d) if len(neg_d) else np.nan
            d_ppv = 100.0 * k_tp_d / (k_tp_d + k_fp_d) if (k_tp_d + k_fp_d) else np.nan

            errs = sub["err_unit"].dropna().to_numpy(float)
            m_err = float(np.mean(errs)) if len(errs) else np.nan
            med_err = float(np.median(errs)) if len(errs) else np.nan
            t5_err = float(trim_mean(errs, 0.05)) if len(errs) >= 10 else np.nan
            mae_err = float(np.mean(np.abs(errs))) if len(errs) else np.nan

            rows.append({
                "cohort": coh_name,
                "B4_subgroup": sname,
                "n_total": len(sub),
                "n_covered": n_cov,
                "n_obs_L2": n_l2,
                "n_obs_L3": n_l3,
                "n_obs_other": n_oth,
                "pct_L2_of_covered": (100.0 * n_l2 / n_cov) if n_cov else np.nan,
                "n_E1_pos": len(pos),
                "k_unit_step_called": k_tp_u,
                "unit_step_sens_pct": u_sens,
                "sens_ci95_lo": lo,
                "sens_ci95_hi": hi,
                "n_E1_neg": len(neg),
                "k_unit_step_fp": k_fp_u,
                "unit_step_fpr_pct": u_fpr,
                "unit_step_ppv_pct": u_ppv,
                "n_E1_with_d_gt_0": len(pos_d),
                "k_true_d_called": k_tp_d,
                "true_d_sens_pct": d_sens,
                "n_E1_neg_d_gt_0": len(neg_d),
                "k_true_d_fp": k_fp_d,
                "true_d_fpr_pct": d_fpr,
                "true_d_ppv_pct": d_ppv,
                "mean_w_ploidy_err": m_err,
                "median_w_ploidy_err": med_err,
                "trim5_w_ploidy_err": t5_err,
                "mae_w_ploidy_err": mae_err,
            })

    out = pd.DataFrame(rows)
    out.to_csv(RES_DIR / "table8_direct_B4_step_copy_states.csv", index=False)
    for _, r in out[out["B4_subgroup"].isin(["All_B4_obs_L_eq_2", "All_B4_obs_L_eq_2_cov90_untied", "All_B4_obs_L_eq_2_valid_p", "All_B4_obs_L_eq_3"])].iterrows():
        print(f"  {r['cohort']:12s} {r['B4_subgroup']:30s} | unit TP={int(r['k_unit_step_called'])}/{int(r['n_E1_pos'])} FP={int(r['k_unit_step_fp'])}/{int(r['n_E1_neg'])} | "
              f"true-d TP={int(r['k_true_d_called'])}/{int(r['n_E1_with_d_gt_0'])} ({r['true_d_sens_pct']:.1f}%) FP={int(r['k_true_d_fp'])}/{int(r['n_E1_neg_d_gt_0'])} ({r['true_d_fpr_pct']:.1f}%) PPV={r['true_d_ppv_pct']:.1f}% | "
              f"err mean={r['mean_w_ploidy_err']:+.3f} med={r['median_w_ploidy_err']:+.3f} trim5={r['trim5_w_ploidy_err']:+.3f} MAE={r['mae_w_ploidy_err']:.3f}", flush=True)
    return out


def run_rev3_paired_and_clustered(df_all: pd.DataFrame, p1: pd.DataFrame) -> pd.DataFrame:
    print("[2/4] Computing 2,000-resample step-positive MSK paired CIs, clustered all-row CIs, matched B=2/C>=3 & frozen controls...", flush=True)
    rng = np.random.default_rng(SEED)
    out_rows = []

    # ---- A. Step-positive MSK (n=1,880) paired bootstrap CIs: w_seg vs wt_loss_sig & all 30 TCGA models ----
    tcga = p1[p1["cohort"] == "TCGA_PanCan"].copy()
    msk = p1[p1["cohort"] == "MSK_IMPACT_FFPE"].copy()
    step_mask = msk["w_seg"].notna().to_numpy()
    msk_step = msk[step_mask].reset_index(drop=True)
    y_st = msk_step["y_loh"].to_numpy(int)
    s_wseg = -msk_step["w_seg"].to_numpy(float)
    s_sig = msk_step["wt_loss_sig"].to_numpy(float)

    feats_2 = ["vaf", "seg_dlog2"]
    feats_11 = ["vaf", "R_seg", "seg_dlog2", "p_seg", "fga_seg", "frac_loss_seg",
                "frac_gain_seg", "n_seg_auto", "n_loss_steps", "seg_iqr", "homdel_min_R"]

    def _fit_preds(tr_df, te_df):
        y_tr = tr_df["y_loh"].to_numpy(int)
        preds = {}
        lr = Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(max_iter=1000))])
        lr.fit(tr_df[feats_2].to_numpy(float), y_tr)
        preds["LogReg_VAF_dlog2"] = lr.predict_proba(te_df[feats_2].to_numpy(float))[:, 1]

        pl = Pipeline([("sc", StandardScaler()), ("poly", PolynomialFeatures(degree=2, include_bias=False)),
                       ("clf", LogisticRegression(max_iter=1000))])
        pl.fit(tr_df[feats_2].to_numpy(float), y_tr)
        preds["PolyLogReg_VAF_dlog2"] = pl.predict_proba(te_df[feats_2].to_numpy(float))[:, 1]

        hgb = HistGradientBoostingClassifier(max_depth=4, max_leaf_nodes=15, min_samples_leaf=30, learning_rate=0.05, max_iter=200, random_state=SEED)
        hgb.fit(tr_df[feats_11].to_numpy(float), y_tr)
        preds["HGB_Seg_11F"] = hgb.predict_proba(te_df[feats_11].to_numpy(float))[:, 1]

        tr_sc = np.clip(tr_df["wt_loss_sig"].to_numpy(float), -2.0, 1.0)
        te_sc = np.clip(te_df["wt_loss_sig"].to_numpy(float), -2.0, 1.0)
        Xtr_ls = np.column_stack([tr_df[feats_2].to_numpy(float), tr_sc])
        Xte_ls = np.column_stack([te_df[feats_2].to_numpy(float), te_sc])
        lrs = Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(max_iter=1000))])
        lrs.fit(Xtr_ls, y_tr)
        preds["LogReg_plus_sig"] = lrs.predict_proba(Xte_ls)[:, 1]

        Xtr_hs = np.column_stack([tr_df[feats_11].to_numpy(float), tr_sc])
        Xte_hs = np.column_stack([te_df[feats_11].to_numpy(float), te_sc])
        hgbs = HistGradientBoostingClassifier(max_depth=4, max_leaf_nodes=15, min_samples_leaf=30, learning_rate=0.05, max_iter=200, random_state=SEED)
        hgbs.fit(Xtr_hs, y_tr)
        preds["HGB_Seg_plus_sig"] = hgbs.predict_proba(Xte_hs)[:, 1]
        return preds

    subsets = [
        ("All_TCGA_cancers_genes", pd.Series(True, index=tcga.index)),
        ("TCGA_LUAD_LUSC", tcga["cancer_type"].isin(["TCGA-LUAD", "TCGA-LUSC"])),
        ("TCGA_15_Oncogenes", tcga["gene_class"] == "Oncogene"),
        ("TCGA_KRAS_EGFR_MET", tcga["gene"].isin(["KRAS", "EGFR", "MET"])),
        ("TCGA_Lung_Oncogenes", tcga["cancer_type"].isin(["TCGA-LUAD", "TCGA-LUSC"]) & (tcga["gene_class"] == "Oncogene")),
        ("TCGA_Lung_KRAS_EGFR_MET", tcga["cancer_type"].isin(["TCGA-LUAD", "TCGA-LUSC"]) & tcga["gene"].isin(["KRAS", "EGFR", "MET"])),
    ]

    step_models = [("Matched_wt_loss_sig", s_sig)]
    for sname, smask in subsets:
        pdict = _fit_preds(tcga[smask], msk_step)
        for mname, pr in pdict.items():
            step_models.append((f"{sname}__{mname}", pr))

    # Draw 2,000 paired bootstrap indices once across all step-positive models
    n_st = len(y_st)
    B_boot = 2000
    boot_idx = rng.integers(0, n_st, size=(B_boot, n_st))
    w_auc_obs = roc_auc_score(y_st, s_wseg)
    w_boot = np.empty(B_boot)
    for b in range(B_boot):
        ii = boot_idx[b]
        w_boot[b] = roc_auc_score(y_st[ii], s_wseg[ii])

    for mlabel, sc in step_models:
        m_auc = roc_auc_score(y_st, sc)
        d_boot = np.empty(B_boot)
        for b in range(B_boot):
            ii = boot_idx[b]
            d_boot[b] = w_boot[b] - roc_auc_score(y_st[ii], sc[ii])
        lo, hi = np.percentile(d_boot, [2.5, 97.5])
        out_rows.append({
            "section": "MSK_StepPos_Paired_2000Boot",
            "cohort": "MSK_IMPACT_FFPE",
            "comparison": f"w_seg_minus__{mlabel}",
            "n_rows": n_st,
            "n_patients": n_st,
            "metric_a": w_auc_obs,
            "metric_b": m_auc,
            "delta_a_minus_b": w_auc_obs - m_auc,
            "ci95_lo": lo,
            "ci95_hi": hi,
            "note": f"w_seg={w_auc_obs:.4f} vs {mlabel}={m_auc:.4f}, delta={w_auc_obs-m_auc:+.4f} [{lo:+.4f}, {hi:+.4f}]",
        })
    print("  Top step-positive MSK comparators vs w_seg (0.8828):", flush=True)
    for r in sorted([x for x in out_rows if x["section"] == "MSK_StepPos_Paired_2000Boot"], key=lambda z: -z["metric_b"])[:5]:
        print(f"    {r['note']}", flush=True)

    # ---- B. Patient-Clustered 2,000-Resample Bootstrap CIs on All 21,396 Rows & Gene Classes ----
    def _cluster_boot_auc(sub_df: pd.DataFrame, score_col: str = "wt_loss_sig", n_rep: int = 2000):
        obs = roc_auc_score(sub_df["y_loh"].to_numpy(int), sub_df[score_col].to_numpy(float))
        # Group row indices by patient_id
        groups = [g.index.to_numpy() for _, g in sub_df.groupby("patient_id", sort=False)]
        y_all = sub_df["y_loh"].to_numpy(int)
        s_all = sub_df[score_col].to_numpy(float)
        idx_map = {orig: i for i, orig in enumerate(sub_df.index)}
        grp_pos = [np.array([idx_map[k] for k in g], dtype=int) for g in groups]
        n_pt = len(grp_pos)
        aucs = []
        for _ in range(n_rep):
            picks = rng.integers(0, n_pt, size=n_pt)
            sel = np.concatenate([grp_pos[p] for p in picks])
            yb = y_all[sel]
            if yb.min() < yb.max():
                aucs.append(roc_auc_score(yb, s_all[sel]))
        lo, hi = np.percentile(aucs, [2.5, 97.5])
        return obs, lo, hi, len(sub_df), n_pt

    cluster_specs = [
        ("TCGA_PanCan", "All_Rows_E1", df_all[df_all["cohort"] == "TCGA_PanCan"]),
        ("CPTAC3_GDC", "All_Rows_E1", df_all[df_all["cohort"] == "CPTAC3_GDC"]),
        ("MSK_IMPACT_FFPE", "All_Rows_E1", df_all[df_all["cohort"] == "MSK_IMPACT_FFPE"]),
        ("TCGA_PanCan", "TSG_Class_AllRows_E1", df_all[(df_all["cohort"] == "TCGA_PanCan") & (df_all["gene_class"] == "TSG")]),
        ("TCGA_PanCan", "Oncogene_Class_AllRows_E1", df_all[(df_all["cohort"] == "TCGA_PanCan") & (df_all["gene_class"] == "Oncogene")]),
        ("CPTAC3_GDC", "TSG_Class_AllRows_E1", df_all[(df_all["cohort"] == "CPTAC3_GDC") & (df_all["gene_class"] == "TSG")]),
        ("CPTAC3_GDC", "Oncogene_Class_AllRows_E1", df_all[(df_all["cohort"] == "CPTAC3_GDC") & (df_all["gene_class"] == "Oncogene")]),
    ]
    for coh, lbl, sdf in cluster_specs:
        obs, lo, hi, nr, np_ = _cluster_boot_auc(sdf)
        out_rows.append({
            "section": "Patient_Clustered_2000Boot",
            "cohort": coh,
            "comparison": lbl,
            "n_rows": nr,
            "n_patients": np_,
            "metric_a": obs,
            "metric_b": np.nan,
            "delta_a_minus_b": np.nan,
            "ci95_lo": lo,
            "ci95_hi": hi,
            "note": f"{coh} {lbl}: AUC={obs:.4f} (2,000 patient-clustered CI {lo:.4f}–{hi:.4f}; {nr} rows / {np_} pts)",
        })
        print(f"  {out_rows[-1]['note']}", flush=True)

    # ---- C. Matched-Denominator B=2, C=2 and C>=3 Comparisons (Step-Positive Same Patients!) ----
    for coh in ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]:
        c_df = p1[p1["cohort"] == coh]
        for sub_lbl, mask in [
            ("B2_C2_StepPos_Matched", (c_df["ref_median_B"] == 2) & (c_df["total_cn"] == 2) & c_df["w_seg"].notna()),
            ("Cge3_StepPos_Matched", (c_df["total_cn"] >= 3) & c_df["w_seg"].notna()),
        ]:
            sub = c_df[mask]
            y = sub["y_loh"].to_numpy(int)
            a_sig = roc_auc_score(y, sub["wt_loss_sig"].to_numpy(float))
            a_w = roc_auc_score(y, -sub["w_seg"].to_numpy(float))
            a_vaf = roc_auc_score(y, sub["vaf"].to_numpy(float))
            a_seg = roc_auc_score(y, -sub["seg_dlog2"].to_numpy(float))
            # 1,000 paired boot for w_seg - wt_loss_sig on identical rows
            ii_all = rng.integers(0, len(y), size=(1000, len(y)))
            ds = []
            sw = -sub["w_seg"].to_numpy(float); ss = sub["wt_loss_sig"].to_numpy(float)
            for b in range(1000):
                yb = y[ii_all[b]]
                if yb.min() < yb.max():
                    ds.append(roc_auc_score(yb, sw[ii_all[b]]) - roc_auc_score(yb, ss[ii_all[b]]))
            lo, hi = np.percentile(ds, [2.5, 97.5])
            out_rows.append({
                "section": "CopyState_Matched_StepPos",
                "cohort": coh,
                "comparison": sub_lbl,
                "n_rows": len(sub),
                "n_patients": len(sub),
                "metric_a": a_w,
                "metric_b": a_sig,
                "delta_a_minus_b": a_w - a_sig,
                "ci95_lo": lo,
                "ci95_hi": hi,
                "note": f"n={len(sub)} (E1={int(y.sum())}) | w_seg={a_w:.3f}, wt_loss_sig={a_sig:.3f}, RawVAF={a_vaf:.3f}, RawSeg={a_seg:.3f} | w-sig={a_w-a_sig:+.3f} [{lo:+.3f},{hi:+.3f}]",
            })
            print(f"  {coh:15s} {sub_lbl:22s}: {out_rows[-1]['note']}", flush=True)

    # ---- D. Frozen-Protocol ML Control (Original raw R_seg & 5-feature HGB) ----
    cpt = p1[p1["cohort"] == "CPTAC3_GDC"].copy()
    feats_5_orig = ["vaf", "R_seg", "p_seg", "fga_seg", "n_loss_steps"]
    for tr_n, tr_d, te_n, te_d in [
        ("TCGA_PanCan", tcga, "MSK_IMPACT_FFPE", msk),
        ("TCGA_PanCan", tcga, "CPTAC3_GDC", cpt),
        ("CPTAC3_GDC", cpt, "MSK_IMPACT_FFPE", msk),
    ]:
        y_tr = tr_d["y_loh"].to_numpy(int); y_te = te_d["y_loh"].to_numpy(int)
        # 1-feature unclipped wt_loss_sig LR (demonstrating CPTAC extreme R inversion when trained on CPTAC)
        lr1 = Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=1.0, max_iter=1000))])
        lr1.fit(tr_d[["wt_loss_sig"]].to_numpy(float), y_tr)
        a_lr1 = roc_auc_score(y_te, lr1.predict_proba(te_d[["wt_loss_sig"]].to_numpy(float))[:, 1])
        # 2-feature raw (VAF, R_seg) LR
        lr2r = Pipeline([("sc", StandardScaler()), ("clf", LogisticRegression(C=1.0, max_iter=1000))])
        lr2r.fit(tr_d[["vaf", "R_seg"]].to_numpy(float), y_tr)
        a_lr2r = roc_auc_score(y_te, lr2r.predict_proba(te_d[["vaf", "R_seg"]].to_numpy(float))[:, 1])
        # 5-feature original HGB
        h5 = HistGradientBoostingClassifier(max_depth=4, max_iter=150, learning_rate=0.05, min_samples_leaf=20, random_state=SEED)
        h5.fit(tr_d[feats_5_orig].to_numpy(float), y_tr)
        a_h5 = roc_auc_score(y_te, h5.predict_proba(te_d[feats_5_orig].to_numpy(float))[:, 1])
        out_rows.append({
            "section": "Frozen_Protocol_ML_Control",
            "cohort": f"{tr_n}_to_{te_n}",
            "comparison": "LR1_unclipped_sig / LR2_rawR / HGB5_orig",
            "n_rows": len(te_d),
            "n_patients": len(te_d),
            "metric_a": a_h5,
            "metric_b": a_lr2r,
            "delta_a_minus_b": a_lr1,
            "ci95_lo": np.nan,
            "ci95_hi": np.nan,
            "note": f"Frozen-protocol control ({tr_n}->{te_n}): 1F_unclipped_sig_LR={a_lr1:.4f}, 2F_rawR_LR={a_lr2r:.4f}, 5F_HGB={a_h5:.4f}",
        })
        print(f"  {out_rows[-1]['note']}", flush=True)

    # ---- E. Exact MSK Rounded B == 4 vs Continuous Ploidy >= 3.5 Check ----
    msk_st = msk[msk["p_seg"].notna()].copy()
    msk_st["eff_step"] = msk_st["p_seg"] * (1.0 + msk_st["ref_purity"]) / msk_st["ref_purity"]
    r_b4 = msk_st[msk_st["ref_median_B"] == 4]
    r_p35 = msk_st[msk_st["ref_ploidy"] >= 3.5]
    out_rows.append({
        "section": "MSK_Baseline_Reconciliation",
        "cohort": "MSK_IMPACT_FFPE",
        "comparison": "Rounded_B_eq_4_vs_Ploidy_ge_3.5",
        "n_rows": len(r_b4),
        "n_patients": len(r_p35),
        "metric_a": float((r_b4["eff_step"] >= 1.5).sum()),
        "metric_b": float((r_p35["eff_step"] >= 1.5).sum()),
        "delta_a_minus_b": np.nan,
        "ci95_lo": np.nan,
        "ci95_hi": np.nan,
        "note": f"Rounded B==4: {int((r_b4['eff_step']>=1.5).sum())}/{len(r_b4)} ({100*(r_b4['eff_step']>=1.5).mean():.1f}%) high-amp | Continuous ploidy>=3.5: {int((r_p35['eff_step']>=1.5).sum())}/{len(r_p35)} ({100*(r_p35['eff_step']>=1.5).mean():.1f}%)",
    })
    print(f"  {out_rows[-1]['note']}", flush=True)

    out_df = pd.DataFrame(out_rows)
    out_df.to_csv(RES_DIR / "table13_rev3_paired_cis_and_clustered_bootstraps.csv", index=False)
    return out_df


def fix_table11_note():
    print("[3/4] Updating Table 11 floor notation (`max(1, round(M*))`)...", flush=True)
    p = RES_DIR / "table11_selection_and_e2_circularity.csv"
    df = pd.read_csv(p)
    m = df["analysis"] == "MSK_FACETS_Multiplicity"
    df.loc[m, "note"] = (
        "FACETS expectedAltCopies==max(1, round(M*)) [floor=1] in 2499/2518 | "
        "E1=0.8493, mult==CN=0.8555 (n=352), +CCF>=0.8=0.8747 (n=318)"
    )
    df.to_csv(p, index=False)
    print("  Updated Table 11 note cleanly.", flush=True)


def main():
    df_all = pd.read_parquet(WORK_DIR / "pancancer_3platform_dataset.parquet")
    p1 = df_all[df_all["is_primary_patient_driver"]].copy().reset_index(drop=True)
    build_upgraded_table8(p1)
    run_rev3_paired_and_clustered(df_all, p1)
    fix_table11_note()
    print("[4/4] ALL REVISION 3 ADDENDUM ANALYSES COMPLETE.", flush=True)


if __name__ == "__main__":
    main()
