import os
"""
03c_fix_fair_ml_and_extra_checks.py
1. Recomputes Table 3 with fair scale-stabilized ML baselines:
   - LogReg_2F_VAF_dlog2 (using seg_dlog2 instead of explosive exponential R_seg=1891)
   - PolyLogReg_2F_dlog2 (degree-2 polynomial + interaction on vaf, seg_dlog2)
   - HGB_Seg_Rich (HistGradientBoosting on 11 strictly BAF-free .seg + VAF features)
   - LogReg_wt_loss_sig_clipped (winsorized at [-2, 1] inside training fold only)
   - LogReg_w_seg_1F
2. Computes Table 4B:
   - Strictly diploid (B=2) 2-copy CN-LOH (2:0 vs 1:1) where Raw_seg is blind
   - Tetraploid (B=4) pre-WGD (4->2) vs post-WGD (4->3) effective step distribution
   - Permutation feature importance of HGB_Seg_Rich across all 3 platforms
   - Cross-cohort Rogan-Gladen prevalence transportability audit
"""
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logit
from scipy.optimize import minimize
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler, PolynomialFeatures
from sklearn.pipeline import Pipeline
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.inspection import permutation_importance

warnings.filterwarnings("ignore")

BASE_DIR = Path(os.environ.get("SEG_VAF_LOH_WORK_DIR", "./study_work"))
WORK_DIR = BASE_DIR / "work_private"
RES_DIR = BASE_DIR / "results"
SEED = 20261215


def safe_auc(y, s):
    m = np.isfinite(y) & np.isfinite(s)
    y, s = np.asarray(y)[m].astype(int), np.asarray(s)[m].astype(float)
    if len(y) < 10 or y.sum() < 2 or (len(y) - y.sum()) < 2:
        return np.nan
    return float(roc_auc_score(y, s))


def safe_ap(y, s):
    m = np.isfinite(y) & np.isfinite(s)
    y, s = np.asarray(y)[m].astype(int), np.asarray(s)[m].astype(float)
    if len(y) < 10 or y.sum() < 2 or (len(y) - y.sum()) < 2:
        return np.nan
    return float(average_precision_score(y, s))


def paired_delta_auc_ci(y, s_a, s_b, n_boot=1000, seed=SEED):
    m = np.isfinite(y) & np.isfinite(s_a) & np.isfinite(s_b)
    y = np.asarray(y)[m].astype(int)
    a = np.asarray(s_a)[m].astype(float)
    b = np.asarray(s_b)[m].astype(float)
    auc_a = float(roc_auc_score(y, a))
    auc_b = float(roc_auc_score(y, b))
    rng = np.random.default_rng(seed)
    n = len(y)
    diffs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        if yb.sum() == 0 or yb.sum() == n:
            continue
        diffs.append(roc_auc_score(yb, a[idx]) - roc_auc_score(yb, b[idx]))
    return (n, int(y.sum()), auc_a, auc_b, auc_a - auc_b,
            float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5)))


def calibration_metrics(y, prob):
    m = np.isfinite(y) & np.isfinite(prob)
    y = np.asarray(y)[m].astype(int)
    p = np.clip(np.asarray(prob)[m].astype(float), 1e-6, 1 - 1e-6)
    brier = float(brier_score_loss(y, p))
    lp = logit(p)
    res_both = minimize(lambda th: np.sum(np.logaddexp(0, np.clip(th[0] + th[1] * lp, -30, 30)) - y * np.clip(th[0] + th[1] * lp, -30, 30)), [0.0, 1.0], method="BFGS")
    res_int = minimize(lambda th: np.sum(np.logaddexp(0, np.clip(th[0] + lp, -30, 30)) - y * np.clip(th[0] + lp, -30, 30)), [0.0], method="BFGS")
    bins = np.linspace(0, 1, 11)
    ece = sum((bm.sum() / len(y)) * abs(y[bm].mean() - p[bm].mean())
              for i in range(10) if (bm := (p >= bins[i]) & (p < bins[i + 1] if i < 9 else p <= bins[i + 1])).any())
    mp, tp = 100.0 * float(p.mean()), 100.0 * float(y.mean())
    return dict(brier=brier, cal_intercept=float(res_int.x[0]), cal_slope=float(res_both.x[1]),
                ece=float(ece), mean_pred_pct=mp, true_prev_pct=tp, prev_err_pp=mp - tp)


def main():
    df = pd.read_parquet(WORK_DIR / "pancancer_3platform_dataset.parquet")
    p1 = df[df["is_primary_patient_driver"]].copy().reset_index(drop=True)
    # Fixed physically meaningful winsorization (pre-specified, zero data leakage: [-2, 1] for sig, [-4, 4] for w_seg)
    p1["wt_loss_sig_clip"] = p1["wt_loss_sig"].clip(-2.0, 1.0)
    p1["w_seg_clip"] = p1["w_seg"].clip(-4.0, 4.0)

    ml_specs = {
        "LogReg_2F_VAF_dlog2": (
            ["vaf", "seg_dlog2"],
            lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=1000))]),
        ),
        "PolyLogReg_2F_dlog2": (
            ["vaf", "seg_dlog2"],
            lambda: Pipeline([
                ("sc", StandardScaler()),
                ("poly", PolynomialFeatures(degree=2, include_bias=False)),
                ("lr", LogisticRegression(max_iter=1000)),
            ]),
        ),
        "HGB_Seg_Rich": (
            ["vaf", "R_seg", "seg_dlog2", "p_seg", "fga_seg", "frac_loss_seg",
             "frac_gain_seg", "n_seg_auto", "n_loss_steps", "seg_iqr", "homdel_min_R"],
            lambda: HistGradientBoostingClassifier(
                max_depth=4, max_leaf_nodes=15, min_samples_leaf=30,
                learning_rate=0.05, max_iter=200, random_state=SEED,
            ),
        ),
        "LogReg_wt_loss_sig_1F": (
            ["wt_loss_sig_clip"],
            lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=500))]),
        ),
        "LogReg_w_seg_1F": (
            ["w_seg_clip"],
            lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=500))]),
        ),
    }

    print("[1/4] Recomputing fair Table 3 (scale-stabilized dlog2 & clipped 1F baselines)...", flush=True)
    t3_rows = []
    # TCGA LOCO-CV
    tcga = p1[p1["cohort"] == "TCGA_PanCan"].reset_index(drop=True)
    cancers = sorted(tcga["cancer_type"].unique())
    y_tcga = tcga["y_loh"].to_numpy()
    sig_tcga = tcga["wt_loss_sig"].to_numpy()
    for mname, (fcols, factory) in ml_specs.items():
        is_hgb = mname.startswith("HGB")
        preds = np.full(len(tcga), np.nan)
        for ct in cancers:
            te = (tcga["cancer_type"] == ct).to_numpy()
            tr = ~te
            X_tr = tcga.loc[tr, fcols].to_numpy(float)
            X_te = tcga.loc[te, fcols].to_numpy(float)
            ok_tr = np.ones(len(X_tr), bool) if is_hgb else np.all(np.isfinite(X_tr), axis=1)
            ok_te = np.ones(len(X_te), bool) if is_hgb else np.all(np.isfinite(X_te), axis=1)
            if ok_tr.sum() < 50 or not ok_te.any():
                continue
            mdl = factory().fit(X_tr[ok_tr], y_tcga[tr][ok_tr])
            pr = np.full(len(X_te), np.nan)
            pr[ok_te] = mdl.predict_proba(X_te[ok_te])[:, 1]
            preds[te] = pr
        m = np.isfinite(preds)
        cal = calibration_metrics(y_tcga[m], preds[m])
        n_m, nl_m, a_ml, a_sig, d_auc, d_lo, d_hi = paired_delta_auc_ci(y_tcga, preds, sig_tcga)
        t3_rows.append(dict(
            eval_regime="TCGA_LOCO_CV", train_cohort="TCGA_31_other_cancers", test_cohort="TCGA_PanCan_heldout",
            model=mname, n_eval=n_m, n_loh=nl_m, roc_auc=a_ml, tie_corrected_ap=safe_ap(y_tcga[m], preds[m]),
            matched_wt_loss_sig_auc=a_sig, delta_vs_wt_loss_sig=d_auc, delta_ci95_lo=d_lo, delta_ci95_hi=d_hi, **cal,
        ))

    # 3x3 Within-Cohort CV & Zero-Shot Cross-Platform Transfer
    cohorts = ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]
    for tr_coh in cohorts:
        tr_df = p1[p1["cohort"] == tr_coh].reset_index(drop=True)
        for te_coh in cohorts:
            te_df = p1[p1["cohort"] == te_coh].reset_index(drop=True)
            y_te = te_df["y_loh"].to_numpy()
            sig_te = te_df["wt_loss_sig"].to_numpy()
            for mname, (fcols, factory) in ml_specs.items():
                is_hgb = mname.startswith("HGB")
                if tr_coh == te_coh:
                    preds = np.full(len(te_df), np.nan)
                    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
                    X_all = te_df[fcols].to_numpy(float)
                    for tri, tei in skf.split(X_all, y_te):
                        ok_tr = np.ones(len(tri), bool) if is_hgb else np.all(np.isfinite(X_all[tri]), axis=1)
                        ok_te = np.ones(len(tei), bool) if is_hgb else np.all(np.isfinite(X_all[tei]), axis=1)
                        mdl = factory().fit(X_all[tri][ok_tr], y_te[tri][ok_tr])
                        pf = np.full(len(tei), np.nan)
                        pf[ok_te] = mdl.predict_proba(X_all[tei][ok_te])[:, 1]
                        preds[tei] = pf
                    regime = "Within_Cohort_5Fold_CV"
                else:
                    X_tr = tr_df[fcols].to_numpy(float)
                    y_tr = tr_df["y_loh"].to_numpy()
                    X_te = te_df[fcols].to_numpy(float)
                    ok_tr = np.ones(len(X_tr), bool) if is_hgb else np.all(np.isfinite(X_tr), axis=1)
                    ok_te = np.ones(len(X_te), bool) if is_hgb else np.all(np.isfinite(X_te), axis=1)
                    mdl = factory().fit(X_tr[ok_tr], y_tr[ok_tr])
                    preds = np.full(len(X_te), np.nan)
                    preds[ok_te] = mdl.predict_proba(X_te[ok_te])[:, 1]
                    regime = "ZeroShot_CrossPlatform"
                m = np.isfinite(preds)
                cal = calibration_metrics(y_te[m], preds[m])
                n_m, nl_m, a_ml, a_sig, d_auc, d_lo, d_hi = paired_delta_auc_ci(y_te, preds, sig_te)
                t3_rows.append(dict(
                    eval_regime=regime, train_cohort=tr_coh, test_cohort=te_coh,
                    model=mname, n_eval=n_m, n_loh=nl_m, roc_auc=a_ml, tie_corrected_ap=safe_ap(y_te[m], preds[m]),
                    matched_wt_loss_sig_auc=a_sig, delta_vs_wt_loss_sig=d_auc, delta_ci95_lo=d_lo, delta_ci95_hi=d_hi, **cal,
                ))
    t3_df = pd.DataFrame(t3_rows)
    t3_df.to_csv(RES_DIR / "table3_physics_vs_ml_transfer.csv", index=False)
    print(t3_df[t3_df["eval_regime"].isin(["TCGA_LOCO_CV", "ZeroShot_CrossPlatform"])][
        ["eval_regime", "train_cohort", "test_cohort", "model", "roc_auc", "matched_wt_loss_sig_auc", "delta_vs_wt_loss_sig", "brier", "cal_intercept", "prev_err_pp"]
    ].to_string(index=False), flush=True)

    print("\n[2/4] Computing strictly diploid (B=2) 2-copy CN-LOH (2:0 vs 1:1) & >=3-copy rescue...", flush=True)
    cnloh_rows = []
    for coh in cohorts:
        sub = p1[p1["cohort"] == coh]
        for label, mask in [
            ("Diploid_B2_2copy_CNLOH_vs_1to1", (sub["ref_median_B"] == 2) & (sub["total_cn"] == 2)),
            ("All_2copy_2to0_vs_1to1", sub["total_cn"] == 2),
            ("All_3plus_copy_gainLOH_vs_gain", sub["total_cn"] >= 3),
            ("WGD_3plus_copy_gainLOH_vs_gain", (sub["ref_wgd"] >= 1) & (sub["total_cn"] >= 3)),
        ]:
            g = sub[mask.fillna(False)]
            gw = g[g["w_seg"].notna()]
            cnloh_rows.append(dict(
                cohort=coh, subset=label, n_eval=len(g), n_loh=int(g["y_loh"].sum()),
                loh_prev_pct=100.0 * float(g["y_loh"].mean()),
                wt_loss_sig_auc=safe_auc(g["y_loh"], g["wt_loss_sig"]),
                w_seg_n=len(gw), w_seg_auc=safe_auc(gw["y_loh"], -gw["w_seg"]),
                raw_vaf_auc=safe_auc(g["y_loh"], g["vaf"]),
                raw_seg_auc=safe_auc(g["y_loh"], -g["seg_dlog2"]),
            ))
    cnloh_df = pd.DataFrame(cnloh_rows)
    cnloh_df.to_csv(RES_DIR / "table4b_diploid_cnloh_rescue.csv", index=False)
    print(cnloh_df.to_string(index=False), flush=True)

    print("\n[3/4] Computing B=4 pre-WGD (4->2) vs post-WGD (4->3) effective step distribution...", flush=True)
    step_rows = []
    for coh in cohorts:
        g4 = p1[(p1["cohort"] == coh) & (p1["ref_median_B"] == 4) & p1["p_seg"].notna() & p1["ref_purity"].notna()].copy()
        g4["step_eff"] = g4["p_seg"] * (1.0 + g4["ref_purity"]) / g4["ref_purity"]
        step_rows.append(dict(
            cohort=coh, n_B4_with_step=len(g4),
            median_eff_step_B_minus_L=float(g4["step_eff"].median()),
            iqr_lo=float(g4["step_eff"].quantile(0.25)),
            iqr_hi=float(g4["step_eff"].quantile(0.75)),
            frac_two_copy_step_ge_1p5_pct=100.0 * float((g4["step_eff"] >= 1.5).mean()),
            # Check sensitivity of w_seg_ploidy_oracle inside step < 1.5 vs step >= 1.5!
            sens_oracle_when_step_lt_1p5_pct=100.0 * float((g4.loc[(g4["y_loh"] == 1) & (g4["step_eff"] < 1.5), "w_seg_ploidy_oracle"] <= 0.5).mean()),
            sens_oracle_when_step_ge_1p5_pct=100.0 * float((g4.loc[(g4["y_loh"] == 1) & (g4["step_eff"] >= 1.5), "w_seg_ploidy_oracle"] <= 0.5).mean()),
        ))
    step_df = pd.DataFrame(step_rows)
    step_df.to_csv(RES_DIR / "table4c_tetraploid_step_unidentifiability.csv", index=False)
    print(step_df.to_string(index=False), flush=True)

    print("\n[4/4] Computing HGB_Seg_Rich permutation importance & Rogan-Gladen cross-cohort audit...", flush=True)
    fcols = ml_specs["HGB_Seg_Rich"][0]
    imp_rows = []
    for coh in cohorts:
        sub = p1[p1["cohort"] == coh].reset_index(drop=True)
        hgb = ml_specs["HGB_Seg_Rich"][1]().fit(sub[fcols].to_numpy(float), sub["y_loh"].to_numpy())
        pi = permutation_importance(hgb, sub[fcols].to_numpy(float), sub["y_loh"].to_numpy(), scoring="roc_auc", n_repeats=10, random_state=SEED)
        for f, mu, sd in zip(fcols, pi.importances_mean, pi.importances_std):
            imp_rows.append(dict(cohort=coh, feature=f, perm_auc_drop_mean=float(mu), perm_auc_drop_sd=float(sd)))
    imp_df = pd.DataFrame(imp_rows)
    imp_df.to_csv(RES_DIR / "table3b_hgb_permutation_importance.csv", index=False)

    # Rogan-Gladen transportability matrix for w_seg <= 0.50 across all 6 cohort pairs
    rg_rows = []
    se_sp = {}
    for coh in cohorts:
        gw = p1[(p1["cohort"] == coh) & p1["w_seg"].notna()]
        y = gw["y_loh"].to_numpy()
        pr = (gw["w_seg"].to_numpy() <= 0.50 + 1e-12).astype(int)
        se = float(pr[y == 1].mean())
        sp = float((1 - pr[y == 0]).mean())
        se_sp[coh] = (se, sp, float(pr.mean()), float(y.mean()))
    for src in cohorts:
        se_s, sp_s, _, _ = se_sp[src]
        for dst in cohorts:
            if src == dst:
                continue
            _, _, called_d, true_d = se_sp[dst]
            rg = (called_d + sp_s - 1.0) / (se_s + sp_s - 1.0)
            rg_rows.append(dict(
                cal_source=src, target_cohort=dst,
                src_sens_pct=100 * se_s, src_spec_pct=100 * sp_s,
                target_called_prev_pct=100 * called_d, target_true_prev_pct=100 * true_d,
                rg_corrected_prev_pct=100 * rg, rg_error_pp=100 * (rg - true_d),
                raw_error_pp=100 * (called_d - true_d),
            ))
    rg_df = pd.DataFrame(rg_rows)
    rg_df.to_csv(RES_DIR / "table3c_rogan_gladen_transport.csv", index=False)
    print(rg_df.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
