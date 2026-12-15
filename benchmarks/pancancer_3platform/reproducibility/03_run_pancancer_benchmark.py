"""
03_run_pancancer_benchmark.py
Executes the preregistered pan-cancer multi-platform adversarial benchmark for
`seg-vaf-loh` across TCGA PanCanAtlas (pure BAF-free SNP6 CBS vs. ABSOLUTE),
NCI GDC CPTAC-3 (exact tumor-aliquot triples vs. AscatNGS), and MSK-IMPACT FFPE
(clinical targeted panels vs. FACETS).

Outputs ONLY ZERO-PHI aggregate tables into `results/`.
"""
import os
import json
import time
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.optimize import minimize
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler, PolynomialFeatures
from sklearn.pipeline import Pipeline
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")

BASE_DIR = Path(os.environ.get("SEG_VAF_LOH_WORK_DIR", "./study_work"))
WORK_DIR = BASE_DIR / "work_private"
RES_DIR = BASE_DIR / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20261215


def safe_auc(y, s):
    m = np.isfinite(y) & np.isfinite(s)
    y, s = y[m].astype(int), s[m].astype(float)
    if len(y) < 5 or y.sum() == 0 or y.sum() == len(y):
        return np.nan
    return float(roc_auc_score(y, s))


def safe_ap(y, s):
    m = np.isfinite(y) & np.isfinite(s)
    y, s = y[m].astype(int), s[m].astype(float)
    if len(y) < 5 or y.sum() == 0 or y.sum() == len(y):
        return np.nan
    return float(average_precision_score(y, s))


def bootstrap_auc_ci(y, s, cluster_ids=None, n_boot=1000, seed=SEED):
    """Patient-clustered bootstrap 95% CI for ROC AUC."""
    m = np.isfinite(y) & np.isfinite(s)
    y = np.asarray(y)[m].astype(int)
    s = np.asarray(s)[m].astype(float)
    if len(y) < 10 or y.sum() < 2 or (len(y) - y.sum()) < 2:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    if cluster_ids is None:
        n = len(y)
        vals = []
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            yb = y[idx]
            if yb.sum() == 0 or yb.sum() == n:
                continue
            vals.append(roc_auc_score(yb, s[idx]))
    else:
        c = np.asarray(cluster_ids)[m]
        uniq, inv = np.unique(c, return_inverse=True)
        # Fast group index map
        order = np.argsort(inv, kind="mergesort")
        y_ord, s_ord = y[order], s[order]
        counts = np.bincount(inv)
        starts = np.concatenate([[0], np.cumsum(counts[:-1])])
        # If 1-to-1 (all counts == 1), fast path!
        if counts.max() == 1:
            n = len(y_ord)
            vals = []
            for _ in range(n_boot):
                idx = rng.integers(0, n, size=n)
                yb = y_ord[idx]
                if yb.sum() == 0 or yb.sum() == n:
                    continue
                vals.append(roc_auc_score(yb, s_ord[idx]))
        else:
            ng = len(uniq)
            grp_slices = [slice(starts[i], starts[i] + counts[i]) for i in range(ng)]
            vals = []
            for _ in range(n_boot):
                picks = rng.integers(0, ng, size=ng)
                yb = np.concatenate([y_ord[grp_slices[i]] for i in picks])
                if yb.sum() == 0 or yb.sum() == len(yb):
                    continue
                sb = np.concatenate([s_ord[grp_slices[i]] for i in picks])
                vals.append(roc_auc_score(yb, sb))
    if len(vals) < 50:
        return (np.nan, np.nan)
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)))


def paired_delta_auc_ci(y, s_a, s_b, n_boot=1000, seed=SEED):
    """Matched same-sample paired bootstrap CI for AUC(s_a) - AUC(s_b)."""
    m = np.isfinite(y) & np.isfinite(s_a) & np.isfinite(s_b)
    y = np.asarray(y)[m].astype(int)
    a = np.asarray(s_a)[m].astype(float)
    b = np.asarray(s_b)[m].astype(float)
    if len(y) < 10 or y.sum() < 2 or (len(y) - y.sum()) < 2:
        return (len(y), int(y.sum()), np.nan, np.nan, np.nan, np.nan, np.nan)
    auc_a = float(roc_auc_score(y, a))
    auc_b = float(roc_auc_score(y, b))
    diff = auc_a - auc_b
    rng = np.random.default_rng(seed)
    n = len(y)
    diffs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        if yb.sum() == 0 or yb.sum() == n:
            continue
        diffs.append(roc_auc_score(yb, a[idx]) - roc_auc_score(yb, b[idx]))
    lo, hi = (float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))) if len(diffs) >= 50 else (np.nan, np.nan)
    return (n, int(y.sum()), auc_a, auc_b, diff, lo, hi)


def calibration_metrics(y, prob):
    """Brier score, logistic calibration intercept & slope, ECE, and prevalence error."""
    m = np.isfinite(y) & np.isfinite(prob)
    y = np.asarray(y)[m].astype(int)
    p = np.clip(np.asarray(prob)[m].astype(float), 1e-6, 1 - 1e-6)
    if len(y) < 20 or y.sum() < 3 or (len(y) - y.sum()) < 3:
        return dict(brier=np.nan, cal_intercept=np.nan, cal_slope=np.nan, ece=np.nan,
                    mean_pred_pct=np.nan, true_prev_pct=np.nan, prev_err_pp=np.nan)
    brier = float(brier_score_loss(y, p))
    lp = logit(p)
    # Calibration slope & intercept: logit(P(Y=1)) = a + b * lp
    def nll(theta):
        z = np.clip(theta[0] + theta[1] * lp, -30, 30)
        return np.sum(np.logaddexp(0, z) - y * z)
    res_both = minimize(nll, [0.0, 1.0], method="BFGS")
    cal_slope = float(res_both.x[1])
    # Calibration-in-the-large (intercept with slope fixed to 1)
    def nll_int(theta):
        z = np.clip(theta[0] + lp, -30, 30)
        return np.sum(np.logaddexp(0, z) - y * z)
    res_int = minimize(nll_int, [0.0], method="BFGS")
    cal_intercept = float(res_int.x[0])

    # 10-bin ECE
    bins = np.linspace(0, 1, 11)
    ece = 0.0
    for i in range(10):
        bm = (p >= bins[i]) & (p < bins[i + 1] if i < 9 else p <= bins[i + 1])
        if bm.any():
            ece += (bm.sum() / len(y)) * abs(y[bm].mean() - p[bm].mean())
    mean_pred = 100.0 * float(p.mean())
    true_prev = 100.0 * float(y.mean())
    return dict(
        brier=brier, cal_intercept=cal_intercept, cal_slope=cal_slope, ece=float(ece),
        mean_pred_pct=mean_pred, true_prev_pct=true_prev, prev_err_pp=mean_pred - true_prev,
    )


def binary_cutoff_metrics(y, pred_pos):
    m = np.isfinite(y) & np.isfinite(pred_pos)
    y = np.asarray(y)[m].astype(int)
    pr = np.asarray(pred_pos)[m].astype(int)
    n = len(y)
    if n == 0:
        return {}
    tp = int(((y == 1) & (pr == 1)).sum())
    fp = int(((y == 0) & (pr == 1)).sum())
    fn = int(((y == 1) & (pr == 0)).sum())
    tn = int(((y == 0) & (pr == 0)).sum())
    sens = tp / (tp + fn) if (tp + fn) else np.nan
    spec = tn / (tn + fp) if (tn + fp) else np.nan
    fpr = fp / (tn + fp) if (tn + fp) else np.nan
    ppv = tp / (tp + fp) if (tp + fp) else np.nan
    npv = tn / (tn + fn) if (tn + fn) else np.nan
    fdp = 1.0 - ppv if np.isfinite(ppv) else np.nan
    called = (tp + fp) / n
    true_p = (tp + fn) / n
    return dict(
        n=n, n_loh=tp + fn, tp=tp, fp=fp, fn=fn, tn=tn,
        sens_pct=100 * sens, spec_pct=100 * spec, fpr_pct=100 * fpr,
        ppv_pct=100 * ppv, npv_pct=100 * npv, fdp_pct=100 * fdp,
        called_prev_pct=100 * called, true_prev_pct=100 * true_p,
        prev_err_pp=100 * (called - true_p),
    )


def build_ml_models():
    """Frozen matched ML comparators (PREREGISTRATION.md Section 4)."""
    return {
        "LogReg_2F_VAF_Rseg": (
            ["vaf", "R_seg"],
            lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=1.0, max_iter=1000))]),
        ),
        "PolyLogReg_2F_Interact": (
            ["vaf", "R_seg"],
            lambda: Pipeline([
                ("sc", StandardScaler()),
                ("poly", PolynomialFeatures(degree=2, include_bias=False)),
                ("lr", LogisticRegression(C=1.0, max_iter=1000)),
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
            ["wt_loss_sig"],
            lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=1.0, max_iter=500))]),
        ),
        "LogReg_w_seg_1F": (
            ["w_seg"],
            lambda: Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=1.0, max_iter=500))]),
        ),
    }


def _prep_X(df_sub, feat_cols, is_hgb=False):
    X = df_sub[feat_cols].astype(float).copy()
    if not is_hgb:
        return X.to_numpy()
    return X.to_numpy()


def main():
    t0 = time.time()
    pq_path = WORK_DIR / "pancancer_3platform_dataset.parquet"
    df = pd.read_parquet(pq_path)
    print(f"Loaded unified dataset: {len(df):,} variant rows across {df['patient_uid'].nunique():,} unique patients", flush=True)

    # Derived predictor columns (all oriented so HIGHER = MORE LOH!)
    df["score_wt_loss_sig"] = df["wt_loss_sig"]
    df["score_w_seg"] = -df["w_seg"]
    df["score_w_seg_ploidy_oracle"] = -df["w_seg_ploidy_oracle"]
    df["score_w_seg_wgd_binary"] = -df["w_seg_wgd_binary"]
    df["score_vaf"] = df["vaf"]
    df["score_seg_loss"] = -df["seg_dlog2"]
    df["score_naive"] = ((df["seg_dlog2"] <= -0.15) | (df["vaf"] >= 0.55)).astype(float)

    # Primary strict 1-variant-per-patient dataset
    p1 = df[df["is_primary_patient_driver"]].copy().reset_index(drop=True)

    # =========================================================================
    # TABLE 1: HEADLINE 3-PLATFORM DISCRIMINATION (1-variant-per-patient)
    # =========================================================================
    print("\n[1/7] Computing Table 1: Headline 3-platform discrimination...", flush=True)
    t1_rows = []
    estimators = [
        ("Naive_rule", "score_naive", False),
        ("Raw_seg_dlog2", "score_seg_loss", False),
        ("Raw_Driver_VAF", "score_vaf", False),
        ("wt_loss_sig_primary", "score_wt_loss_sig", False),
        ("w_seg_conditional", "score_w_seg", True),
        ("w_seg_wgd_binary_oracle", "score_w_seg_wgd_binary", True),
        ("w_seg_ploidy_B_oracle", "score_w_seg_ploidy_oracle", True),
    ]
    for coh in ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]:
        sub = p1[p1["cohort"] == coh]
        for ename, scol, is_cond in estimators:
            s = sub[scol].to_numpy(dtype=float)
            y = sub["y_loh"].to_numpy(dtype=int)
            m = np.isfinite(s) & np.isfinite(y)
            auc = safe_auc(y[m], s[m])
            ap = safe_ap(y[m], s[m])
            ci_lo, ci_hi = bootstrap_auc_ci(y[m], s[m], n_boot=1000)
            row = dict(
                cohort=coh, platform=sub["platform"].iloc[0], ref_caller=sub["ref_caller"].iloc[0],
                estimator=ename, conditional_on_step=is_cond,
                n_eval=int(m.sum()), n_loh=int(y[m].sum()),
                loh_prev_pct=100.0 * float(y[m].mean()) if m.any() else np.nan,
                roc_auc=auc, ci95_lo=ci_lo, ci95_hi=ci_hi, tie_corrected_ap=ap,
            )
            # Add exploratory <=0.50 cutoff metrics for w_seg variants
            if ename in ("w_seg_conditional", "w_seg_wgd_binary_oracle", "w_seg_ploidy_B_oracle"):
                raw_w = -s[m]
                bm = binary_cutoff_metrics(y[m], (raw_w <= 0.50 + 1e-12).astype(int))
                row.update({k: bm.get(k, np.nan) for k in [
                    "sens_pct", "spec_pct", "fpr_pct", "ppv_pct", "npv_pct", "fdp_pct",
                    "called_prev_pct", "prev_err_pp",
                ]})
            t1_rows.append(row)
        # Also quiet step-absent genomes for wt_loss_sig
        quiet = sub[sub["w_seg"].isna()]
        if len(quiet) >= 20:
            yq = quiet["y_loh"].to_numpy(dtype=int)
            sq = quiet["score_wt_loss_sig"].to_numpy(dtype=float)
            ci_lo, ci_hi = bootstrap_auc_ci(yq, sq, n_boot=1000)
            t1_rows.append(dict(
                cohort=coh, platform=sub["platform"].iloc[0], ref_caller=sub["ref_caller"].iloc[0],
                estimator="wt_loss_sig_step_absent_quiet", conditional_on_step=False,
                n_eval=len(quiet), n_loh=int(yq.sum()), loh_prev_pct=100.0 * float(yq.mean()),
                roc_auc=safe_auc(yq, sq), ci95_lo=ci_lo, ci95_hi=ci_hi, tie_corrected_ap=safe_ap(yq, sq),
            ))
    t1_df = pd.DataFrame(t1_rows)
    t1_df.to_csv(RES_DIR / "table1_headline_3platform_metrics.csv", index=False)
    print(t1_df[["cohort", "estimator", "n_eval", "n_loh", "roc_auc", "tie_corrected_ap", "prev_err_pp"]].to_string(index=False), flush=True)

    # =========================================================================
    # TABLE 2: MATCHED PAIRED COMPARISONS (SAME PATIENTS, BOOTSTRAP 95% CI)
    # =========================================================================
    print("\n[2/7] Computing Table 2: Matched same-patient paired ΔAUC comparisons...", flush=True)
    t2_rows = []
    pairs = [
        ("wt_loss_sig_vs_RawVAF", "score_wt_loss_sig", "score_vaf"),
        ("wt_loss_sig_vs_RawSeg", "score_wt_loss_sig", "score_seg_loss"),
        ("w_seg_vs_wt_loss_sig_matched", "score_w_seg", "score_wt_loss_sig"),
        ("w_seg_ploidy_oracle_vs_w_seg", "score_w_seg_ploidy_oracle", "score_w_seg"),
        ("w_seg_ploidy_oracle_vs_wt_loss_sig", "score_w_seg_ploidy_oracle", "score_wt_loss_sig"),
        ("w_seg_wgd_binary_vs_w_seg", "score_w_seg_wgd_binary", "score_w_seg"),
    ]
    for coh in ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]:
        sub = p1[p1["cohort"] == coh]
        for pname, ca, cb in pairs:
            n, nloh, aa, ab, diff, lo, hi = paired_delta_auc_ci(
                sub["y_loh"].to_numpy(), sub[ca].to_numpy(), sub[cb].to_numpy(), n_boot=1000
            )
            t2_rows.append(dict(
                cohort=coh, comparison=pname, n_matched=n, n_loh=nloh,
                auc_A=aa, auc_B=ab, delta_auc=diff, ci95_lo=lo, ci95_hi=hi,
                significant_95ci=bool(np.isfinite(lo) and (lo > 0 or hi < 0)),
            ))
    t2_df = pd.DataFrame(t2_rows)
    t2_df.to_csv(RES_DIR / "table2_matched_paired_comparisons.csv", index=False)
    print(t2_df.to_string(index=False), flush=True)

    # =========================================================================
    # TABLE 3: SUPERVISED ML VS ZERO-TRAINING PHYSICS (LOCO-CV & ZERO-SHOT 3x3)
    # =========================================================================
    print("\n[3/7] Computing Table 3: Zero-training physics vs. supervised ML (TCGA LOCO-CV & 3x3 cross-platform)...", flush=True)
    ml_specs = build_ml_models()
    t3_rows = []

    # 3A. TCGA Leave-One-Cancer-Type-Out (LOCO) CV (strictly zero cancer-type leakage!)
    tcga_p1 = p1[p1["cohort"] == "TCGA_PanCan"].copy().reset_index(drop=True)
    cancers = sorted(tcga_p1["cancer_type"].unique())
    loco_preds = {m: np.full(len(tcga_p1), np.nan) for m in ml_specs}
    for mname, (fcols, factory) in ml_specs.items():
        is_hgb = mname.startswith("HGB")
        for ct in cancers:
            te_mask = (tcga_p1["cancer_type"] == ct).to_numpy()
            tr_mask = ~te_mask
            X_tr = _prep_X(tcga_p1.loc[tr_mask], fcols, is_hgb)
            y_tr = tcga_p1.loc[tr_mask, "y_loh"].to_numpy()
            X_te = _prep_X(tcga_p1.loc[te_mask], fcols, is_hgb)
            if not is_hgb:
                ok_tr = np.all(np.isfinite(X_tr), axis=1)
                ok_te = np.all(np.isfinite(X_te), axis=1)
            else:
                ok_tr = np.ones(len(X_tr), dtype=bool)
                ok_te = np.ones(len(X_te), dtype=bool)
            if ok_tr.sum() < 50 or ok_te.sum() == 0:
                continue
            mdl = factory()
            mdl.fit(X_tr[ok_tr], y_tr[ok_tr])
            probs = np.full(len(X_te), np.nan)
            probs[ok_te] = mdl.predict_proba(X_te[ok_te])[:, 1]
            loco_preds[mname][te_mask] = probs

    # Evaluate LOCO pooled + paired ΔAUC vs zero-training wt_loss_sig on IDENTICAL patients!
    y_tcga = tcga_p1["y_loh"].to_numpy()
    s_sig_tcga = tcga_p1["score_wt_loss_sig"].to_numpy()
    for mname, preds in loco_preds.items():
        m = np.isfinite(preds)
        cal = calibration_metrics(y_tcga[m], preds[m])
        n_m, nl_m, auc_ml, auc_sig, d_auc, d_lo, d_hi = paired_delta_auc_ci(
            y_tcga, preds, s_sig_tcga, n_boot=1000
        )
        t3_rows.append(dict(
            eval_regime="TCGA_LOCO_CV", train_cohort="TCGA_31_other_cancers", test_cohort="TCGA_PanCan_heldout",
            model=mname, n_eval=n_m, n_loh=nl_m,
            roc_auc=auc_ml, tie_corrected_ap=safe_ap(y_tcga[m], preds[m]),
            matched_wt_loss_sig_auc=auc_sig, delta_vs_wt_loss_sig=d_auc, delta_ci95_lo=d_lo, delta_ci95_hi=d_hi,
            **cal,
        ))

    # 3B. Zero-Shot Cross-Platform Transfer Matrix (all 6 off-diagonal pairs + within-cohort 5-fold CV)
    cohorts = ["TCGA_PanCan", "CPTAC3_GDC", "MSK_IMPACT_FFPE"]
    for tr_coh in cohorts:
        tr_df = p1[p1["cohort"] == tr_coh].reset_index(drop=True)
        for te_coh in cohorts:
            te_df = p1[p1["cohort"] == te_coh].reset_index(drop=True)
            y_te = te_df["y_loh"].to_numpy()
            s_sig_te = te_df["score_wt_loss_sig"].to_numpy()
            for mname, (fcols, factory) in ml_specs.items():
                is_hgb = mname.startswith("HGB")
                if tr_coh == te_coh:
                    # 5-fold stratified OOF CV within cohort
                    preds = np.full(len(te_df), np.nan)
                    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
                    X_all = _prep_X(te_df, fcols, is_hgb)
                    for tri, tei in skf.split(X_all, y_te):
                        ok_tr = np.ones(len(tri), dtype=bool) if is_hgb else np.all(np.isfinite(X_all[tri]), axis=1)
                        ok_te = np.ones(len(tei), dtype=bool) if is_hgb else np.all(np.isfinite(X_all[tei]), axis=1)
                        if ok_tr.sum() < 30 or ok_te.sum() == 0:
                            continue
                        mdl = factory()
                        mdl.fit(X_all[tri][ok_tr], y_te[tri][ok_tr])
                        p_fold = np.full(len(tei), np.nan)
                        p_fold[ok_te] = mdl.predict_proba(X_all[tei][ok_te])[:, 1]
                        preds[tei] = p_fold
                    regime = "Within_Cohort_5Fold_CV"
                else:
                    X_tr = _prep_X(tr_df, fcols, is_hgb)
                    y_tr = tr_df["y_loh"].to_numpy()
                    X_te = _prep_X(te_df, fcols, is_hgb)
                    ok_tr = np.ones(len(X_tr), dtype=bool) if is_hgb else np.all(np.isfinite(X_tr), axis=1)
                    ok_te = np.ones(len(X_te), dtype=bool) if is_hgb else np.all(np.isfinite(X_te), axis=1)
                    mdl = factory()
                    mdl.fit(X_tr[ok_tr], y_tr[ok_tr])
                    preds = np.full(len(X_te), np.nan)
                    preds[ok_te] = mdl.predict_proba(X_te[ok_te])[:, 1]
                    regime = "ZeroShot_CrossPlatform"

                m = np.isfinite(preds)
                cal = calibration_metrics(y_te[m], preds[m])
                n_m, nl_m, auc_ml, auc_sig, d_auc, d_lo, d_hi = paired_delta_auc_ci(
                    y_te, preds, s_sig_te, n_boot=1000
                )
                t3_rows.append(dict(
                    eval_regime=regime, train_cohort=tr_coh, test_cohort=te_coh,
                    model=mname, n_eval=n_m, n_loh=nl_m,
                    roc_auc=auc_ml, tie_corrected_ap=safe_ap(y_te[m], preds[m]),
                    matched_wt_loss_sig_auc=auc_sig, delta_vs_wt_loss_sig=d_auc, delta_ci95_lo=d_lo, delta_ci95_hi=d_hi,
                    **cal,
                ))
    t3_df = pd.DataFrame(t3_rows)
    t3_df.to_csv(RES_DIR / "table3_physics_vs_ml_transfer.csv", index=False)
    print(t3_df[t3_df["eval_regime"].isin(["TCGA_LOCO_CV", "ZeroShot_CrossPlatform"])][
        ["eval_regime", "train_cohort", "test_cohort", "model", "roc_auc", "matched_wt_loss_sig_auc", "delta_vs_wt_loss_sig", "brier", "cal_intercept", "prev_err_pp"]
    ].to_string(index=False), flush=True)

    # =========================================================================
    # TABLE 4: ADVERSARIAL FAILURE-MODE MAP (WGD, PLOIDY, PURITY, CN STATE, CLONALITY)
    # =========================================================================
    print("\n[4/7] Computing Table 4: Adversarial failure-mode strata (WGD, ploidy, purity, CN, clonality)...", flush=True)
    t4_rows = []
    for coh in cohorts:
        sub = p1[p1["cohort"] == coh].copy()
        strata_defs = [
            ("WGD", "WGD = 0 (Diploid-like)", sub["ref_wgd"] == 0),
            ("WGD", "WGD = 1 (Single doubling)", sub["ref_wgd"] == 1),
            ("WGD", "WGD >= 2 (Multi-doubled)", sub["ref_wgd"] >= 2),
            ("WGD", "WGD >= 1 (Any WGD)", sub["ref_wgd"] >= 1),
            ("Ploidy", "Ploidy < 2.5", sub["ref_ploidy"] < 2.5),
            ("Ploidy", "Ploidy 2.5 - <3.5", (sub["ref_ploidy"] >= 2.5) & (sub["ref_ploidy"] < 3.5)),
            ("Ploidy", "Ploidy >= 3.5", sub["ref_ploidy"] >= 3.5),
            ("Median_B", "Autosomal median B = 2", sub["ref_median_B"] == 2),
            ("Median_B", "Autosomal median B = 3", sub["ref_median_B"] == 3),
            ("Median_B", "Autosomal median B = 4", sub["ref_median_B"] == 4),
            ("Purity", "Purity < 20%", sub["ref_purity"] < 0.20),
            ("Purity", "Purity 20% - <40%", (sub["ref_purity"] >= 0.20) & (sub["ref_purity"] < 0.40)),
            ("Purity", "Purity 40% - <60%", (sub["ref_purity"] >= 0.40) & (sub["ref_purity"] < 0.60)),
            ("Purity", "Purity >= 60%", sub["ref_purity"] >= 0.60),
            ("CopyState", "1-copy (Hemizygous)", sub["total_cn"] == 1),
            ("CopyState", "2-copy (2:0 CN-LOH vs 1:1)", sub["total_cn"] == 2),
            ("CopyState", ">=3-copy (>=3:0 vs >=3:1+)", sub["total_cn"] >= 3),
            ("StepStatus", "Step present (w_seg defined)", sub["w_seg"].notna()),
            ("StepStatus", "Step absent (quiet genome)", sub["w_seg"].isna()),
            ("FGA_seg", "Low FGA (<20%)", sub["fga_seg"] < 0.20),
            ("FGA_seg", "Mid FGA (20%-50%)", (sub["fga_seg"] >= 0.20) & (sub["fga_seg"] < 0.50)),
            ("FGA_seg", "High FGA (>=50%)", sub["fga_seg"] >= 0.50),
        ]
        if coh == "MSK_IMPACT_FFPE":
            strata_defs += [
                ("Clonality", "FACETS Clonal", sub["caller_clonal"] == 1.0),
                ("Clonality", "FACETS Subclonal", sub["caller_clonal"] == 0.0),
                ("Clonality", "CCF >= 0.8", sub["caller_ccf"] >= 0.8),
                ("Clonality", "CCF < 0.8", sub["caller_ccf"] < 0.8),
            ]
        elif coh == "TCGA_PanCan":
            strata_defs += [
                ("SubclonalGenome", "Subclonal frac < 10%", sub["ref_subclonal_frac"] < 0.10),
                ("SubclonalGenome", "Subclonal frac >= 25%", sub["ref_subclonal_frac"] >= 0.25),
            ]

        for axis, slabel, mask in strata_defs:
            g = sub[mask.fillna(False)]
            if len(g) < 15:
                continue
            y = g["y_loh"].to_numpy(dtype=int)
            gw = g[g["w_seg"].notna()]
            yw = gw["y_loh"].to_numpy(dtype=int)
            # Empirical w_seg bias vs W*
            w_err = (gw["w_seg"] - gw["W_star"]).dropna()
            w_ora_err = (gw["w_seg_ploidy_oracle"] - gw["W_star"]).dropna()
            p_err = 100.0 * (gw["p_seg"] - gw["ref_purity"]).dropna()
            p_ora_err = 100.0 * (gw["p_seg_ploidy_oracle"] - gw["ref_purity"]).dropna()
            bm_w = binary_cutoff_metrics(yw, (gw["w_seg"] <= 0.50 + 1e-12).astype(int)) if len(gw) else {}
            bm_ora = binary_cutoff_metrics(
                gw.loc[gw["w_seg_ploidy_oracle"].notna(), "y_loh"].to_numpy(),
                (gw.loc[gw["w_seg_ploidy_oracle"].notna(), "w_seg_ploidy_oracle"] <= 0.50 + 1e-12).astype(int),
            ) if gw["w_seg_ploidy_oracle"].notna().any() else {}

            t4_rows.append(dict(
                cohort=coh, stratum_axis=axis, stratum=slabel,
                n_total=len(g), n_loh=int(y.sum()), loh_prev_pct=100.0 * float(y.mean()),
                wt_loss_sig_auc=safe_auc(y, g["score_wt_loss_sig"].to_numpy()),
                wt_loss_sig_ap=safe_ap(y, g["score_wt_loss_sig"].to_numpy()),
                raw_vaf_auc=safe_auc(y, g["score_vaf"].to_numpy()),
                n_wseg=len(gw),
                w_seg_auc=safe_auc(yw, gw["score_w_seg"].to_numpy()) if len(gw) else np.nan,
                w_seg_ap=safe_ap(yw, gw["score_w_seg"].to_numpy()) if len(gw) else np.nan,
                w_seg_sens_pct=bm_w.get("sens_pct", np.nan),
                w_seg_spec_pct=bm_w.get("spec_pct", np.nan),
                w_seg_fpr_pct=bm_w.get("fpr_pct", np.nan),
                w_seg_ppv_pct=bm_w.get("ppv_pct", np.nan),
                w_seg_prev_err_pp=bm_w.get("prev_err_pp", np.nan),
                mean_w_seg_minus_Wstar=float(w_err.mean()) if len(w_err) else np.nan,
                mean_p_seg_err_pp=float(p_err.mean()) if len(p_err) else np.nan,
                # Oracle ploidy-corrected recovery!
                w_seg_oracle_auc=safe_auc(yw, gw["score_w_seg_ploidy_oracle"].to_numpy()) if len(gw) else np.nan,
                w_seg_oracle_fpr_pct=bm_ora.get("fpr_pct", np.nan),
                w_seg_oracle_sens_pct=bm_ora.get("sens_pct", np.nan),
                w_seg_oracle_prev_err_pp=bm_ora.get("prev_err_pp", np.nan),
                mean_w_oracle_minus_Wstar=float(w_ora_err.mean()) if len(w_ora_err) else np.nan,
                mean_p_oracle_err_pp=float(p_ora_err.mean()) if len(p_ora_err) else np.nan,
            ))
    t4_df = pd.DataFrame(t4_rows)
    t4_df.to_csv(RES_DIR / "table4_adversarial_failure_modes.csv", index=False)
    print(t4_df[t4_df["stratum_axis"].isin(["WGD", "Median_B", "Purity", "CopyState"])][
        ["cohort", "stratum", "n_total", "wt_loss_sig_auc", "w_seg_auc", "w_seg_fpr_pct", "mean_w_seg_minus_Wstar", "w_seg_oracle_fpr_pct", "mean_w_oracle_minus_Wstar"]
    ].to_string(index=False), flush=True)

    # =========================================================================
    # TABLE 5: THREE REFERENCE ENDPOINTS (E1 MINOR LOH vs E2 SEQ WT ABSENCE vs E3 TSG/ONCOGENE)
    # =========================================================================
    print("\n[5/7] Computing Table 5: Three reference endpoints & gene-class / per-gene validation...", flush=True)
    t5_rows = []
    for coh in cohorts:
        sub_all = df[df["cohort"] == coh]
        sub_p1 = p1[p1["cohort"] == coh]
        # Endpoint E1 vs E2 on 1-per-patient
        for ep_name, ycol in [("E1_Minor_Allele_LOH", "y_loh"), ("E2_Seq_WT_Absent_Wstar_le_0.5", "y_wt_absent")]:
            for gscope, gdf in [("All_Drivers_1perPt", sub_p1), ("TSG_AllRows", sub_all[sub_all["gene_class"] == "TSG"]), ("Oncogene_AllRows", sub_all[sub_all["gene_class"] == "Oncogene"])]:
                if len(gdf) < 20:
                    continue
                y = gdf[ycol].to_numpy(dtype=int)
                s_sig = gdf["score_wt_loss_sig"].to_numpy()
                s_w = gdf["score_w_seg"].to_numpy()
                s_vaf = gdf["score_vaf"].to_numpy()
                gw = gdf[gdf["w_seg"].notna()]
                # Fraction of E1 LOH cases that are post-duplication (W* > 0.50)
                loh_only = gdf[gdf["y_loh"] == 1]
                frac_postdup = float((loh_only["W_star"] > 0.50).mean()) if len(loh_only) else np.nan
                t5_rows.append(dict(
                    cohort=coh, endpoint=ep_name, gene_scope=gscope,
                    n_eval=len(gdf), n_pos=int(y.sum()), pos_prev_pct=100.0 * float(y.mean()),
                    wt_loss_sig_auc=safe_auc(y, s_sig), wt_loss_sig_ap=safe_ap(y, s_sig),
                    w_seg_n=len(gw),
                    w_seg_auc=safe_auc(gw[ycol].to_numpy(), gw["score_w_seg"].to_numpy()),
                    w_seg_ap=safe_ap(gw[ycol].to_numpy(), gw["score_w_seg"].to_numpy()),
                    raw_vaf_auc=safe_auc(y, s_vaf),
                    frac_E1_LOH_with_Wstar_gt_0p5_pct=100.0 * frac_postdup,
                ))
    t5_df = pd.DataFrame(t5_rows)
    t5_df.to_csv(RES_DIR / "table5_three_endpoints_and_gene_classes.csv", index=False)
    print(t5_df[["cohort", "endpoint", "gene_scope", "n_eval", "n_pos", "wt_loss_sig_auc", "w_seg_auc", "raw_vaf_auc", "frac_E1_LOH_with_Wstar_gt_0p5_pct"]].to_string(index=False), flush=True)

    # =========================================================================
    # TABLE 6: PER-GENE VALIDATION (ALL 35 CANONICAL ONCOGENES & TSGs)
    # =========================================================================
    print("\n[6/7] Computing Table 6: Per-gene validation across TCGA, CPTAC-3, MSK...", flush=True)
    t6_rows = []
    for coh in cohorts:
        sub = df[df["cohort"] == coh]
        for gene, g in sub.groupby("gene"):
            y = g["y_loh"].to_numpy(dtype=int)
            if len(g) < 15 or y.sum() < 5 or (len(g) - y.sum()) < 5:
                continue
            gw = g[g["w_seg"].notna()]
            t6_rows.append(dict(
                cohort=coh, gene=gene, gene_class=g["gene_class"].iloc[0],
                n_eval=len(g), n_loh=int(y.sum()), loh_prev_pct=100.0 * float(y.mean()),
                wt_loss_sig_auc=safe_auc(y, g["score_wt_loss_sig"].to_numpy()),
                wt_loss_sig_ap=safe_ap(y, g["score_wt_loss_sig"].to_numpy()),
                raw_vaf_auc=safe_auc(y, g["score_vaf"].to_numpy()),
                raw_seg_auc=safe_auc(y, g["score_seg_loss"].to_numpy()),
                w_seg_n=len(gw),
                w_seg_auc=safe_auc(gw["y_loh"].to_numpy(), gw["score_w_seg"].to_numpy()),
                w_seg_oracle_auc=safe_auc(gw["y_loh"].to_numpy(), gw["score_w_seg_ploidy_oracle"].to_numpy()),
                delta_sig_minus_vaf=safe_auc(y, g["score_wt_loss_sig"].to_numpy()) - safe_auc(y, g["score_vaf"].to_numpy()),
            ))
    t6_df = pd.DataFrame(t6_rows).sort_values(["cohort", "gene_class", "n_eval"], ascending=[True, True, False])
    t6_df.to_csv(RES_DIR / "table6_per_gene_pan_cancer.csv", index=False)
    print(f"  Saved {len(t6_df)} gene-cohort rows (top 15 TCGA by N):", flush=True)
    print(t6_df[t6_df["cohort"] == "TCGA_PanCan"].sort_values("n_eval", ascending=False).head(15)[
        ["gene", "gene_class", "n_eval", "n_loh", "wt_loss_sig_auc", "w_seg_auc", "raw_vaf_auc", "delta_sig_minus_vaf"]
    ].to_string(index=False), flush=True)

    # =========================================================================
    # TABLE 7: PER-CANCER-TYPE VALIDATION (ALL TCGA 32-33 CANCERS & CPTAC-3 ORGANS)
    # =========================================================================
    print("\n[7/7] Computing Table 7: Per-cancer-type validation across TCGA & CPTAC-3...", flush=True)
    t7_rows = []
    for coh in ["TCGA_PanCan", "CPTAC3_GDC"]:
        sub = p1[p1["cohort"] == coh]
        for ct, g in sub.groupby("cancer_type"):
            y = g["y_loh"].to_numpy(dtype=int)
            if len(g) < 15 or y.sum() < 5 or (len(g) - y.sum()) < 5:
                continue
            gw = g[g["w_seg"].notna()]
            bm = binary_cutoff_metrics(gw["y_loh"].to_numpy(), (gw["w_seg"] <= 0.50 + 1e-12).astype(int)) if len(gw) else {}
            wgd_pct = 100.0 * float((g["ref_wgd"] >= 1).mean()) if g["ref_wgd"].notna().any() else np.nan
            t7_rows.append(dict(
                cohort=coh, cancer_type=ct, n_patients=len(g), n_loh=int(y.sum()),
                loh_prev_pct=100.0 * float(y.mean()), wgd_pct=wgd_pct,
                mean_purity=float(g["ref_purity"].mean()),
                wt_loss_sig_auc=safe_auc(y, g["score_wt_loss_sig"].to_numpy()),
                wt_loss_sig_ap=safe_ap(y, g["score_wt_loss_sig"].to_numpy()),
                raw_vaf_auc=safe_auc(y, g["score_vaf"].to_numpy()),
                raw_seg_auc=safe_auc(y, g["score_seg_loss"].to_numpy()),
                w_seg_n=len(gw),
                w_seg_auc=safe_auc(gw["y_loh"].to_numpy(), gw["score_w_seg"].to_numpy()),
                w_seg_oracle_auc=safe_auc(gw["y_loh"].to_numpy(), gw["score_w_seg_ploidy_oracle"].to_numpy()),
                w_seg_fpr_pct=bm.get("fpr_pct", np.nan),
                w_seg_prev_err_pp=bm.get("prev_err_pp", np.nan),
            ))
    t7_df = pd.DataFrame(t7_rows).sort_values(["cohort", "n_patients"], ascending=[True, False])
    t7_df.to_csv(RES_DIR / "table7_per_cancer_type_validation.csv", index=False)
    print(f"  Saved {len(t7_df)} cancer-type rows! Top 15 TCGA + all CPTAC-3:", flush=True)
    print(t7_df.groupby("cohort").head(12)[
        ["cohort", "cancer_type", "n_patients", "loh_prev_pct", "wgd_pct", "wt_loss_sig_auc", "w_seg_auc", "raw_vaf_auc", "w_seg_fpr_pct"]
    ].to_string(index=False), flush=True)

    # Save compact summary JSON for fast reference
    summary = {
        "total_variant_rows": int(len(df)),
        "total_unique_patients": int(len(p1)),
        "cohorts": {
            coh: {
                "variant_rows": int((df["cohort"] == coh).sum()),
                "unique_patients": int((p1["cohort"] == coh).sum()),
                "cancer_types": int(p1.loc[p1["cohort"] == coh, "cancer_type"].nunique()),
                "genes": int(df.loc[df["cohort"] == coh, "gene"].nunique()),
                "loh_events_1perPt": int(p1.loc[p1["cohort"] == coh, "y_loh"].sum()),
            }
            for coh in cohorts
        },
        "runtime_sec": round(time.time() - t0, 1),
    }
    with open(RES_DIR / "benchmark_run_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== BENCHMARK COMPLETE in {time.time()-t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
