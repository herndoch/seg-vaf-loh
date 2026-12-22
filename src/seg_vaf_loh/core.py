"""
Core summary-data estimators and input-scale QC for exploratory locus-level
allelic-imbalance screening from continuous copy-number segment (.seg) and
somatic mutation VAF tables (requiring no raw BAM or explicit germline BAF inputs).

Mathematical basis and non-identifiability boundaries
-----------------------------------------------------
Let:
  - p     = cellular tumor purity in (0, 1]
  - C     = M + W = local tumor total copy number (mutant M, wild-type W)
  - B     = tumor autosomal copy-number baseline corresponding to the
            length-weighted median of log2 ratios (B = 2 in diploid genomes)
  - L     = absolute tumor copy number of the selected deletion step
  - d     = B - L = downward deletion step size (d = 1 for unit step L = B - 1)
  - D(x)  = 2 * (1 - p) + p * x = mixed tumor-normal copy dosage
  - alpha = p / D(B)

Under this idealized clonal mixture model with unbiased read sampling and
diploid normal cells carrying zero mutant copies:

    R_seg = D(C) / D(B) = 1 + alpha * (C - B)
    VAF   = (p * M) / D(C)   =>   R_seg * VAF = alpha * M

Subtracting R_seg * (1 - VAF) from 1 eliminates C and M identically at fixed (B, W, p):

    wt_loss_sig = 1 - R_seg * (1 - VAF) = alpha * (B - W) = p * (B - W) / [2*(1 - p) + p*B]

IMPORTANT NON-IDENTIFIABILITY & FAILURE MODES (EXPLICITLY CHARACTERIZED):
1. Retained-WT crossings above 0.60 / 0.75 in aneuploid/WGD genomes:
   - At diploid baseline B = 2, W = 1, wt_loss_sig = p / 2 <= 0.50 for all p <= 1.
   - At tetraploid baseline B = 4, W = 1 (e.g., 3:1 or 4:1 retained-WT loci, or
     a local balanced 1:1 locus in a B = 4 genome), wt_loss_sig = 3p / (2 + 2p)
     crosses 0.60 at p = 2/3 and reaches 0.75 at p = 1.00.
   - Consequently, `allelic_imbalance_screen_flag` (sig >= 0.60) and
     `high_imbalance_vaf_flag` (sig >= 0.75 & VAF >= 0.75) are summary-data
     allelic-imbalance screening proxies — NOT physical W = 0 diagnostics,
     NOT universal sub-1% FPR tests, and NOT physical copy-state identifiers.
2. Diploid unit-step domain & homozygous-deletion abstention (`w_seg`):
   - A diploid 1-copy deletion (B = 2, L = 1) satisfies dlog2 = log2(1 - p/2) in [-1.0, 0).
   - Steps deeper than -1.00 (e.g., -1.20 from a homozygous 2 -> 0 deletion at p = 0.565,
     or multi-copy WGD steps) violate p_seg_raw <= 1.0. In v0.4.3, default
     `loss_step_bounds=(-1.00, -0.15)` and `abstain_if_p_seg_gt_one=True` abstain
     (emitting `p_seg = NaN`, `w_seg = NaN`, `p_seg_status = "abstain_exceeds_diploid_unit_limit"`)
     instead of capping `p_seg = 1.0` and outputting distorted numeric W estimates.
3. Structural ploidy bias & non-unit WGD step abstention (`w_seg_ploidy`):
   - For a unit step (d = 1, L = B - 1): w_seg - W = 2 - B.
   - When B is supplied (`ploidy_col`), physical unit-step inversion requires
     `denom = 1 - 0.5 * (B - 2) * p_seg > 0.05` and `0 < p_seg / denom <= 1`.
   - In v0.4.3, whenever `p_seg_ploidy_status != "valid"` (e.g., multi-copy WGD
     deletions with `L <= B - 2` that yield `p_seg_ploidy_raw > 1` or singular
     denominators), `w_seg_ploidy` and `exploratory_wseg_ploidy_flag` abstain (`NaN`).
4. Joint (B, L) non-identifiability (Proposition 2):
   - Even at known B = 4 and valid domain, State A (B=4, p=1/2, L=3, C=4, M=2, W=2)
     and State B (B=4, p=1/5, L=2, C=4, M=4, W=0) yield identical `.seg` + VAF
     summaries (R = 1, R_step = 5/6, VAF = 1/3) while having opposite W (2 vs 0).
"""

from __future__ import annotations

from typing import Any, Literal, Optional, Sequence, Tuple
import warnings
import numpy as np
import pandas as pd

AUTOSOMES = {str(k) for k in range(1, 23)}

_SEG_ALIASES = {
    "ID": ["id", "gdc_aliquot", "gdc_aliquot_id", "sample", "sample_id", "tumor_sample_barcode"],
    "chrom": ["chrom", "chromosome", "chr"],
    "loc.start": ["loc.start", "start", "loc_start", "start_position"],
    "loc.end": ["loc.end", "end", "loc_end", "end_position"],
    "seg.mean": ["seg.mean", "segment_mean", "log2", "seg_mean"],
}

_TARGET_ALIASES = {
    "sample_id": ["sample_id", "tumor_sample_barcode", "sample", "sid", "id"],
    "chrom": ["chrom", "chromosome", "chr"],
    "pos": ["pos", "start_position", "start", "position"],
    "vaf": ["vaf", "t_vaf"],
}

_GENERATED_SEG_COLS = frozenset({
    "seg_auto_med",
    "seg_dlog2",
    "R_seg",
    "p_seg",
    "p_seg_raw",
    "p_seg_status",
    "p_seg_defined",
    "n_loss_segs",
    "n_clipped_deep_loss_segs",
    "overlapping_seg_flag",
    "non_autosomal_flag",
})

_GENERATED_METRIC_COLS = frozenset({
    "wt_loss_sig",
    "zero_vaf_flag",
    "extreme_r_flag",
    "allelic_imbalance_screen_flag",
    "high_imbalance_vaf_flag",
    "segment_gain_flag",
    "imbalance_screen_stratum",
    "w_seg",
    "w_seg_status",
    "est_mutant_copies_diploid_ref",
    "exploratory_wseg_flag",
    "p_seg_ploidy",
    "p_seg_ploidy_raw",
    "p_seg_ploidy_status",
    "w_seg_ploidy",
    "w_seg_ploidy_status",
    "exploratory_wseg_ploidy_flag",
    "w_ext_purity",
    "exploratory_wext_flag",
})


def _normalize_id_series(series: pd.Series) -> pd.Series:
    """Preserve exact string IDs (including leading zeros) and map blank/missing IDs to None."""
    na = pd.isna(series)
    s = series.astype(str).str.strip()
    return s.where((~na) & (s != ""), None).astype("object")


def _normalize_chrom(series: pd.Series) -> pd.Series:
    """Normalize chromosome strings: strip whitespace, 'chr' prefix, and trailing '.0' from floats."""
    na = pd.isna(series)
    s = series.astype(str).str.strip()
    s = s.str.replace(r"(?i)^chr", "", regex=True)
    s = s.str.replace(r"^(\d+)\.0$", r"\1", regex=True)
    up = s.str.upper()
    s = s.where(~up.isin({"X", "Y", "M", "MT"}), up)
    return s.where((~na) & (s != ""), None).astype("object")


def _weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float = 0.5) -> float:
    order = np.argsort(values, kind="mergesort")
    v_s = values[order]
    w_s = weights[order]
    total = np.sum(w_s)
    if total <= 0:
        return float("nan")
    cum = np.cumsum(w_s) / total
    idx = int(np.searchsorted(cum, q, side="left"))
    idx = min(idx, len(v_s) - 1)
    return float(v_s[idx])


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    return _weighted_quantile(values, weights, 0.5)


def _resolve_columns(columns: Sequence[str], alias_map: dict[str, list[str]]) -> dict[str, str]:
    """Case-insensitive mapping from existing dataframe column names -> canonical names."""
    lower_to_orig = {c.lower().strip(): c for c in columns}
    rename = {}
    for canon, aliases in alias_map.items():
        if canon in columns:
            continue
        for al in aliases:
            if al in lower_to_orig:
                rename[lower_to_orig[al]] = canon
                break
    return rename


def audit_seg_scale(
    seg_df: pd.DataFrame,
    *,
    seg_id_col: str = "ID",
    seg_chrom_col: str = "chrom",
    seg_mean_col: str = "seg.mean",
    min_unique_values: int = 15,
    max_exact_integer_frac: float = 0.50,
    max_abs_median: float = 0.50,
    min_spread_p95_p05: float = 0.05,
    min_negative_frac: float = 0.01,
) -> dict[str, Any]:
    """Audit whether a `.seg` table plausibly represents continuous autosomal log2 copy ratios.

    Catches four empirically verified public-portal failure modes before scoring:
      1. Discrete integer copy calls stuffed into `.seg` (e.g., OncoSG, DKFZ pediatric)
      2. Non-log2 or severely shifted baselines (e.g., GENIE UHN median +1.585)
      3. Strictly non-negative / non-centered values (e.g., mixed_allen_2018 min +0.00009)
      4. Compressed near-constant segment values where R_seg ~= 1 turns wt_loss_sig into raw VAF

    Passing this heuristic indicates plausible continuous log2 inputs; it does NOT verify
    per-sample calibration against true allele-specific copy number.
    """
    seg_in = seg_df.rename(columns=_resolve_columns(seg_df.columns, _SEG_ALIASES))
    missing = {seg_id_col, seg_chrom_col, seg_mean_col} - set(seg_in.columns)
    if missing:
        raise ValueError(f"seg_df missing required columns for QC audit: {sorted(missing)}")

    norm_ch = _normalize_chrom(seg_in[seg_chrom_col])
    vals = pd.to_numeric(seg_in[seg_mean_col], errors="coerce")
    auto_mask = norm_ch.isin(AUTOSOMES) & vals.notna() & np.isfinite(vals)
    auto_vals = vals.loc[auto_mask].to_numpy(float)
    n_auto = int(len(auto_vals))
    n_samples = int(_normalize_id_series(seg_in.loc[auto_mask, seg_id_col]).dropna().nunique())

    if n_auto == 0:
        return {
            "qc_pass": False,
            "qc_status": "fail_empty_autosomes",
            "n_samples": 0,
            "n_autosomal_rows": 0,
            "n_unique_values": 0,
            "frac_exact_integers": float("nan"),
            "median_seg_mean": float("nan"),
            "min_seg_mean": float("nan"),
            "p05_seg_mean": float("nan"),
            "p95_seg_mean": float("nan"),
            "frac_negative": float("nan"),
        }

    n_uniq = int(len(np.unique(np.round(auto_vals, 8))))
    nz_vals = auto_vals[~np.isclose(auto_vals, 0.0, atol=1e-9)]
    frac_int = float(np.mean(np.isclose(auto_vals, np.round(auto_vals), atol=1e-9)))
    frac_nz_int = float(np.mean(np.isclose(nz_vals, np.round(nz_vals), atol=1e-9))) if len(nz_vals) > 0 else 1.0
    med_v = float(np.median(auto_vals))
    min_v = float(np.min(auto_vals))
    p05_v = float(np.percentile(auto_vals, 5))
    p95_v = float(np.percentile(auto_vals, 95))
    frac_neg = float(np.mean(auto_vals < 0.0))

    reasons = []
    if n_uniq < min_unique_values or frac_nz_int >= max_exact_integer_frac:
        reasons.append("fail_discrete_coded_seg")
    if abs(med_v) > max_abs_median:
        reasons.append("fail_non_log2_baseline_shift")
    if min_v >= 0.0 or frac_neg < min_negative_frac:
        reasons.append("fail_non_negative_or_no_losses")
    if (p95_v - p05_v) < min_spread_p95_p05:
        reasons.append("fail_compressed_range")

    return {
        "qc_pass": len(reasons) == 0,
        "qc_status": "pass" if len(reasons) == 0 else ";".join(reasons),
        "n_samples": n_samples,
        "n_autosomal_rows": n_auto,
        "n_unique_values": n_uniq,
        "frac_exact_integers": round(frac_int, 4),
        "frac_nonzero_exact_integers": round(frac_nz_int, 4),
        "median_seg_mean": round(med_v, 4),
        "min_seg_mean": round(min_v, 4),
        "p05_seg_mean": round(p05_v, 4),
        "p95_seg_mean": round(p95_v, 4),
        "frac_negative": round(frac_neg, 4),
    }


def extract_seg_features(
    seg_df: pd.DataFrame,
    targets_df: pd.DataFrame,
    *,
    seg_id_col: str = "ID",
    seg_chrom_col: str = "chrom",
    seg_start_col: str = "loc.start",
    seg_end_col: str = "loc.end",
    seg_mean_col: str = "seg.mean",
    target_id_col: str = "sample_id",
    target_chrom_col: str = "chrom",
    target_pos_col: str = "pos",
    loss_step_bounds: Tuple[float, float] = (-1.00, -0.15),
    loss_step_quantile: float = 0.50,
    min_loss_seg_bp: float = 5e6,
    abstain_if_p_seg_gt_one: bool = True,
    cap_p_seg_at_one: bool = False,
    purity_clip: Optional[Tuple[float, float]] = None,
    overlap_policy: Literal["narrowest", "nan", "error"] = "narrowest",
    allow_overwrite: bool = False,
) -> pd.DataFrame:
    """Extract recentered locus copy ratio `R_seg` and `.seg` loss-step heuristic `p_seg`.

    Guardrails (v0.4.3)
    -------------------
    - Default `loss_step_bounds=(-1.00, -0.15)` matches the exact physical domain of a
      diploid single-copy deletion (`log2(1 - p/2) in [-1.0, 0)` for `p in (0, 1]`),
      preventing homozygous (`2 -> 0`, e.g., `-1.20` at `p = 0.565`) or multi-copy WGD
      deletions from entering as fake unit steps while preserving high-purity diploid
      unit deletions up to `p = 1.00`.
    - Emits unclipped `p_seg_raw` and `p_seg_status` (`"valid"`,
      `"abstain_exceeds_diploid_unit_limit"`, `"capped_at_one"`, `"missing_step"`).
    - With default `abstain_if_p_seg_gt_one=True`, any step yielding `p_seg_raw > 1.0`
      (e.g., if the caller widens `loss_step_bounds` below `-1.00`) abstains (`p_seg = NaN`)
      rather than silently capping at `1.0` and distorting downstream `w_seg`.
    - Blank/missing IDs never join across rows; integral float chromosomes normalize cleanly;
      non-autosomal targets set `non_autosomal_flag` and return `NaN`.
    """
    if overlap_policy not in ("narrowest", "nan", "error"):
        raise ValueError(f"Unsupported overlap_policy: {overlap_policy!r}")
    if not (0.0 < loss_step_quantile <= 1.0):
        raise ValueError(f"loss_step_quantile must be in (0, 1], got {loss_step_quantile!r}")
    if loss_step_bounds[0] >= loss_step_bounds[1]:
        raise ValueError(f"loss_step_bounds must satisfy lo < hi, got {loss_step_bounds!r}")

    seg_in = seg_df.rename(columns=_resolve_columns(seg_df.columns, _SEG_ALIASES))
    tgt_in = targets_df.rename(columns=_resolve_columns(targets_df.columns, _TARGET_ALIASES))

    required_seg = {seg_id_col, seg_chrom_col, seg_start_col, seg_end_col, seg_mean_col}
    missing_seg = required_seg - set(seg_in.columns)
    if missing_seg:
        raise ValueError(f"seg_df missing required columns: {sorted(missing_seg)}")

    required_tgt = {target_id_col, target_chrom_col, target_pos_col}
    missing_tgt = required_tgt - set(tgt_in.columns)
    if missing_tgt:
        raise ValueError(f"targets_df missing required columns: {sorted(missing_tgt)}")

    if not allow_overwrite:
        collisions = sorted(_GENERATED_SEG_COLS.intersection(tgt_in.columns))
        if collisions:
            raise ValueError(
                f"targets_df contains columns colliding with generated .seg outputs: {collisions}. "
                "Rename those columns or pass allow_overwrite=True."
            )

    out = tgt_in.copy()
    out["_norm_id"] = _normalize_id_series(out[target_id_col])
    out["_norm_chrom"] = _normalize_chrom(out[target_chrom_col])
    out["_norm_pos"] = pd.to_numeric(out[target_pos_col], errors="coerce")

    target_ids = set(x for x in out["_norm_id"].dropna().unique() if x is not None)
    seg_norm_ids = _normalize_id_series(seg_in[seg_id_col])
    seg = seg_in[seg_norm_ids.isin(target_ids)].copy()
    seg["_norm_id"] = seg_norm_ids[seg_norm_ids.isin(target_ids)]
    seg["_norm_chrom"] = _normalize_chrom(seg[seg_chrom_col])
    seg["_start"] = pd.to_numeric(seg[seg_start_col], errors="coerce")
    seg["_end"] = pd.to_numeric(seg[seg_end_col], errors="coerce")
    seg["_mean"] = pd.to_numeric(seg[seg_mean_col], errors="coerce")
    seg = seg.dropna(subset=["_norm_id", "_norm_chrom", "_start", "_end", "_mean"])
    seg = seg[seg["_end"] >= seg["_start"]].copy()

    sample_stats = {}
    seg_by_sample = {}
    lo_b, hi_b = loss_step_bounds
    eps_one = 1e-9

    if len(seg) > 0:
        seg_ids_arr = seg["_norm_id"].to_numpy()
        seg_ch_arr = seg["_norm_chrom"].to_numpy()
        seg_st_arr = seg["_start"].to_numpy(float)
        seg_en_arr = seg["_end"].to_numpy(float)
        seg_mn_arr = seg["_mean"].to_numpy(float)
        seg_auto_arr = seg["_norm_chrom"].isin(AUTOSOMES).to_numpy(bool)
        seg_len_arr = np.maximum(seg_en_arr - seg_st_arr, 1.0)

        # Single-pass numpy-indexed grouping (avoids slow nested pandas DataFrameGroupBy)
        id_groups = seg.groupby("_norm_id", sort=False).indices
        for sid, idxs in id_groups.items():
            a_mask = seg_auto_arr[idxs]
            if not np.any(a_mask):
                continue
            a_idxs = idxs[a_mask]
            lengths = seg_len_arr[a_idxs]
            means = seg_mn_arr[a_idxs]
            med_auto = _weighted_median(means, lengths)
            dseg = means - med_auto
            loss_mask = (dseg <= hi_b + eps_one) & (dseg >= lo_b - eps_one) & (lengths >= min_loss_seg_bp)
            deep_clip_mask = (dseg < lo_b - eps_one) & (lengths >= min_loss_seg_bp)
            n_loss = int(np.sum(loss_mask))
            n_deep_clip = int(np.sum(deep_clip_mask))
            if n_loss > 0:
                dseg_loss = _weighted_quantile(dseg[loss_mask], lengths[loss_mask], loss_step_quantile)
                p_seg_raw = float(2.0 * (1.0 - (2.0 ** dseg_loss)))
                if purity_clip is not None:
                    p_seg = float(np.clip(p_seg_raw, purity_clip[0], purity_clip[1]))
                    p_status = "clipped_custom" if not np.isclose(p_seg, p_seg_raw) else "valid"
                elif p_seg_raw > 1.0 + eps_one:
                    if abstain_if_p_seg_gt_one and not cap_p_seg_at_one:
                        p_seg = float("nan")
                        p_status = "abstain_exceeds_diploid_unit_limit"
                    elif cap_p_seg_at_one:
                        p_seg = 1.0
                        p_status = "capped_at_one"
                    else:
                        p_seg = p_seg_raw
                        p_status = "unclipped_gt_1"
                else:
                    p_seg = min(p_seg_raw, 1.0)
                    p_status = "valid"
            else:
                p_seg_raw = float("nan")
                p_seg = float("nan")
                p_status = "missing_step"
            sample_stats[sid] = (med_auto, p_seg, p_seg_raw, p_status, n_loss, n_deep_clip)

            # Fast per-chromosome index dict using numpy arrays
            by_chr: dict[str, list[int]] = {}
            for k in idxs:
                ch_k = seg_ch_arr[k]
                if ch_k in by_chr:
                    by_chr[ch_k].append(k)
                else:
                    by_chr[ch_k] = [k]
            seg_by_sample[sid] = {
                ch_k: (seg_st_arr[c_i], seg_en_arr[c_i], seg_mn_arr[c_i])
                for ch_k, c_i in by_chr.items()
            }

    auto_meds = np.full(len(out), np.nan, dtype=float)
    p_segs = np.full(len(out), np.nan, dtype=float)
    p_seg_raws = np.full(len(out), np.nan, dtype=float)
    p_statuses = np.full(len(out), "missing_step", dtype="object")
    n_losses = np.zeros(len(out), dtype=int)
    n_deep_clips = np.zeros(len(out), dtype=int)
    dlog2s = np.full(len(out), np.nan, dtype=float)
    overlap_flags = np.zeros(len(out), dtype=bool)
    non_auto_flags = np.zeros(len(out), dtype=bool)

    for idx, (sid, ch, pos) in enumerate(
        zip(out["_norm_id"], out["_norm_chrom"], out["_norm_pos"])
    ):
        if ch is not None and ch not in AUTOSOMES:
            non_auto_flags[idx] = True
            p_statuses[idx] = "non_autosomal"
            continue
        if sid is None:
            continue
        st = sample_stats.get(sid)
        if st is None:
            continue
        med_auto, p_seg, p_seg_raw, p_status, n_loss, n_deep_clip = st
        auto_meds[idx] = med_auto
        p_segs[idx] = p_seg
        p_seg_raws[idx] = p_seg_raw
        p_statuses[idx] = p_status
        n_losses[idx] = n_loss
        n_deep_clips[idx] = n_deep_clip
        if not np.isfinite(pos) or ch is None:
            continue
        chr_data = seg_by_sample[sid].get(ch)
        if chr_data is None:
            continue
        starts, ends, means = chr_data
        hits = np.where((starts <= pos) & (ends >= pos))[0]
        if len(hits) == 1:
            dlog2s[idx] = float(means[hits[0]]) - med_auto
        elif len(hits) > 1:
            overlap_flags[idx] = True
            if overlap_policy == "error":
                raise ValueError(f"Overlapping segments at {sid} chr{ch}:{int(pos)} ({len(hits)} segments)")
            elif overlap_policy == "nan":
                dlog2s[idx] = float("nan")
            else:
                spans = ends[hits] - starts[hits]
                min_span = np.min(spans)
                best = hits[spans == min_span]
                chosen_mean = float(np.median(means[best]))
                dlog2s[idx] = chosen_mean - med_auto

    if np.any(non_auto_flags):
        warnings.warn(
            f"{int(np.sum(non_auto_flags))} target row(s) map to non-autosomal chromosomes "
            "(e.g., X/Y); autosomal diploid-normal scoring is unsupported and returns NaN.",
            UserWarning,
            stacklevel=2,
        )

    out["seg_auto_med"] = auto_meds
    out["seg_dlog2"] = dlog2s
    with np.errstate(over="ignore", invalid="ignore"):
        r_vals = np.power(2.0, dlog2s)
    out["R_seg"] = np.where(np.isfinite(r_vals) & (r_vals > 0.0), r_vals, np.nan)
    out["p_seg"] = p_segs
    out["p_seg_raw"] = p_seg_raws
    out["p_seg_status"] = p_statuses
    out["p_seg_defined"] = np.isfinite(p_segs)
    out["n_loss_segs"] = n_losses
    out["n_clipped_deep_loss_segs"] = n_deep_clips
    out["overlapping_seg_flag"] = overlap_flags
    out["non_autosomal_flag"] = non_auto_flags
    return out.drop(columns=["_norm_id", "_norm_chrom", "_norm_pos"])


def compute_wt_loss_metrics(
    df: pd.DataFrame,
    *,
    vaf_col: str = "vaf",
    r_col: str = "R_seg",
    purity_col: str = "p_seg",
    ploidy_col: Optional[str] = None,
    external_purity_col: Optional[str] = None,
    external_purity_scale: Literal["fraction", "percent"] = "fraction",
    w_thresh: float = 0.50,
    screen_sig_thresh: float = 0.60,
    high_imbalance_sig_thresh: float = 0.75,
    high_imbalance_vaf_thresh: float = 0.75,
    gain_dlog2_thresh: float = 0.15,
    del_dlog2_thresh: float = -0.15,
    allow_zero_vaf: bool = False,
    boundary_tol: float = 1e-12,
    extreme_r_threshold: float = 10.0,
    allow_overwrite: bool = False,
) -> pd.DataFrame:
    """Compute allelic-imbalance screening score `wt_loss_sig` and abstention-guarded `w_seg` / `w_seg_ploidy`.

    Notes (v0.4.3)
    --------------
    - `allelic_imbalance_screen_flag` (`wt_loss_sig >= 0.60`) and `high_imbalance_vaf_flag`
      (`wt_loss_sig >= 0.75 & vaf >= 0.75`) are summary-data allelic-imbalance screening
      proxies. They do NOT establish complete WT loss (W = 0) or physical copy states,
      and are crossed by retained-WT loci in WGD/aneuploid tumors (e.g., B = 4 3:1 or 4:1
      at purity >= 2/3).
    - `imbalance_screen_stratum` classifies rows strictly by summary-data score and
      recentered segment direction (`high_imbalance_loss_seg`,
      `high_imbalance_near_neutral_seg`, `high_imbalance_gain_seg`,
      `below_screen_gain_seg`, `below_screen_threshold`, `unscored`).
    - When `ploidy_col` is supplied, `w_seg_ploidy` and `exploratory_wseg_ploidy_flag`
      explicitly ABSTAIN (`NaN`) whenever `p_seg_ploidy_status != "valid"` (e.g.,
      multi-copy WGD steps violating the unit-step domain `p_seg <= 2/B`).
    - Validates requested columns upfront, rejects output-column collisions unless
      `allow_overwrite=True`, and snapshots all inputs before writing generated columns.
    """
    out = df.copy()
    if vaf_col not in out.columns:
        raise ValueError(f"vaf_col {vaf_col!r} not found in dataframe.")
    if r_col not in out.columns:
        raise ValueError(f"r_col {r_col!r} not found in dataframe.")
    if ploidy_col is not None and ploidy_col not in out.columns:
        raise ValueError(f"ploidy_col {ploidy_col!r} not found in dataframe.")
    if external_purity_col is not None and external_purity_col not in out.columns:
        raise ValueError(f"external_purity_col {external_purity_col!r} not found in dataframe.")

    has_purity_col = purity_col in out.columns
    cols_to_write = {
        "wt_loss_sig",
        "zero_vaf_flag",
        "extreme_r_flag",
        "allelic_imbalance_screen_flag",
        "high_imbalance_vaf_flag",
        "segment_gain_flag",
        "imbalance_screen_stratum",
    }
    if has_purity_col:
        cols_to_write.update({
            "w_seg", "w_seg_status", "est_mutant_copies_diploid_ref", "exploratory_wseg_flag",
        })
    if ploidy_col is not None:
        cols_to_write.update({
            "p_seg_ploidy", "p_seg_ploidy_raw", "p_seg_ploidy_status",
            "w_seg_ploidy", "w_seg_ploidy_status", "exploratory_wseg_ploidy_flag",
        })
    if external_purity_col is not None:
        cols_to_write.update({"w_ext_purity", "exploratory_wext_flag"})

    if not allow_overwrite:
        collisions = sorted(cols_to_write.intersection(out.columns))
        if collisions:
            raise ValueError(
                f"Input dataframe contains columns colliding with generated metric outputs: "
                f"{collisions}. Rename those columns or pass allow_overwrite=True."
            )

    # Snapshot all inputs before writing generated columns
    vaf_raw = pd.to_numeric(out[vaf_col], errors="coerce").to_numpy(float)
    r_raw = pd.to_numeric(out[r_col], errors="coerce").to_numpy(float)
    p_raw = pd.to_numeric(out[purity_col], errors="coerce").to_numpy(float) if has_purity_col else None
    p_status_in = out["p_seg_status"].astype(str).to_numpy() if "p_seg_status" in out.columns else None
    b_raw = pd.to_numeric(out[ploidy_col], errors="coerce").to_numpy(float) if ploidy_col is not None else None
    p_ext_raw = (
        pd.to_numeric(out[external_purity_col], errors="coerce").to_numpy(float)
        if external_purity_col is not None
        else None
    )

    zero_vaf_flag = np.isfinite(vaf_raw) & (vaf_raw == 0.0)
    if allow_zero_vaf:
        valid_vaf = np.isfinite(vaf_raw) & (vaf_raw >= 0.0) & (vaf_raw <= 1.0)
    else:
        valid_vaf = np.isfinite(vaf_raw) & (vaf_raw > 0.0) & (vaf_raw <= 1.0)
    vaf = np.where(valid_vaf, vaf_raw, np.nan)
    r_seg = np.where(np.isfinite(r_raw) & (r_raw > 0.0), r_raw, np.nan)

    # Primary portable allelic-imbalance ranking score
    wt_loss_sig = 1.0 - r_seg * (1.0 - vaf)
    extreme_r_flag = np.where(np.isfinite(r_seg), (r_seg > extreme_r_threshold), False)
    with np.errstate(divide="ignore", invalid="ignore"):
        dlog2_eff = np.where(np.isfinite(r_seg) & (r_seg > 0.0), np.log2(r_seg), np.nan)

    screen_flag = (
        np.isfinite(wt_loss_sig)
        & (~extreme_r_flag)
        & (wt_loss_sig >= screen_sig_thresh - boundary_tol)
    )
    high_imb_vaf_flag = (
        np.isfinite(wt_loss_sig)
        & np.isfinite(vaf)
        & (~extreme_r_flag)
        & (wt_loss_sig >= high_imbalance_sig_thresh - boundary_tol)
        & (vaf >= high_imbalance_vaf_thresh - boundary_tol)
    )
    seg_gain_flag = np.isfinite(dlog2_eff) & (dlog2_eff >= gain_dlog2_thresh - boundary_tol)

    stratum = np.full(len(out), "below_screen_threshold", dtype="object")
    unscored_m = (~np.isfinite(wt_loss_sig)) | extreme_r_flag
    stratum[unscored_m] = "unscored"
    stratum[(~unscored_m) & (~screen_flag) & seg_gain_flag] = "below_screen_gain_seg"
    stratum[screen_flag & (dlog2_eff <= del_dlog2_thresh + boundary_tol)] = "high_imbalance_loss_seg"
    stratum[
        screen_flag
        & (dlog2_eff > del_dlog2_thresh + boundary_tol)
        & (dlog2_eff < gain_dlog2_thresh - boundary_tol)
    ] = "high_imbalance_near_neutral_seg"
    stratum[screen_flag & (dlog2_eff >= gain_dlog2_thresh - boundary_tol)] = "high_imbalance_gain_seg"

    out["wt_loss_sig"] = wt_loss_sig
    out["zero_vaf_flag"] = zero_vaf_flag
    out["extreme_r_flag"] = extreme_r_flag
    out["allelic_imbalance_screen_flag"] = screen_flag
    out["high_imbalance_vaf_flag"] = high_imb_vaf_flag
    out["segment_gain_flag"] = seg_gain_flag
    out["imbalance_screen_stratum"] = stratum

    # Conditional diploid-referenced heuristic score (defined only when p_seg is valid in (0, 1])
    if has_purity_col and p_raw is not None:
        p_gt_one_in = np.isfinite(p_raw) & (p_raw > 1.0 + 1e-9)
        p_seg = np.where(np.isfinite(p_raw) & (p_raw > 0.0) & (~p_gt_one_in), p_raw, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            w_seg = 2.0 - 2.0 * wt_loss_sig / p_seg
            est_mut_cn = (2.0 * r_seg * vaf) / p_seg

        w_status = np.full(len(out), "valid", dtype="object")
        if p_status_in is not None:
            abstain_deep = (p_status_in == "abstain_exceeds_diploid_unit_limit") | p_gt_one_in
        else:
            abstain_deep = p_gt_one_in
        missing_step = (~abstain_deep) & (~np.isfinite(p_seg))
        invalid_sig = (~abstain_deep) & (~missing_step) & (~np.isfinite(wt_loss_sig))
        w_status[abstain_deep] = "abstain_exceeds_diploid_unit_limit"
        w_status[missing_step] = "abstain_missing_step"
        w_status[invalid_sig] = "abstain_invalid_input"

        out["w_seg"] = w_seg
        out["w_seg_status"] = w_status
        out["est_mutant_copies_diploid_ref"] = est_mut_cn
        out["exploratory_wseg_flag"] = np.where(
            np.isfinite(w_seg), (w_seg <= w_thresh + boundary_tol).astype(float), np.nan
        )

        # Optional unit-step general-ploidy adjustment with STRICT domain abstention
        if ploidy_col is not None and b_raw is not None:
            b_val = np.where(np.isfinite(b_raw) & (b_raw >= 1.0), b_raw, np.nan)
            denom = 1.0 - 0.5 * (b_val - 2.0) * p_seg
            with np.errstate(divide="ignore", invalid="ignore"):
                p_raw_inv = np.where(
                    np.isfinite(b_val) & np.isfinite(p_seg) & (np.abs(denom) > 1e-12),
                    p_seg / denom,
                    np.nan,
                )
            p_valid_mask = (
                np.isfinite(b_val)
                & np.isfinite(p_seg)
                & (denom > 0.05)
                & np.isfinite(p_raw_inv)
                & (p_raw_inv > 0.0)
                & (p_raw_inv <= 1.0 + 1e-9)
            )
            p_seg_ploidy = np.where(p_valid_mask, np.minimum(p_raw_inv, 1.0), np.nan)

            p_pl_status = np.full(len(out), "valid", dtype="object")
            w_pl_status = np.full(len(out), "valid", dtype="object")

            missing_in = (~np.isfinite(b_val)) | (~np.isfinite(p_seg))
            denom_bad = (~missing_in) & (denom <= 0.05)
            gt_one = (~missing_in) & (~denom_bad) & ((p_raw_inv > 1.0 + 1e-9) | (p_raw_inv <= 0.0))

            p_pl_status[missing_in] = "missing_input"
            p_pl_status[abstain_deep] = "abstain_exceeds_diploid_unit_limit"
            p_pl_status[denom_bad] = "denom_le_0.05"
            p_pl_status[gt_one] = "gt_1"

            w_pl_status[missing_in] = "abstain_missing_input"
            w_pl_status[abstain_deep] = "abstain_exceeds_diploid_unit_limit"
            w_pl_status[denom_bad] = "abstain_singular_denom_le_0.05"
            w_pl_status[gt_one] = "abstain_non_unit_step_gt_1"
            w_pl_status[(w_pl_status == "valid") & (~np.isfinite(wt_loss_sig))] = "abstain_invalid_input"

            # ABSTAIN (NaN) on w_seg_ploidy whenever p_seg_ploidy is outside the physical unit-step domain!
            w_seg_ploidy = np.where(p_valid_mask & np.isfinite(w_seg), w_seg + (b_val - 2.0), np.nan)

            out["p_seg_ploidy"] = p_seg_ploidy
            out["p_seg_ploidy_raw"] = p_raw_inv
            out["p_seg_ploidy_status"] = p_pl_status
            out["w_seg_ploidy"] = w_seg_ploidy
            out["w_seg_ploidy_status"] = w_pl_status
            out["exploratory_wseg_ploidy_flag"] = np.where(
                np.isfinite(w_seg_ploidy), (w_seg_ploidy <= w_thresh + boundary_tol).astype(float), np.nan
            )
    elif ploidy_col is not None:
        out["p_seg_ploidy"] = np.nan
        out["p_seg_ploidy_raw"] = np.nan
        out["p_seg_ploidy_status"] = "missing_input"
        out["w_seg_ploidy"] = np.nan
        out["w_seg_ploidy_status"] = "abstain_missing_input"
        out["exploratory_wseg_ploidy_flag"] = np.nan

    if external_purity_col is not None and p_ext_raw is not None:
        if external_purity_scale not in ("fraction", "percent"):
            raise ValueError("external_purity_scale must be 'fraction' or 'percent'.")
        if np.any(np.isinf(p_ext_raw)):
            raise ValueError(
                f"external_purity_col {external_purity_col!r} contains non-finite (+/-inf) values."
            )
        fin = np.isfinite(p_ext_raw)
        if external_purity_scale == "fraction":
            bad = fin & ((p_ext_raw <= 0.0) | (p_ext_raw > 1.0))
            if np.any(bad):
                raise ValueError(
                    f"external_purity_col {external_purity_col!r} contains values outside (0, 1] "
                    f"for scale='fraction' (e.g. {p_ext_raw[bad][:3].tolist()}). "
                    "Convert units explicitly or pass external_purity_scale='percent'."
                )
            p_ext = p_ext_raw
        else:
            bad = fin & ((p_ext_raw <= 0.0) | (p_ext_raw > 100.0))
            if np.any(bad):
                raise ValueError(
                    f"external_purity_col {external_purity_col!r} contains values outside (0, 100] "
                    f"for scale='percent' (e.g. {p_ext_raw[bad][:3].tolist()})."
                )
            if np.any(fin & (p_ext_raw <= 1.0)) and np.any(fin & (p_ext_raw > 1.0)):
                raise ValueError(
                    f"external_purity_col {external_purity_col!r} appears to mix fractions (<=1) "
                    "and percentages (>1). Normalize all rows to a single scale first."
                )
            p_ext = p_ext_raw / 100.0

        with np.errstate(divide="ignore", invalid="ignore"):
            w_ext = 2.0 - 2.0 * wt_loss_sig / p_ext
        out["w_ext_purity"] = w_ext
        out["exploratory_wext_flag"] = np.where(
            np.isfinite(w_ext), (w_ext <= w_thresh + boundary_tol).astype(float), np.nan
        )

    return out


def strip_germline_band(
    vafs: Sequence[float],
    is_strict_somatic: Optional[Sequence[bool]] = None,
    *,
    het_band: Tuple[float, float] = (0.42, 0.58),
    hom_min: float = 0.90,
) -> np.ndarray:
    """S1 heterozygous/homozygous germline VAF-band filter for tumor-only panel anchors."""
    v_arr = np.asarray(vafs, dtype=float)
    finite = np.isfinite(v_arr) & (v_arr > 0.0) & (v_arr <= 1.0)
    v_arr = v_arr[finite]
    if is_strict_somatic is None:
        s_arr = np.zeros(len(v_arr), dtype=bool)
    else:
        s_arr = np.asarray(is_strict_somatic, dtype=bool)[finite]

    lo_h, hi_h = het_band
    in_het = (v_arr >= lo_h) & (v_arr <= hi_h)
    in_hom = v_arr >= hom_min
    keep = (~in_het & ~in_hom) | (in_het & s_arr)
    return v_arr[keep]


def _derive_vaf_column(targets: pd.DataFrame) -> Tuple[pd.Series, pd.Series]:
    """Compute validated VAF in [0, 1] and `count_inconsistent_flag`."""
    n = len(targets)
    has_explicit_col = "vaf" in targets.columns
    if has_explicit_col:
        raw_obj = targets["vaf"]
        explicit_present = raw_obj.notna().to_numpy(bool)
        v_raw = pd.to_numeric(raw_obj, errors="coerce").to_numpy(float)
        v = np.where(np.isfinite(v_raw) & (v_raw >= 0.0) & (v_raw <= 1.0), v_raw, np.nan)
    else:
        explicit_present = np.zeros(n, dtype=bool)
        v = np.full(n, np.nan, dtype=float)

    lower_map = {c.lower().strip(): c for c in targets.columns}
    alt_c = next((lower_map[k] for k in ["t_alt_count", "alt_count", "na"] if k in lower_map), None)
    ref_c = next((lower_map[k] for k in ["t_ref_count", "ref_count", "nr"] if k in lower_map), None)
    dp_c = next((lower_map[k] for k in ["t_depth", "depth", "dp"] if k in lower_map), None)

    if alt_c is None and not has_explicit_col:
        raise ValueError(
            "targets table must contain 'vaf' or read count columns (t_alt_count + t_depth/t_ref_count)."
        )

    inconsistent = np.zeros(n, dtype=bool)
    if alt_c is not None:
        alt = pd.to_numeric(targets[alt_c], errors="coerce").to_numpy(float)
        dp = pd.to_numeric(targets[dp_c], errors="coerce").to_numpy(float) if dp_c else np.full(n, np.nan)
        ref = pd.to_numeric(targets[ref_c], errors="coerce").to_numpy(float) if ref_c else np.full(n, np.nan)

        neg_cnt = (np.isfinite(alt) & (alt < 0)) | (np.isfinite(ref) & (ref < 0)) | (np.isfinite(dp) & (dp < 0))
        alt_gt_dp = np.isfinite(alt) & np.isfinite(dp) & (dp > 0) & (alt > dp)
        sum_gt_dp = np.isfinite(alt) & np.isfinite(ref) & np.isfinite(dp) & (dp > 0) & ((alt + ref) > dp + 1e-6)
        inconsistent = neg_cnt | alt_gt_dp | sum_gt_dp

        dp_from_sum = np.where(np.isfinite(alt) & np.isfinite(ref) & (alt >= 0.0) & (ref >= 0.0), alt + ref, np.nan)
        dp_eff = np.where(np.isfinite(dp) & (dp > 0.0), dp, dp_from_sum)
        valid_counts = np.isfinite(alt) & np.isfinite(dp_eff) & (dp_eff > 0.0) & (alt >= 0.0) & (alt <= dp_eff)
        v_from_counts = np.where(valid_counts, alt / dp_eff, np.nan)
        v = np.where(explicit_present, v, v_from_counts)

    return pd.Series(v, index=targets.index, dtype=float), pd.Series(inconsistent, index=targets.index, dtype=bool)


def score_dataframe(
    targets_df: pd.DataFrame,
    seg_df: pd.DataFrame,
    *,
    w_thresh: float = 0.50,
    screen_sig_thresh: float = 0.60,
    ploidy_col: Optional[str] = None,
    external_purity_col: Optional[str] = None,
    external_purity_scale: Literal["fraction", "percent"] = "fraction",
    overlap_policy: Literal["narrowest", "nan", "error"] = "narrowest",
    loss_step_bounds: Tuple[float, float] = (-1.00, -0.15),
    loss_step_quantile: float = 0.50,
    min_loss_seg_bp: float = 5e6,
    abstain_if_p_seg_gt_one: bool = True,
    cap_p_seg_at_one: bool = False,
    allow_zero_vaf: bool = False,
    allow_overwrite: bool = False,
) -> pd.DataFrame:
    """In-memory convenience wrapper combining VAF derivation, `.seg` features, and imbalance scoring."""
    targets = targets_df.rename(columns=_resolve_columns(targets_df.columns, _TARGET_ALIASES)).copy()
    vaf_s, inc_s = _derive_vaf_column(targets)
    targets["vaf"] = vaf_s
    targets["count_inconsistent_flag"] = inc_s
    feat_df = extract_seg_features(
        seg_df,
        targets,
        loss_step_bounds=loss_step_bounds,
        loss_step_quantile=loss_step_quantile,
        min_loss_seg_bp=min_loss_seg_bp,
        abstain_if_p_seg_gt_one=abstain_if_p_seg_gt_one,
        cap_p_seg_at_one=cap_p_seg_at_one,
        overlap_policy=overlap_policy,
        allow_overwrite=allow_overwrite,
    )
    return compute_wt_loss_metrics(
        feat_df,
        ploidy_col=ploidy_col,
        external_purity_col=external_purity_col,
        external_purity_scale=external_purity_scale,
        w_thresh=w_thresh,
        screen_sig_thresh=screen_sig_thresh,
        allow_zero_vaf=allow_zero_vaf,
        allow_overwrite=allow_overwrite,
    )


def infer_loh_from_files(
    seg_path: str,
    targets_path: str,
    output_path: Optional[str] = None,
    *,
    seg_sep: str = "\t",
    targets_sep: str = "\t",
    w_thresh: float = 0.50,
    screen_sig_thresh: float = 0.60,
    ploidy_col: Optional[str] = None,
    external_purity_col: Optional[str] = None,
    external_purity_scale: Literal["fraction", "percent"] = "fraction",
    overlap_policy: Literal["narrowest", "nan", "error"] = "narrowest",
    loss_step_bounds: Tuple[float, float] = (-1.00, -0.15),
    loss_step_quantile: float = 0.50,
    min_loss_seg_bp: float = 5e6,
    abstain_if_p_seg_gt_one: bool = True,
    cap_p_seg_at_one: bool = False,
    allow_zero_vaf: bool = False,
    allow_overwrite: bool = False,
    chunksize: int = 500_000,
) -> pd.DataFrame:
    """Stream CBS/cBioPortal/GENIE/GDC `.seg` files and compute allelic-imbalance screening scores."""
    tgt_hdr = list(pd.read_csv(targets_path, sep=targets_sep, comment="#", nrows=0).columns)
    tgt_rename = _resolve_columns(tgt_hdr, _TARGET_ALIASES)
    tgt_inv = {v: k for k, v in tgt_rename.items()}
    tgt_dtypes = {}
    for canon in ("sample_id", "chrom"):
        raw_c = tgt_inv.get(canon, canon if canon in tgt_hdr else None)
        if raw_c is not None:
            tgt_dtypes[raw_c] = str

    targets = pd.read_csv(
        targets_path, sep=targets_sep, comment="#", dtype=tgt_dtypes, low_memory=False
    )
    targets = targets.rename(columns=tgt_rename)
    vaf_s, inc_s = _derive_vaf_column(targets)
    targets["vaf"] = vaf_s
    targets["count_inconsistent_flag"] = inc_s

    hdr_cols = list(pd.read_csv(seg_path, sep=seg_sep, comment="#", nrows=0).columns)
    seg_rename = _resolve_columns(hdr_cols, _SEG_ALIASES)
    inv_map = {v: k for k, v in seg_rename.items()}
    raw_id_col = inv_map.get("ID", "ID" if "ID" in hdr_cols else None)
    raw_chr_col = inv_map.get("chrom", "chrom" if "chrom" in hdr_cols else None)
    if raw_id_col is None or raw_chr_col is None:
        raise ValueError(f"Could not locate ID/chrom columns in seg header: {hdr_cols}")

    norm_tids = _normalize_id_series(targets["sample_id"])
    sample_ids = set(x for x in norm_tids.dropna().unique() if x is not None)
    seg_chunks = []
    for chunk in pd.read_csv(
        seg_path,
        sep=seg_sep,
        comment="#",
        dtype={raw_id_col: str, raw_chr_col: str},
        chunksize=chunksize,
    ):
        c_ids = _normalize_id_series(chunk[raw_id_col])
        hit = chunk[c_ids.isin(sample_ids)]
        if len(hit) > 0:
            seg_chunks.append(hit.rename(columns=seg_rename))

    if seg_chunks:
        seg_df = pd.concat(seg_chunks, ignore_index=True)
    else:
        seg_df = pd.DataFrame(columns=["ID", "chrom", "loc.start", "loc.end", "seg.mean"])

    feat_df = extract_seg_features(
        seg_df,
        targets,
        loss_step_bounds=loss_step_bounds,
        loss_step_quantile=loss_step_quantile,
        min_loss_seg_bp=min_loss_seg_bp,
        abstain_if_p_seg_gt_one=abstain_if_p_seg_gt_one,
        cap_p_seg_at_one=cap_p_seg_at_one,
        overlap_policy=overlap_policy,
        allow_overwrite=allow_overwrite,
    )
    scored = compute_wt_loss_metrics(
        feat_df,
        w_thresh=w_thresh,
        screen_sig_thresh=screen_sig_thresh,
        ploidy_col=ploidy_col,
        external_purity_col=external_purity_col,
        external_purity_scale=external_purity_scale,
        allow_zero_vaf=allow_zero_vaf,
        allow_overwrite=allow_overwrite,
    )
    if output_path is not None:
        sep_out = "," if output_path.lower().endswith(".csv") else "\t"
        scored.to_csv(output_path, sep=sep_out, index=False)
    return scored
