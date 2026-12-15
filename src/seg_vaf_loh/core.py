"""
Core summary-data estimators for exploratory locus-level LOH ranking from
continuous copy-number segment (.seg) and somatic mutation VAF tables
(requiring no raw BAM or explicit germline BAF columns as direct inputs).

Mathematical basis and identifiability boundaries
-------------------------------------------------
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

Subtracting R_seg * (1 - VAF) from 1 eliminates C and M identically:

    wt_loss_sig = 1 - R_seg * (1 - VAF) = alpha * (B - W) = p * (B - W) / D(B)

For the conditional secondary heuristic `w_seg`, using >=5 Mb downward segments
(-0.75 <= dlog2 <= -0.15) to compute the deletion-step scaling factor:
    p_seg = 2 * (1 - 2^dlog2_loss) = 2 * alpha * d = 2 * p * (B - L) / D(B)
    w_seg = 2 - 2 * wt_loss_sig / p_seg = 2 - (B - W) / d

STRUCTURAL PLOIDY BIAS AND JOINT (B, L) UNIDENTIFIABILITY:
1. For a unit downward step (d = 1, i.e., L = B - 1):
       w_seg - W = 2 - B
   A triploid baseline (B = 3) underestimates W by 1 copy and a tetraploid
   baseline (B = 4) underestimates W by 2 copies even at infinite depth.
   When B is supplied externally (`ploidy_col`) and d = 1:
       w_seg_ploidy = w_seg + (B - 2)
       p_seg_ploidy = p_seg / (1 - 0.5 * (B - 2) * p_seg)  [physical p <= 1 requires p_seg <= 2/B]
2. Joint (B, L) non-identifiability (even at known B = 4):
   State A (B=4, p=1/2, L=3, C=4, M=2, W=2) and State B (B=4, p=1/5, L=2,
   C=4, M=4, W=0) produce identical autosomal segments (R=1, R_step=5/6) and
   identical somatic VAF (1/3) while having different wild-type copy counts
   (W=2 vs. W=0). In real tetraploid tumors, actual two-copy L = 2 steps
   cause unit-step `w_seg_ploidy` to lose sensitivity.

Consequently, `wt_loss_sig` is the primary portable ranking score for
caller-defined minor-allele loss, and `w_seg` / `w_seg_ploidy` are conditional
exploratory heuristics — NOT clinical callers, absolute copy-number
measurements, or calibrated cohort LOH prevalence estimators.
"""

from __future__ import annotations

from typing import Literal, Optional, Sequence, Tuple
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
    "p_seg_defined",
    "n_loss_segs",
    "overlapping_seg_flag",
    "non_autosomal_flag",
})

_GENERATED_METRIC_COLS = frozenset({
    "wt_loss_sig",
    "extreme_r_flag",
    "w_seg",
    "est_mutant_copies_diploid_ref",
    "exploratory_wseg_flag",
    "p_seg_ploidy",
    "p_seg_ploidy_raw",
    "p_seg_ploidy_status",
    "w_seg_ploidy",
    "exploratory_wseg_ploidy_flag",
    "w_ext_purity",
    "exploratory_wext_flag",
})


def _normalize_id_series(series: pd.Series) -> pd.Series:
    """Preserve exact string IDs (including leading zeros) and map blank/missing IDs to None."""
    out = []
    for v in series:
        if pd.isna(v):
            out.append(None)
        else:
            s = str(v).strip()
            out.append(s if s != "" else None)
    return pd.Series(out, index=series.index, dtype="object")


def _normalize_chrom(series: pd.Series) -> pd.Series:
    """Normalize chromosome strings: strip whitespace, 'chr' prefix, and trailing '.0' from floats."""
    out = []
    for v in series:
        if pd.isna(v):
            out.append(None)
            continue
        s = str(v).strip()
        if s == "":
            out.append(None)
            continue
        if s.lower().startswith("chr"):
            s = s[3:]
        # Strip integral float suffix (e.g. "1.0" -> "1")
        if s.endswith(".0"):
            prefix = s[:-2]
            if prefix.isdigit():
                s = prefix
        out.append(s.upper() if s.upper() in ("X", "Y", "M", "MT") else s)
    return pd.Series(out, index=series.index, dtype="object")


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values, kind="mergesort")
    v_s = values[order]
    w_s = weights[order]
    total = np.sum(w_s)
    if total <= 0:
        return float("nan")
    cum = np.cumsum(w_s) / total
    idx = int(np.searchsorted(cum, 0.5, side="left"))
    idx = min(idx, len(v_s) - 1)
    return float(v_s[idx])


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
    loss_step_bounds: Tuple[float, float] = (-0.75, -0.15),
    min_loss_seg_bp: float = 5e6,
    purity_clip: Optional[Tuple[float, float]] = None,
    overlap_policy: Literal["narrowest", "nan", "error"] = "narrowest",
    allow_overwrite: bool = False,
) -> pd.DataFrame:
    """Extract recentered locus copy ratio `R_seg` and `.seg` loss-step heuristic `p_seg`.

    Guardrails
    ----------
    - Blank, whitespace-only, or missing `sample_id` / `ID` values never join across rows.
    - Integral floating-point chromosome labels (e.g. `1.0`) normalize cleanly to `"1"`.
    - Non-autosomal target loci (e.g. `X`, `Y`) are flagged in `non_autosomal_flag`
      and receive `NaN` for `seg_dlog2` / `R_seg` because the autosomal diploid-normal
      mixture model assumes two normal copies.
    - Existing user columns colliding with generated `.seg` output names raise `ValueError`
      unless `allow_overwrite=True`.
    """
    if overlap_policy not in ("narrowest", "nan", "error"):
        raise ValueError(f"Unsupported overlap_policy: {overlap_policy!r}")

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

    for sid, grp in seg.groupby("_norm_id", sort=False):
        auto = grp[grp["_norm_chrom"].isin(AUTOSOMES)]
        if len(auto) == 0:
            continue
        lengths = np.maximum(auto["_end"].to_numpy(float) - auto["_start"].to_numpy(float), 1.0)
        means = auto["_mean"].to_numpy(float)
        med_auto = _weighted_median(means, lengths)
        dseg = means - med_auto
        loss_mask = (dseg <= hi_b) & (dseg >= lo_b) & (lengths >= min_loss_seg_bp)
        n_loss = int(np.sum(loss_mask))
        if n_loss > 0:
            dseg_loss = _weighted_median(dseg[loss_mask], lengths[loss_mask])
            p_seg = float(2.0 * (1.0 - (2.0 ** dseg_loss)))
            if purity_clip is not None:
                p_seg = float(np.clip(p_seg, purity_clip[0], purity_clip[1]))
        else:
            p_seg = float("nan")
        sample_stats[sid] = (med_auto, p_seg, n_loss)

        by_chr = {}
        for ch, cg in grp.groupby("_norm_chrom", sort=False):
            by_chr[ch] = (
                cg["_start"].to_numpy(float),
                cg["_end"].to_numpy(float),
                cg["_mean"].to_numpy(float),
            )
        seg_by_sample[sid] = by_chr

    auto_meds = np.full(len(out), np.nan, dtype=float)
    p_segs = np.full(len(out), np.nan, dtype=float)
    n_losses = np.zeros(len(out), dtype=int)
    dlog2s = np.full(len(out), np.nan, dtype=float)
    overlap_flags = np.zeros(len(out), dtype=bool)
    non_auto_flags = np.zeros(len(out), dtype=bool)

    for idx, (sid, ch, pos) in enumerate(
        zip(out["_norm_id"], out["_norm_chrom"], out["_norm_pos"])
    ):
        if ch is not None and ch not in AUTOSOMES:
            non_auto_flags[idx] = True
            continue
        if sid is None:
            continue
        st = sample_stats.get(sid)
        if st is None:
            continue
        med_auto, p_seg, n_loss = st
        auto_meds[idx] = med_auto
        p_segs[idx] = p_seg
        n_losses[idx] = n_loss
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
    out["p_seg_defined"] = np.isfinite(p_segs)
    out["n_loss_segs"] = n_losses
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
    boundary_tol: float = 1e-12,
    extreme_r_threshold: float = 10.0,
    allow_overwrite: bool = False,
) -> pd.DataFrame:
    """Compute primary ranking score `wt_loss_sig` and conditional heuristics `w_seg` / `w_seg_ploidy`.

    Notes
    -----
    - Validates requested `vaf_col`, `r_col`, `ploidy_col`, and `external_purity_col` upfront.
    - Rejects collisions between existing input columns (including explicitly named source
      columns such as `ploidy_col="w_seg"` or `external_purity_col="wt_loss_sig"`) and
      generated metric outputs unless `allow_overwrite=True`.
    - Snapshots all caller-supplied input arrays before writing any generated column, so
      even with `allow_overwrite=True` inputs are never silently clobbered before use.
    - Rejects non-finite (`+inf`/`-inf`), mixed-unit, or out-of-range values in `external_purity_col`.
    - When `ploidy_col` is supplied, outputs both masked physical purity `p_seg_ploidy`,
      unmasked analytical inverse `p_seg_ploidy_raw`, and `p_seg_ploidy_status`.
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

    # Determine exact metric columns to be generated and reject collisions upfront
    has_purity_col = purity_col in out.columns
    cols_to_write = {"wt_loss_sig", "extreme_r_flag"}
    if has_purity_col:
        cols_to_write.update({"w_seg", "est_mutant_copies_diploid_ref", "exploratory_wseg_flag"})
    if ploidy_col is not None:
        cols_to_write.update({
            "p_seg_ploidy", "p_seg_ploidy_raw", "p_seg_ploidy_status",
            "w_seg_ploidy", "exploratory_wseg_ploidy_flag",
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

    # Snapshot ALL caller-specified input columns BEFORE writing any generated outputs
    vaf_raw = pd.to_numeric(out[vaf_col], errors="coerce").to_numpy(float)
    r_raw = pd.to_numeric(out[r_col], errors="coerce").to_numpy(float)
    p_raw = pd.to_numeric(out[purity_col], errors="coerce").to_numpy(float) if has_purity_col else None
    b_raw = pd.to_numeric(out[ploidy_col], errors="coerce").to_numpy(float) if ploidy_col is not None else None
    p_ext_raw = (
        pd.to_numeric(out[external_purity_col], errors="coerce").to_numpy(float)
        if external_purity_col is not None
        else None
    )

    valid_vaf = np.isfinite(vaf_raw) & (vaf_raw >= 0.0) & (vaf_raw <= 1.0)
    vaf = np.where(valid_vaf, vaf_raw, np.nan)
    r_seg = np.where(np.isfinite(r_raw) & (r_raw > 0.0), r_raw, np.nan)

    # Primary portable ranking score (does not require a deletion step)
    wt_loss_sig = 1.0 - r_seg * (1.0 - vaf)
    out["wt_loss_sig"] = wt_loss_sig
    out["extreme_r_flag"] = np.where(
        np.isfinite(r_seg), (r_seg > extreme_r_threshold), False
    )

    # Conditional diploid-referenced heuristic score (defined only when p_seg exists)
    if has_purity_col and p_raw is not None:
        p_seg = np.where(np.isfinite(p_raw) & (p_raw > 0.0), p_raw, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            w_seg = 2.0 - 2.0 * wt_loss_sig / p_seg
            est_mut_cn = (2.0 * r_seg * vaf) / p_seg
        out["w_seg"] = w_seg
        out["est_mutant_copies_diploid_ref"] = est_mut_cn
        out["exploratory_wseg_flag"] = np.where(
            np.isfinite(w_seg), (w_seg <= w_thresh + boundary_tol).astype(float), np.nan
        )

        # Optional unit-step general-ploidy adjustment when autosomal baseline B is supplied
        if ploidy_col is not None and b_raw is not None:
            b_val = np.where(np.isfinite(b_raw) & (b_raw >= 1.0), b_raw, np.nan)
            w_seg_ploidy = w_seg + (b_val - 2.0)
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

            status = np.full(len(out), "valid", dtype="object")
            missing_in = ~np.isfinite(b_val) | ~np.isfinite(p_seg)
            denom_bad = (~missing_in) & (denom <= 0.05)
            gt_one = (~missing_in) & (~denom_bad) & ((p_raw_inv > 1.0 + 1e-9) | (p_raw_inv <= 0.0))
            status[missing_in] = "missing_input"
            status[denom_bad] = "denom_le_0.05"
            status[gt_one] = "gt_1"

            out["p_seg_ploidy"] = p_seg_ploidy
            out["p_seg_ploidy_raw"] = p_raw_inv
            out["p_seg_ploidy_status"] = status
            out["w_seg_ploidy"] = w_seg_ploidy
            out["exploratory_wseg_ploidy_flag"] = np.where(
                np.isfinite(w_seg_ploidy), (w_seg_ploidy <= w_thresh + boundary_tol).astype(float), np.nan
            )
    elif ploidy_col is not None:
        # purity_col absent, but ploidy_col was explicitly requested -> emit NaN columns cleanly
        out["p_seg_ploidy"] = np.nan
        out["p_seg_ploidy_raw"] = np.nan
        out["p_seg_ploidy_status"] = "missing_input"
        out["w_seg_ploidy"] = np.nan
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
    """Compute validated VAF in [0, 1] and `count_inconsistent_flag`.

    Precedence rule:
    - If an explicit `vaf` column value is present (non-null) on a row:
      valid finite values in [0, 1] are used; out-of-range or non-finite explicit
      values stay NaN rather than silently falling back to read counts.
    - Only rows where explicit `vaf` is missing/absent derive VAF from read counts,
      falling back row-wise from positive `t_depth` to `t_alt_count + t_ref_count`.
    """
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
        # Only populate from counts where explicit VAF was absent/null
        v = np.where(explicit_present, v, v_from_counts)

    return pd.Series(v, index=targets.index, dtype=float), pd.Series(inconsistent, index=targets.index, dtype=bool)


def score_dataframe(
    targets_df: pd.DataFrame,
    seg_df: pd.DataFrame,
    *,
    w_thresh: float = 0.50,
    ploidy_col: Optional[str] = None,
    external_purity_col: Optional[str] = None,
    external_purity_scale: Literal["fraction", "percent"] = "fraction",
    overlap_policy: Literal["narrowest", "nan", "error"] = "narrowest",
    loss_step_bounds: Tuple[float, float] = (-0.75, -0.15),
    min_loss_seg_bp: float = 5e6,
    allow_overwrite: bool = False,
) -> pd.DataFrame:
    """In-memory convenience wrapper combining VAF derivation, `.seg` features, and LOH scoring."""
    targets = targets_df.rename(columns=_resolve_columns(targets_df.columns, _TARGET_ALIASES)).copy()
    vaf_s, inc_s = _derive_vaf_column(targets)
    targets["vaf"] = vaf_s
    targets["count_inconsistent_flag"] = inc_s
    feat_df = extract_seg_features(
        seg_df,
        targets,
        loss_step_bounds=loss_step_bounds,
        min_loss_seg_bp=min_loss_seg_bp,
        overlap_policy=overlap_policy,
        allow_overwrite=allow_overwrite,
    )
    return compute_wt_loss_metrics(
        feat_df,
        ploidy_col=ploidy_col,
        external_purity_col=external_purity_col,
        external_purity_scale=external_purity_scale,
        w_thresh=w_thresh,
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
    ploidy_col: Optional[str] = None,
    external_purity_col: Optional[str] = None,
    external_purity_scale: Literal["fraction", "percent"] = "fraction",
    overlap_policy: Literal["narrowest", "nan", "error"] = "narrowest",
    allow_overwrite: bool = False,
    chunksize: int = 500_000,
) -> pd.DataFrame:
    """Stream CBS/cBioPortal/GENIE/GDC `.seg` files and score target somatic variants."""
    # Peek at targets header first so sample_id & chrom stay exact strings (preserving leading zeros!)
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

    # Peek at .seg header so native GDC / cBioPortal / GENIE aliases resolve BEFORE chunking!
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
        seg_df, targets, overlap_policy=overlap_policy, allow_overwrite=allow_overwrite
    )
    scored = compute_wt_loss_metrics(
        feat_df,
        w_thresh=w_thresh,
        ploidy_col=ploidy_col,
        external_purity_col=external_purity_col,
        external_purity_scale=external_purity_scale,
        allow_overwrite=allow_overwrite,
    )
    if output_path is not None:
        sep_out = "," if output_path.lower().endswith(".csv") else "\t"
        scored.to_csv(output_path, sep=sep_out, index=False)
    return scored
