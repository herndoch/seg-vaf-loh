"""
Core summary-data estimators for exploratory locus-level LOH ranking from
continuous copy-number segment (.seg) and somatic mutation VAF tables
(requiring no raw BAM or explicit BAF columns).

Mathematical basis and ploidy limitations
-----------------------------------------
Let:
  - p     = tumor cellular purity
  - C     = M + W = local tumor total copy number (mutant M, wild-type W)
  - B     = effective autosomal median tumor copy number (baseline; B = 2 in diploid)
  - L     = copy number of the selected deletion step
  - D(x)  = 2 * (1 - p) + p * x = mixed tumor-normal copy dosage

Under this idealized clonal mixture model, the autosomal-median-recentered
segment copy ratio and somatic VAF satisfy:

    R_seg = D(C) / D(B),      VAF = (p * M) / D(C)

Multiplying R_seg by (1 - VAF) cancels C and M identically:

    wt_loss_sig = 1 - R_seg * (1 - VAF) = p * (B - W) / D(B)

In a strictly diploid baseline (B = 2, D(B) = 2), this reduces to:
    wt_loss_sig = p * (1 - W / 2)

For the conditional secondary score `w_seg`, using >=5 Mb downward segments
(-0.75 <= dlog2 <= -0.15) to compute the deletion-step heuristic:
    p_seg = 2 * (1 - 2^dlog2_loss) = 2 * p * (B - L) / D(B)
    w_seg = 2 - 2 * wt_loss_sig / p_seg = 2 - (B - W) / (B - L)

CRITICAL PLOIDY BIAS (Whole-Genome Doubling / Aneuploidy):
For a single-copy downward step (L = B - 1):
    w_seg - W = 2 - B
Thus a triploid baseline (B = 3) underestimates W by exactly 1 copy and a
tetraploid baseline (B = 4) underestimates W by exactly 2 copies even at
infinite depth. Consequently, `wt_loss_sig` should be treated as the primary
portable ranking score, and `w_seg` as a conditional, diploid-referenced
heuristic ranking score — NOT an absolute wild-type copy-number measurement
or a calibrated cohort LOH prevalence estimator.
"""

from __future__ import annotations

from typing import Literal, Optional, Sequence, Tuple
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


def _normalize_chrom(series: pd.Series) -> pd.Series:
    return (
        series.astype(str)
        .str.strip()
        .str.replace(r"^chr", "", case=False, regex=True)
    )


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    v_s = values[order]
    w_s = weights[order]
    total = np.sum(w_s)
    if total <= 0:
        return float("nan")
    cum = np.cumsum(w_s) / total
    idx = int(np.searchsorted(cum, 0.5))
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
) -> pd.DataFrame:
    """Extract recentered locus copy ratio `R_seg` and `.seg` loss-step heuristic `p_seg`.

    Notes
    -----
    - Under default `loss_step_bounds = (-0.75, -0.15)`, `p_seg = 2 * (1 - 2^dlog2_loss)`
      has an intrinsic mathematical range of `[0.1975, 0.8108]`. `purity_clip` is
      therefore `None` by default (optional if widening `loss_step_bounds`).
    - Overlapping segments covering `target_pos_col` are handled deterministically
      regardless of input row order via `overlap_policy` (`"narrowest"`, `"nan"`,
      or `"error"`), and flagged in `overlapping_seg_flag`.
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

    out = tgt_in.copy()
    out["_norm_id"] = out[target_id_col].astype(str).str.strip()
    out["_norm_chrom"] = _normalize_chrom(out[target_chrom_col])
    out["_norm_pos"] = pd.to_numeric(out[target_pos_col], errors="coerce")

    target_ids = set(out["_norm_id"].dropna().unique())
    seg = seg_in[seg_in[seg_id_col].astype(str).str.strip().isin(target_ids)].copy()
    seg["_norm_id"] = seg[seg_id_col].astype(str).str.strip()
    seg["_norm_chrom"] = _normalize_chrom(seg[seg_chrom_col])
    seg["_start"] = pd.to_numeric(seg[seg_start_col], errors="coerce")
    seg["_end"] = pd.to_numeric(seg[seg_end_col], errors="coerce")
    seg["_mean"] = pd.to_numeric(seg[seg_mean_col], errors="coerce")
    seg = seg.dropna(subset=["_start", "_end", "_mean"])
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

    for idx, (sid, ch, pos) in enumerate(
        zip(out["_norm_id"], out["_norm_chrom"], out["_norm_pos"])
    ):
        st = sample_stats.get(sid)
        if st is None:
            continue
        med_auto, p_seg, n_loss = st
        auto_meds[idx] = med_auto
        p_segs[idx] = p_seg
        n_losses[idx] = n_loss
        if not np.isfinite(pos):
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
                # Deterministic, order-independent tie-break: narrowest covering span, then median seg.mean
                spans = ends[hits] - starts[hits]
                min_span = np.min(spans)
                best = hits[spans == min_span]
                chosen_mean = float(np.median(means[best]))
                dlog2s[idx] = chosen_mean - med_auto

    out["seg_auto_med"] = auto_meds
    out["seg_dlog2"] = dlog2s
    out["R_seg"] = np.power(2.0, dlog2s)
    out["p_seg"] = p_segs
    out["p_seg_defined"] = np.isfinite(p_segs)
    out["n_loss_segs"] = n_losses
    out["overlapping_seg_flag"] = overlap_flags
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
) -> pd.DataFrame:
    """Compute primary ranking score `wt_loss_sig` and conditional heuristic `w_seg`.

    Parameters
    ----------
    vaf_col : str, default "vaf"
        Somatic variant allele fraction in `[0.0, 1.0]`. Values outside `[0.0, 1.0]`
        or non-finite are strictly coerced to `NaN`.
    external_purity_col : str, optional
        Optional external purity column. Must strictly match `external_purity_scale`
        (`"fraction"` in `(0, 1]` or `"percent"` in `(0, 100]`); mixed or out-of-range
        values raise `ValueError` rather than being silently rescaled.
    w_thresh : float, default 0.50
        Exploratory threshold for `exploratory_wseg_flag` (`w_seg <= w_thresh + boundary_tol`).
        NOTE: `w_seg <= 0.50` is NOT a calibrated prevalence estimator and exhibits
        elevated false positives in whole-genome-doubled / high-ploidy tumors.
    """
    out = df.copy()
    vaf_raw = pd.to_numeric(out[vaf_col], errors="coerce").to_numpy(float)
    valid_vaf = np.isfinite(vaf_raw) & (vaf_raw >= 0.0) & (vaf_raw <= 1.0)
    vaf = np.where(valid_vaf, vaf_raw, np.nan)

    r_raw = pd.to_numeric(out[r_col], errors="coerce").to_numpy(float)
    r_seg = np.where(np.isfinite(r_raw) & (r_raw > 0.0), r_raw, np.nan)

    # Primary portable ranking score (does not require a deletion step)
    wt_loss_sig = 1.0 - r_seg * (1.0 - vaf)
    out["wt_loss_sig"] = wt_loss_sig

    # Conditional diploid-referenced heuristic score (defined only when p_seg exists)
    if purity_col in out.columns:
        p_raw = pd.to_numeric(out[purity_col], errors="coerce").to_numpy(float)
        p_seg = np.where(np.isfinite(p_raw) & (p_raw > 0.0), p_raw, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            w_seg = 2.0 - 2.0 * wt_loss_sig / p_seg
            est_mut_cn = (2.0 * r_seg * vaf) / p_seg
        out["w_seg"] = w_seg
        out["est_mutant_copies_diploid_ref"] = est_mut_cn
        out["exploratory_wseg_flag"] = np.where(
            np.isfinite(w_seg), (w_seg <= w_thresh + boundary_tol).astype(float), np.nan
        )

        # Optional general-ploidy correction when autosomal baseline ploidy B is supplied
        # Exact identity for single-copy downward step L = B - 1:
        #   w_seg_ploidy = w_seg + (B - 2)
        #   p_seg_ploidy = p_seg / (1 - 0.5 * (B - 2) * p_seg)
        if ploidy_col is not None:
            if ploidy_col not in out.columns:
                raise ValueError(f"ploidy_col {ploidy_col!r} not found in dataframe.")
            b_raw = pd.to_numeric(out[ploidy_col], errors="coerce").to_numpy(float)
            b_val = np.where(np.isfinite(b_raw) & (b_raw >= 1.0), b_raw, np.nan)
            w_seg_ploidy = w_seg + (b_val - 2.0)
            denom = 1.0 - 0.5 * (b_val - 2.0) * p_seg
            with np.errstate(divide="ignore", invalid="ignore"):
                p_seg_ploidy = np.where(denom > 0.05, p_seg / denom, np.nan)
            p_seg_ploidy = np.where(
                np.isfinite(p_seg_ploidy) & (p_seg_ploidy > 0.0) & (p_seg_ploidy <= 1.0 + 1e-9),
                np.minimum(p_seg_ploidy, 1.0),
                np.nan,
            )
            out["p_seg_ploidy"] = p_seg_ploidy
            out["w_seg_ploidy"] = w_seg_ploidy
            out["exploratory_wseg_ploidy_flag"] = np.where(
                np.isfinite(w_seg_ploidy), (w_seg_ploidy <= w_thresh + boundary_tol).astype(float), np.nan
            )

    if external_purity_col is not None:
        if external_purity_col not in out.columns:
            raise ValueError(f"external_purity_col {external_purity_col!r} not found in dataframe.")
        if external_purity_scale not in ("fraction", "percent"):
            raise ValueError("external_purity_scale must be 'fraction' or 'percent'.")
        p_ext_raw = pd.to_numeric(out[external_purity_col], errors="coerce").to_numpy(float)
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
            # Guard against accidental mixed fractions (e.g. 0.45 alongside 45)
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


def _derive_vaf_column(targets: pd.DataFrame) -> pd.Series:
    """Compute validated VAF in [0, 1] with row-wise fallback from t_depth to alt + ref."""
    if "vaf" in targets.columns:
        v = pd.to_numeric(targets["vaf"], errors="coerce").to_numpy(float)
        v = np.where(np.isfinite(v) & (v >= 0.0) & (v <= 1.0), v, np.nan)
    else:
        v = np.full(len(targets), np.nan, dtype=float)

    lower_map = {c.lower().strip(): c for c in targets.columns}
    alt_c = next((lower_map[k] for k in ["t_alt_count", "alt_count", "na"] if k in lower_map), None)
    ref_c = next((lower_map[k] for k in ["t_ref_count", "ref_count", "nr"] if k in lower_map), None)
    dp_c = next((lower_map[k] for k in ["t_depth", "depth", "dp"] if k in lower_map), None)

    if alt_c is None and "vaf" not in targets.columns:
        raise ValueError(
            "targets table must contain 'vaf' or read count columns (t_alt_count + t_depth/t_ref_count)."
        )

    if alt_c is not None:
        alt = pd.to_numeric(targets[alt_c], errors="coerce").to_numpy(float)
        dp = pd.to_numeric(targets[dp_c], errors="coerce").to_numpy(float) if dp_c else np.full(len(targets), np.nan)
        ref = pd.to_numeric(targets[ref_c], errors="coerce").to_numpy(float) if ref_c else np.full(len(targets), np.nan)

        # Row-wise fallback: use finite positive t_depth; if missing/non-positive, fall back to alt + ref
        dp_from_sum = np.where(np.isfinite(alt) & np.isfinite(ref) & (alt >= 0.0) & (ref >= 0.0), alt + ref, np.nan)
        dp_eff = np.where(np.isfinite(dp) & (dp > 0.0), dp, dp_from_sum)
        valid_counts = np.isfinite(alt) & np.isfinite(dp_eff) & (dp_eff > 0.0) & (alt >= 0.0) & (alt <= dp_eff)
        v_from_counts = np.where(valid_counts, alt / dp_eff, np.nan)
        v = np.where(np.isfinite(v), v, v_from_counts)

    return pd.Series(v, index=targets.index, dtype=float)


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
) -> pd.DataFrame:
    """In-memory convenience wrapper combining VAF derivation, `.seg` features, and LOH scoring."""
    targets = targets_df.rename(columns=_resolve_columns(targets_df.columns, _TARGET_ALIASES)).copy()
    targets["vaf"] = _derive_vaf_column(targets)
    feat_df = extract_seg_features(
        seg_df,
        targets,
        loss_step_bounds=loss_step_bounds,
        min_loss_seg_bp=min_loss_seg_bp,
        overlap_policy=overlap_policy,
    )
    return compute_wt_loss_metrics(
        feat_df,
        ploidy_col=ploidy_col,
        external_purity_col=external_purity_col,
        external_purity_scale=external_purity_scale,
        w_thresh=w_thresh,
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
    chunksize: int = 500_000,
) -> pd.DataFrame:
    """Stream CBS/cBioPortal/GENIE/GDC `.seg` files and score target somatic variants."""
    targets = pd.read_csv(targets_path, sep=targets_sep, comment="#", low_memory=False)
    targets = targets.rename(columns=_resolve_columns(targets.columns, _TARGET_ALIASES))
    targets["vaf"] = _derive_vaf_column(targets)

    # Peek at .seg header first so native GDC / cBioPortal / GENIE aliases resolve BEFORE chunking!
    hdr_cols = list(pd.read_csv(seg_path, sep=seg_sep, comment="#", nrows=0).columns)
    seg_rename = _resolve_columns(hdr_cols, _SEG_ALIASES)
    inv_map = {v: k for k, v in seg_rename.items()}
    raw_id_col = inv_map.get("ID", "ID" if "ID" in hdr_cols else None)
    raw_chr_col = inv_map.get("chrom", "chrom" if "chrom" in hdr_cols else None)
    if raw_id_col is None or raw_chr_col is None:
        raise ValueError(f"Could not locate ID/chrom columns in seg header: {hdr_cols}")

    sample_ids = set(targets["sample_id"].astype(str).str.strip().unique())
    seg_chunks = []
    for chunk in pd.read_csv(
        seg_path,
        sep=seg_sep,
        comment="#",
        dtype={raw_id_col: str, raw_chr_col: str},
        chunksize=chunksize,
    ):
        hit = chunk[chunk[raw_id_col].astype(str).str.strip().isin(sample_ids)]
        if len(hit) > 0:
            seg_chunks.append(hit.rename(columns=seg_rename))

    if seg_chunks:
        seg_df = pd.concat(seg_chunks, ignore_index=True)
    else:
        seg_df = pd.DataFrame(columns=["ID", "chrom", "loc.start", "loc.end", "seg.mean"])

    feat_df = extract_seg_features(seg_df, targets, overlap_policy=overlap_policy)
    scored = compute_wt_loss_metrics(
        feat_df,
        w_thresh=w_thresh,
        ploidy_col=ploidy_col,
        external_purity_col=external_purity_col,
        external_purity_scale=external_purity_scale,
    )
    if output_path is not None:
        sep_out = "," if output_path.lower().endswith(".csv") else "\t"
        scored.to_csv(output_path, sep=sep_out, index=False)
    return scored
