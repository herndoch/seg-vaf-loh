"""
Core physics-based estimators for BAF-free, BAM-free locus-level LOH inference
from summary copy-number segment (.seg) and somatic mutation VAF tables.

Mathematical basis
------------------
For a tumor of cellular purity `p` admixed with diploid normal cells (copy number 2),
with local tumor total copy number `C_T = M + W` (mutant copies `M`, wild-type copies `W`),
recentered on the diploid autosomal baseline:

    R_seg = 2^(seg_log2 - auto_med_log2) = [p * C_T + 2 * (1 - p)] / 2
    VAF   = (p * M) / [p * C_T + 2 * (1 - p)] = (p * M) / (2 * R_seg)

Multiplying R_seg by the reference (non-mutant) read fraction (1 - VAF) cancels C_T
and M completely:

    R_seg * (1 - VAF) = [p * W + 2 * (1 - p)] / 2 = 1 - p * (1 - W / 2)

Rearranging defines two zero-training, germline-SNP-immune LOH statistics:

1. Zero-purity wild-type loss signal (`wt_loss_sig`):
       wt_loss_sig = 1 - R_seg * (1 - VAF) = p * (1 - W / 2)
   - LOH (W = 0: 1:0, 2:0 CN-LOH, >=3:0 gained-LOH)  =>  wt_loss_sig = +p
   - Retained 1 WT copy (W = 1: 1:1, 2:1, >=3:1)     =>  wt_loss_sig = +0.5 * p
   - Retained 2 WT copies (W = 2: 2:2 WGD, >=3:2)    =>  wt_loss_sig =  0.0

2. Estimated remaining wild-type copy number (`w_seg`):
   Using genome-wide hemizygous deletion segments (>=5 Mb, -0.75 <= dlog2 <= -0.15)
   in the same .seg file to estimate purity `p_seg = clip(2 * (1 - 2^dlog2_loss), 0.12, 0.90)`:
       w_seg = 2 - 2 * wt_loss_sig / p_seg
   Pre-frozen LOH classification threshold: w_seg <= 0.50 (midway between W = 0 and W = 1).
"""

from __future__ import annotations

from typing import Iterable, Optional, Sequence, Tuple
import numpy as np
import pandas as pd

AUTOSOMES = {str(k) for k in range(1, 23)}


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
    purity_clip: Tuple[float, float] = (0.12, 0.90),
) -> pd.DataFrame:
    """Extract recentered locus copy ratio `R_seg` and `.seg` loss-step purity `p_seg`.

    Parameters
    ----------
    seg_df : pd.DataFrame
        Standard CBS / cBioPortal / GENIE segment table.
    targets_df : pd.DataFrame
        One row per (sample, target somatic variant) containing sample ID, chromosome,
        and genomic coordinate (matching the genome build of `seg_df`, e.g. hg19 or hg38).

    Returns
    -------
    pd.DataFrame
        Copy of `targets_df` augmented with `seg_auto_med`, `seg_dlog2`, `R_seg`,
        `p_seg`, and `n_loss_segs`.
    """
    required_seg = {seg_id_col, seg_chrom_col, seg_start_col, seg_end_col, seg_mean_col}
    missing_seg = required_seg - set(seg_df.columns)
    if missing_seg:
        raise ValueError(f"seg_df missing required columns: {sorted(missing_seg)}")

    required_tgt = {target_id_col, target_chrom_col, target_pos_col}
    missing_tgt = required_tgt - set(targets_df.columns)
    if missing_tgt:
        raise ValueError(f"targets_df missing required columns: {sorted(missing_tgt)}")

    out = targets_df.copy()
    out["_norm_id"] = out[target_id_col].astype(str).str.strip()
    out["_norm_chrom"] = _normalize_chrom(out[target_chrom_col])
    out["_norm_pos"] = pd.to_numeric(out[target_pos_col], errors="coerce")

    target_ids = set(out["_norm_id"].dropna().unique())
    seg = seg_df[seg_df[seg_id_col].astype(str).str.strip().isin(target_ids)].copy()
    seg["_norm_id"] = seg[seg_id_col].astype(str).str.strip()
    seg["_norm_chrom"] = _normalize_chrom(seg[seg_chrom_col])
    seg["_start"] = pd.to_numeric(seg[seg_start_col], errors="coerce")
    seg["_end"] = pd.to_numeric(seg[seg_end_col], errors="coerce")
    seg["_mean"] = pd.to_numeric(seg[seg_mean_col], errors="coerce")
    seg = seg.dropna(subset=["_start", "_end", "_mean"])

    sample_stats = {}
    seg_by_sample = {}
    lo_b, hi_b = loss_step_bounds
    p_lo, p_hi = purity_clip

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
            p_seg = float(np.clip(2.0 * (1.0 - (2.0 ** dseg_loss)), p_lo, p_hi))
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
        hit = np.where((starts <= pos) & (ends >= pos))[0]
        if len(hit) > 0:
            dlog2s[idx] = float(means[hit[0]]) - med_auto

    out["seg_auto_med"] = auto_meds
    out["seg_dlog2"] = dlog2s
    out["R_seg"] = np.power(2.0, dlog2s)
    out["p_seg"] = p_segs
    out["n_loss_segs"] = n_losses
    return out.drop(columns=["_norm_id", "_norm_chrom", "_norm_pos"])


def compute_wt_loss_metrics(
    df: pd.DataFrame,
    *,
    vaf_col: str = "vaf",
    r_col: str = "R_seg",
    purity_col: str = "p_seg",
    external_purity_col: Optional[str] = None,
    w_thresh: float = 0.50,
    min_purity_qc: float = 0.20,
) -> pd.DataFrame:
    """Compute BAF-free `wt_loss_sig` and estimated wild-type copy number `w_hat`.

    Parameters
    ----------
    df : pd.DataFrame
        Table containing somatic driver/target `vaf_col` and recentered copy ratio `r_col`
        (e.g., output of `extract_seg_features`).
    purity_col : str, default "p_seg"
        Column providing `.seg` hemizygous loss-step purity estimate.
    external_purity_col : str, optional
        Optional pathology/external purity column (0-1 scale). If provided, computes
        `w_ext_purity` alongside `w_seg`.
    w_thresh : float, default 0.50
        Pre-frozen wild-type copy threshold for calling probable LOH (`w_seg <= w_thresh`).
    min_purity_qc : float, default 0.20
        Minimum purity below which `low_purity_flag` is raised (non-BAF inference loses
        power when normal stromal dilution exceeds ~80%).
    """
    out = df.copy()
    vaf = pd.to_numeric(out[vaf_col], errors="coerce").to_numpy(float)
    r_seg = pd.to_numeric(out[r_col], errors="coerce").to_numpy(float)

    wt_loss_sig = 1.0 - r_seg * (1.0 - vaf)
    out["wt_loss_sig"] = wt_loss_sig

    if purity_col in out.columns:
        p_seg = pd.to_numeric(out[purity_col], errors="coerce").to_numpy(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            w_seg = 2.0 - 2.0 * wt_loss_sig / p_seg
            est_mut_cn = (2.0 * r_seg * vaf) / p_seg
        out["w_seg"] = w_seg
        out["est_mutant_copies_seg"] = est_mut_cn
        out["loh_call_wseg"] = np.where(np.isfinite(w_seg), w_seg <= w_thresh, np.nan)
        out["low_purity_flag"] = np.where(np.isfinite(p_seg), p_seg < min_purity_qc, True)

    if external_purity_col is not None and external_purity_col in out.columns:
        p_ext = pd.to_numeric(out[external_purity_col], errors="coerce").to_numpy(float)
        # Accept 0-100 percentage inputs safely if max > 1.0
        if np.nanmax(p_ext) > 1.0:
            p_ext = p_ext / 100.0
        with np.errstate(divide="ignore", invalid="ignore"):
            w_ext = 2.0 - 2.0 * wt_loss_sig / np.clip(p_ext, 0.05, 1.0)
        out["w_ext_purity"] = w_ext
        out["loh_call_wext"] = np.where(np.isfinite(w_ext), w_ext <= w_thresh, np.nan)

    return out


def strip_germline_band(
    vafs: Sequence[float],
    is_strict_somatic: Optional[Sequence[bool]] = None,
    *,
    het_band: Tuple[float, float] = (0.42, 0.58),
    hom_min: float = 0.90,
) -> np.ndarray:
    """S1 heterozygous/homozygous germline VAF-band filter for tumor-only panels.

    Removes private, non-recurrent variants falling inside the germline heterozygous
    band `[0.42, 0.58]` or homozygous band `>= 0.90` while rescuing variants flagged
    in `is_strict_somatic` (e.g., truncating mutations or recurrent COSMIC hotspots)
    inside the heterozygous band.

    Note
    ----
    Empirical validation on real clinical FFPE MSK-IMPACT and GDC cohorts showed that
    panel-SNV purity anchors degrade specificity in low-TMB tumors (such as METex14
    NSCLC) relative to `.seg`-only `wt_loss_sig` / `w_seg`. Use S1 stripping when
    estimating tumor-only somatic anchors for general QC, not as a replacement for
    `.seg` loss-step purity when a `.seg` file is available.
    """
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


def infer_loh_from_files(
    seg_path: str,
    targets_path: str,
    output_path: Optional[str] = None,
    *,
    seg_sep: str = "\t",
    targets_sep: str = "\t",
    w_thresh: float = 0.50,
    external_purity_col: Optional[str] = None,
    chunksize: int = 500_000,
) -> pd.DataFrame:
    """Stream a potentially large `.seg` file (e.g. GENIE 500 MB) and score target variants."""
    targets = pd.read_csv(targets_path, sep=targets_sep, comment="#", low_memory=False)

    # Auto-detect common cBioPortal / GENIE MAF column names if canonical names are absent
    col_map = {}
    for target_name, aliases in [
        ("sample_id", ["sample_id", "Tumor_Sample_Barcode", "SAMPLE_ID", "sid"]),
        ("chrom", ["chrom", "Chromosome", "chr"]),
        ("pos", ["pos", "Start_Position", "start", "position"]),
        ("vaf", ["vaf", "VAF", "t_vaf"]),
    ]:
        if target_name not in targets.columns:
            for al in aliases:
                if al in targets.columns:
                    col_map[al] = target_name
                    break
    if col_map:
        targets = targets.rename(columns=col_map)

    if "vaf" not in targets.columns:
        alt_c = next((c for c in ["t_alt_count", "alt_count", "na"] if c in targets.columns), None)
        ref_c = next((c for c in ["t_ref_count", "ref_count", "nr"] if c in targets.columns), None)
        dp_c = next((c for c in ["t_depth", "depth", "dp"] if c in targets.columns), None)
        if alt_c and dp_c:
            targets["vaf"] = pd.to_numeric(targets[alt_c], errors="coerce") / pd.to_numeric(targets[dp_c], errors="coerce")
        elif alt_c and ref_c:
            a = pd.to_numeric(targets[alt_c], errors="coerce")
            r = pd.to_numeric(targets[ref_c], errors="coerce")
            targets["vaf"] = a / (a + r)
        else:
            raise ValueError("targets table must contain 'vaf' or read count columns (t_alt_count + t_depth/t_ref_count).")

    sample_ids = set(targets["sample_id"].astype(str).str.strip().unique())
    seg_chunks = []
    for chunk in pd.read_csv(seg_path, sep=seg_sep, comment="#", dtype={"ID": str, "chrom": str}, chunksize=chunksize):
        id_col = "ID" if "ID" in chunk.columns else chunk.columns[0]
        hit = chunk[chunk[id_col].astype(str).str.strip().isin(sample_ids)]
        if len(hit) > 0:
            seg_chunks.append(hit)

    if seg_chunks:
        seg_df = pd.concat(seg_chunks, ignore_index=True)
    else:
        seg_df = pd.DataFrame(columns=["ID", "chrom", "loc.start", "loc.end", "seg.mean"])

    # Normalize common GDC / cBioPortal .seg headers
    seg_rename = {}
    for canon, aliases in [
        ("ID", ["ID", "GDC_Aliquot", "Sample", "sample_id"]),
        ("chrom", ["chrom", "Chromosome", "chr"]),
        ("loc.start", ["loc.start", "Start", "start"]),
        ("loc.end", ["loc.end", "End", "end"]),
        ("seg.mean", ["seg.mean", "Segment_Mean", "log2", "seg_mean"]),
    ]:
        if canon not in seg_df.columns:
            for al in aliases:
                if al in seg_df.columns:
                    seg_rename[al] = canon
                    break
    if seg_rename:
        seg_df = seg_df.rename(columns=seg_rename)

    feat_df = extract_seg_features(seg_df, targets)
    scored = compute_wt_loss_metrics(
        feat_df,
        w_thresh=w_thresh,
        external_purity_col=external_purity_col,
    )
    if output_path is not None:
        sep_out = "," if output_path.lower().endswith(".csv") else "\t"
        scored.to_csv(output_path, sep=sep_out, index=False)
    return scored
