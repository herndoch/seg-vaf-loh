"""
02_build_pancancer_dataset.py
Builds the unified, exact-specimen-linked 3-platform pan-cancer validation table:
  1. TCGA PanCanAtlas (SNP6 pure total-intensity CBS .seg + MC3 MAF vs. ABSOLUTE)
  2. NCI GDC CPTAC-3 (GATK4 CNV .seg + Ensemble MAF vs. AscatNGS, exact tumor-aliquot triples)
  3. MSK-IMPACT FFPE (GENIE 20.0 clinical .seg + MAF vs. FACETS across IMPACT341/410/468/505)

Calls the actual released `seg_vaf_loh` v0.2.0 package (`score_dataframe`) directly so
benchmark numbers have 100% software parity. Saves private working parquet locally;
ZERO patient/sample identifiers are exported to public/manuscript tables.
"""
import os
import sys
import json
import gzip
import time
import collections
from pathlib import Path
import numpy as np
import pandas as pd
import requests

REPO_SRC = os.environ.get("SEG_VAF_LOH_SRC", "./src")
sys.path.insert(0, REPO_SRC)
import seg_vaf_loh
from seg_vaf_loh.core import score_dataframe

BASE_DIR = Path(os.environ.get("SEG_VAF_LOH_WORK_DIR", "./study_work"))
DATA_DIR = BASE_DIR / "data"
TCGA_DIR = DATA_DIR / "tcga_pancan"
CPTAC_DIR = DATA_DIR / "cptac3"
WORK_DIR = BASE_DIR / "work_private"
WORK_DIR.mkdir(parents=True, exist_ok=True)

# Frozen 35-gene canonical panel (PREREGISTRATION.md Section 2)
ONCOGENES = {
    "KRAS", "PIK3CA", "BRAF", "NRAS", "EGFR", "IDH1", "CTNNB1", "ERBB2",
    "MET", "HRAS", "KIT", "FGFR3", "AKT1", "ALK", "GNAS",
}
TSGS = {
    "TP53", "PTEN", "APC", "RB1", "VHL", "STK11", "KEAP1", "NF1", "CDKN2A",
    "ARID1A", "BAP1", "BRCA1", "BRCA2", "SMAD4", "FBXW7", "ATM", "PBRM1",
    "SETD2", "KMT2D", "NOTCH1",
}
ALL_GENES = ONCOGENES | TSGS

ELIGIBLE_VC = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "In_Frame_Del", "In_Frame_Ins", "Translation_Start_Site",
    "Nonstop_Mutation",
}
AUTOSOMES = {str(k) for k in range(1, 23)}


def _norm_chr(s: str) -> str:
    s = str(s).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    if s.endswith(".0"):
        s = s[:-2]
    return s


def _weighted_quantile(vals: np.ndarray, weights: np.ndarray, q: float) -> float:
    if len(vals) == 0:
        return np.nan
    order = np.argsort(vals, kind="mergesort")
    v = vals[order]
    w = weights[order]
    tot = w.sum()
    if tot <= 0:
        return np.nan
    cdf = np.cumsum(w) / tot
    idx = int(np.searchsorted(cdf, q, side="left"))
    return float(v[min(idx, len(v) - 1)])


def compute_seg_summary_features(seg_df: pd.DataFrame, id_col="ID") -> pd.DataFrame:
    """Compute strictly BAF-free genome-wide .seg summary covariates per sample."""
    rows = []
    for sid, g in seg_df.groupby(id_col, sort=False):
        ch = g["chrom"].astype(str).map(_norm_chr)
        auto = g[ch.isin(AUTOSOMES)]
        if len(auto) == 0:
            continue
        st = pd.to_numeric(auto["loc.start"], errors="coerce").to_numpy(dtype=float)
        en = pd.to_numeric(auto["loc.end"], errors="coerce").to_numpy(dtype=float)
        sm = pd.to_numeric(auto["seg.mean"], errors="coerce").to_numpy(dtype=float)
        ok = np.isfinite(st) & np.isfinite(en) & np.isfinite(sm) & (en >= st)
        if not ok.any():
            continue
        st, en, sm = st[ok], en[ok], sm[ok]
        lens = np.maximum(en - st, 1.0)
        tot_len = lens.sum()
        med = _weighted_quantile(sm, lens, 0.5)
        dlog2 = sm - med
        q25 = _weighted_quantile(dlog2, lens, 0.25)
        q75 = _weighted_quantile(dlog2, lens, 0.75)
        fga = float(lens[np.abs(dlog2) >= 0.15].sum() / tot_len)
        frac_loss = float(lens[dlog2 <= -0.15].sum() / tot_len)
        frac_gain = float(lens[dlog2 >= 0.15].sum() / tot_len)
        loss_mask = (dlog2 >= -0.75) & (dlog2 <= -0.15) & (lens >= 5e6)
        n_steps = int(loss_mask.sum())
        big_mask = lens >= 1e6
        min_r = float(2.0 ** np.min(dlog2[big_mask])) if big_mask.any() else np.nan
        rows.append({
            "sample_id": sid,
            "fga_seg": fga,
            "frac_loss_seg": frac_loss,
            "frac_gain_seg": frac_gain,
            "n_seg_auto": int(len(sm)),
            "n_loss_steps": n_steps,
            "seg_iqr": float(q75 - q25),
            "homdel_min_R": min_r,
        })
    return pd.DataFrame(rows)


def lookup_interval_truth(variants_df: pd.DataFrame, truth_seg_df: pd.DataFrame,
                          id_col: str, chr_col: str, st_col: str, en_col: str,
                          val_cols: list[str]) -> pd.DataFrame:
    """Exact interval overlap join (narrowest overlapping segment if multiple)."""
    by_sc = {}
    for (sid, ch), grp in truth_seg_df.groupby([id_col, chr_col], sort=False):
        st = grp[st_col].to_numpy(dtype=float)
        en = grp[en_col].to_numpy(dtype=float)
        vals = grp[val_cols].to_numpy(dtype=float)
        by_sc[(sid, ch)] = (st, en, vals)

    out = np.full((len(variants_df), len(val_cols)), np.nan, dtype=float)
    for i, (sid, ch, pos) in enumerate(zip(variants_df["sample_id"], variants_df["chrom"], variants_df["pos"])):
        rec = by_sc.get((sid, ch))
        if rec is None:
            continue
        st, en, vals = rec
        m = (st <= pos) & (en >= pos)
        if not m.any():
            continue
        idx = np.flatnonzero(m)
        if len(idx) == 1:
            out[i] = vals[idx[0]]
        else:
            spans = en[idx] - st[idx]
            best = idx[int(np.argmin(spans))]
            out[i] = vals[best]
    res = pd.DataFrame(out, columns=val_cols, index=variants_df.index)
    return res


def build_tcga_pancan() -> pd.DataFrame:
    t0 = time.time()
    print("\n" + "=" * 72, flush=True)
    print("[COHORT 1] Building TCGA PanCanAtlas (Pure BAF-Free SNP6 CBS vs. ABSOLUTE)", flush=True)
    print("=" * 72, flush=True)

    with open(TCGA_DIR / "tcga_case_projects.json", "r", encoding="utf-8") as f:
        case_proj = json.load(f)

    # 1. Load ABSOLUTE master calls (purity, ploidy, WGD)
    abs_tab = pd.read_csv(TCGA_DIR / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t", dtype=str)
    abs_tab = abs_tab[abs_tab["call status"].str.lower() == "called"].copy()
    for c in ["purity", "ploidy", "Genome doublings", "Subclonal genome fraction"]:
        abs_tab[c] = pd.to_numeric(abs_tab[c], errors="coerce")
    abs_tab = abs_tab.dropna(subset=["array", "purity", "ploidy"]).copy()
    abs_tab["patient_id"] = abs_tab["array"].str.slice(0, 12)
    abs_tab["sample_code"] = abs_tab["array"].str.slice(13, 15)
    # Only tumor samples (<10), 1 per patient (prefer -01 primary, then -06 metastatic)
    abs_tab = abs_tab[abs_tab["sample_code"].isin(["01", "02", "03", "05", "06", "07"])].copy()
    abs_tab["prio"] = np.where(abs_tab["sample_code"] == "01", 0,
                      np.where(abs_tab["sample_code"] == "06", 1, 2))
    abs_tab = abs_tab.sort_values(["patient_id", "prio", "array"]).drop_duplicates("patient_id", keep="first")
    valid_samples_15 = set(abs_tab["array"].unique())
    print(f"  ABSOLUTE called unique tumor patients: {len(valid_samples_15):,}", flush=True)

    # 2. Stream MC3 MAF and extract canonical 35-gene variants
    maf_path = TCGA_DIR / "mc3.v0.2.8.PUBLIC.maf.gz"
    usecols = [
        "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
        "Variant_Classification", "Tumor_Sample_Barcode", "HGVSp_Short",
        "t_depth", "t_ref_count", "t_alt_count", "FILTER",
    ]
    maf_hits = []
    for chunk in pd.read_csv(maf_path, sep="\t", usecols=usecols, dtype=str, chunksize=250_000, low_memory=False):
        c_sub = chunk[
            chunk["Hugo_Symbol"].isin(ALL_GENES)
            & (chunk["FILTER"] == "PASS")
            & (chunk["Variant_Classification"].isin(ELIGIBLE_VC)
               | ((chunk["Hugo_Symbol"] == "MET") & chunk["Variant_Classification"].isin({"Splice_Region", "Intron"})))
        ]
        if len(c_sub) == 0:
            continue
        s15 = c_sub["Tumor_Sample_Barcode"].str.slice(0, 15)
        c_sub = c_sub[s15.isin(valid_samples_15)].copy()
        if len(c_sub):
            c_sub["sample_id"] = c_sub["Tumor_Sample_Barcode"].str.slice(0, 15)
            maf_hits.append(c_sub)
    maf_df = pd.concat(maf_hits, ignore_index=True)
    for c in ["Start_Position", "t_depth", "t_ref_count", "t_alt_count"]:
        maf_df[c] = pd.to_numeric(maf_df[c], errors="coerce")
    maf_df["chrom"] = maf_df["Chromosome"].map(_norm_chr)
    maf_df = maf_df[maf_df["chrom"].isin(AUTOSOMES)].copy()
    maf_df["vaf"] = maf_df["t_alt_count"] / maf_df["t_depth"]
    maf_df = maf_df[(maf_df["t_depth"] >= 20) & (maf_df["vaf"] > 0) & (maf_df["vaf"] <= 1.0)].copy()
    # One variant per (sample_id, Hugo_Symbol): highest t_depth, tie-break highest vaf
    maf_df = (
        maf_df.sort_values(["sample_id", "Hugo_Symbol", "t_depth", "vaf", "Start_Position"],
                           ascending=[True, True, False, False, True])
        .drop_duplicates(["sample_id", "Hugo_Symbol"], keep="first")
        .reset_index(drop=True)
    )
    print(f"  MC3 PASS eligible (sample, gene) pairs: {len(maf_df):,} across {maf_df['sample_id'].nunique():,} unique tumors", flush=True)

    target_s15 = set(maf_df["sample_id"].unique())

    # 3. Load PURE total-intensity SNP6 CBS .seg matching exact target tumor samples
    # Map 28-char aliquot barcode from abs_tab["sample"] where available, else best matching tumor aliquot for s15
    abs_aliquot_pref = dict(zip(abs_tab["array"], abs_tab["sample"]))
    seg_chunks = []
    for chunk in pd.read_csv(
        TCGA_DIR / "broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg",
        sep="\t", dtype={"Sample": str, "Chromosome": str}, chunksize=500_000,
    ):
        s15 = chunk["Sample"].str.slice(0, 15)
        hit = chunk[s15.isin(target_s15)].copy()
        if len(hit):
            hit["s15"] = hit["Sample"].str.slice(0, 15)
            seg_chunks.append(hit)
    seg_raw = pd.concat(seg_chunks, ignore_index=True)
    # If multiple aliquots exist for same s15, pick exact ABSOLUTE aliquot match if present, else deterministic first
    chosen_aliquot = {}
    for s15, grp_alqs in seg_raw.groupby("s15")["Sample"].unique().items():
        pref = abs_aliquot_pref.get(s15)
        if pref in grp_alqs:
            chosen_aliquot[s15] = pref
        else:
            chosen_aliquot[s15] = sorted(grp_alqs)[0]
    seg_raw = seg_raw[seg_raw["Sample"] == seg_raw["s15"].map(chosen_aliquot)].copy()
    seg_std = pd.DataFrame({
        "ID": seg_raw["s15"].astype(str),
        "chrom": seg_raw["Chromosome"].map(_norm_chr),
        "loc.start": pd.to_numeric(seg_raw["Start"], errors="coerce"),
        "loc.end": pd.to_numeric(seg_raw["End"], errors="coerce"),
        "seg.mean": pd.to_numeric(seg_raw["Segment_Mean"], errors="coerce"),
    }).dropna()
    print(f"  Matched SNP6 CBS .seg: {len(seg_std):,} segments across {seg_std['ID'].nunique():,} unique tumors", flush=True)

    # 4. Score using ACTUAL released seg_vaf_loh v0.2.0!
    mut_in = pd.DataFrame({
        "sample_id": maf_df["sample_id"],
        "chrom": maf_df["chrom"],
        "pos": maf_df["Start_Position"],
        "t_alt_count": maf_df["t_alt_count"],
        "t_ref_count": maf_df["t_ref_count"],
        "t_depth": maf_df["t_depth"],
        "gene": maf_df["Hugo_Symbol"],
        "variant_class": maf_df["Variant_Classification"],
    })
    scored = score_dataframe(mut_in, seg_std)
    seg_extra = compute_seg_summary_features(seg_std, id_col="ID")
    scored = scored.merge(seg_extra, on="sample_id", how="left")

    # 5. Load ABSOLUTE segtabs for allele-specific ground truth & autosomal median CN B
    abs_chunks = []
    for chunk in pd.read_csv(
        TCGA_DIR / "TCGA_mastercalls.abs_segtabs.fixed.txt",
        sep="\t",
        usecols=["Sample", "Chromosome", "Start", "End", "Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN", "LOH"],
        dtype={"Sample": str, "Chromosome": str},
        chunksize=500_000,
    ):
        hit = chunk[chunk["Sample"].isin(target_s15)]
        if len(hit):
            abs_chunks.append(hit)
    abs_seg = pd.concat(abs_chunks, ignore_index=True)
    abs_seg["Chromosome"] = abs_seg["Chromosome"].map(_norm_chr)
    for c in ["Start", "End", "Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN", "LOH"]:
        abs_seg[c] = pd.to_numeric(abs_seg[c], errors="coerce")
    abs_seg = abs_seg.dropna(subset=["Start", "End", "Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN"])

    # Exact autosomal length-weighted median absolute total CN (B) from ABSOLUTE
    med_b_rows = []
    for sid, g in abs_seg[abs_seg["Chromosome"].isin(AUTOSOMES)].groupby("Sample", sort=False):
        lens = np.maximum(g["End"].to_numpy() - g["Start"].to_numpy(), 1.0)
        tcn = g["Modal_Total_CN"].to_numpy()
        med_b_rows.append({"sample_id": sid, "ref_median_B": _weighted_quantile(tcn, lens, 0.5)})
    med_b_df = pd.DataFrame(med_b_rows)

    # Exact interval lookup for variant locus
    truth_locus = lookup_interval_truth(
        scored, abs_seg, "Sample", "Chromosome", "Start", "End",
        ["Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN", "LOH"],
    )
    scored["minor_cn"] = truth_locus["Modal_HSCN_1"]
    scored["major_cn"] = truth_locus["Modal_HSCN_2"]
    scored["total_cn"] = truth_locus["Modal_Total_CN"]
    scored["abs_loh_flag"] = truth_locus["LOH"]

    # Merge ABSOLUTE sample-level purity, ploidy, WGD, and median B
    abs_meta = abs_tab.rename(columns={
        "array": "sample_id",
        "purity": "ref_purity",
        "ploidy": "ref_ploidy",
        "Genome doublings": "ref_wgd",
        "Subclonal genome fraction": "ref_subclonal_frac",
    })[["sample_id", "patient_id", "ref_purity", "ref_ploidy", "ref_wgd", "ref_subclonal_frac"]]
    scored = scored.merge(abs_meta, on="sample_id", how="left").merge(med_b_df, on="sample_id", how="left")
    scored["cancer_type"] = scored["patient_id"].map(lambda p: case_proj.get(p, {}).get("project_id", "TCGA-UNKNOWN"))

    # Filter to valid ground truth & valid wt_loss_sig
    valid = (
        scored["wt_loss_sig"].notna()
        & scored["minor_cn"].notna()
        & scored["total_cn"].notna()
        & (scored["total_cn"] >= 1)
        & (scored["minor_cn"] >= 0)
        & (2 * scored["minor_cn"] <= scored["total_cn"] + 1e-6)
    )
    scored = scored[valid].copy().reset_index(drop=True)
    scored["y_loh"] = (scored["minor_cn"] == 0).astype(int)
    scored["cohort"] = "TCGA_PanCan"
    scored["platform"] = "SNP6_CBS_WES"
    scored["ref_caller"] = "ABSOLUTE"
    scored["assay_version"] = "TCGA_SNP6_CBS"
    scored["gene_class"] = np.where(scored["gene"].isin(ONCOGENES), "Oncogene", "TSG")
    scored["caller_mult"] = np.nan
    scored["caller_ccf"] = np.nan
    scored["caller_clonal"] = np.nan
    scored["discrete_cna"] = np.nan

    # Reference-informed W* and estimated CCF/multiplicity
    d_c = 2.0 * (1.0 - scored["ref_purity"]) + scored["ref_purity"] * scored["total_cn"]
    m_star = scored["vaf"] * d_c / scored["ref_purity"]
    scored["W_star"] = scored["total_cn"] - m_star
    scored["M_star"] = m_star
    scored["y_wt_absent"] = ((scored["y_loh"] == 1) & (scored["W_star"] <= 0.50)).astype(int)

    print(
        f"  [TCGA DONE in {time.time()-t0:.1f}s] Rows={len(scored):,} | Unique patients={scored['patient_id'].nunique():,} | "
        f"Cancer types={scored['cancer_type'].nunique()} | LOH={int(scored['y_loh'].sum()):,} ({100*scored['y_loh'].mean():.1f}%)",
        flush=True,
    )
    return scored


def fetch_cptac3_ascat_meta(triples: list[dict]) -> dict:
    meta_path = CPTAC_DIR / "cptac3_ascat_purity_ploidy.json"
    if meta_path.exists() and meta_path.stat().st_size > 1000:
        with open(meta_path, "r", encoding="utf-8") as f:
            return json.load(f)
    print("  [CPTAC-3] Fetching official AscatNGS purity & ploidy metadata from GDC API...", flush=True)
    fids = [r["files"]["ascat"]["file_id"] for r in triples]
    meta = {}
    for i in range(0, len(fids), 200):
        batch = fids[i:i + 200]
        r = requests.post(
            "https://api.gdc.cancer.gov/files",
            json={
                "filters": {"op": "in", "content": {"field": "file_id", "value": batch}},
                "fields": "file_id,analysis.input_files.tumor_purity,analysis.input_files.tumor_ploidy",
                "size": len(batch),
            },
            timeout=60,
        )
        r.raise_for_status()
        for h in r.json()["data"]["hits"]:
            pur = ploid = None
            for inf in h.get("analysis", {}).get("input_files", []):
                if inf.get("tumor_purity") is not None:
                    pur = float(inf["tumor_purity"])
                if inf.get("tumor_ploidy") is not None:
                    ploid = float(inf["tumor_ploidy"])
            meta[h["file_id"]] = {"purity": pur, "ploidy": ploid}
    with open(meta_path, "w", encoding="utf-8") as f:
        json.dump(meta, f)
    print(f"  [CPTAC-3] Saved purity/ploidy for {len(meta):,} AscatNGS files.", flush=True)
    return meta


def build_cptac3() -> pd.DataFrame:
    t0 = time.time()
    print("\n" + "=" * 72, flush=True)
    print("[COHORT 2] Building NCI GDC CPTAC-3 Pan-Cancer (Exact Tumor-Aliquot Triples)", flush=True)
    print("=" * 72, flush=True)

    with open(CPTAC_DIR / "cptac3_aliquot_triples.json", "r", encoding="utf-8") as f:
        triples = json.load(f)
    ascat_meta = fetch_cptac3_ascat_meta(triples)

    mut_rows = []
    seg_rows = []
    ascat_rows = []
    meta_by_sid = {}

    for r in triples:
        aid = r["aliquot_id"]
        maf_p = CPTAC_DIR / "maf" / f"{aid}_{r['files']['maf']['file_id']}.maf.gz"
        seg_p = CPTAC_DIR / "seg" / f"{aid}_{r['files']['seg']['file_id']}.tsv"
        asc_p = CPTAC_DIR / "ascat" / f"{aid}_{r['files']['ascat']['file_id']}.tsv"
        if not (maf_p.exists() and seg_p.exists() and asc_p.exists()):
            continue

        # Parse MAF for frozen 35 genes
        try:
            mdf = pd.read_csv(
                maf_p, sep="\t", comment="#", compression="gzip",
                usecols=lambda c: c in {
                    "Hugo_Symbol", "Chromosome", "Start_Position", "Variant_Classification",
                    "t_depth", "t_ref_count", "t_alt_count", "FILTER",
                },
                dtype=str, low_memory=False,
            )
        except Exception:
            continue
        if len(mdf) == 0:
            continue
        if "FILTER" in mdf.columns:
            mdf = mdf[mdf["FILTER"].isin(["PASS", "."])]
        mdf = mdf[
            mdf["Hugo_Symbol"].isin(ALL_GENES)
            & (mdf["Variant_Classification"].isin(ELIGIBLE_VC)
               | ((mdf["Hugo_Symbol"] == "MET") & mdf["Variant_Classification"].isin({"Splice_Region", "Intron"})))
        ].copy()
        if len(mdf) == 0:
            continue

        for c in ["Start_Position", "t_depth", "t_ref_count", "t_alt_count"]:
            if c in mdf.columns:
                mdf[c] = pd.to_numeric(mdf[c], errors="coerce")
        mdf["chrom"] = mdf["Chromosome"].map(_norm_chr)
        mdf = mdf[mdf["chrom"].isin(AUTOSOMES)].copy()
        if "t_depth" not in mdf.columns or mdf["t_depth"].isna().all():
            mdf["t_depth"] = mdf["t_alt_count"] + mdf["t_ref_count"]
        else:
            mdf["t_depth"] = mdf["t_depth"].fillna(mdf["t_alt_count"] + mdf["t_ref_count"])
        mdf["vaf"] = mdf["t_alt_count"] / mdf["t_depth"]
        mdf = mdf[(mdf["t_depth"] >= 20) & (mdf["vaf"] > 0) & (mdf["vaf"] <= 1.0)].copy()
        if len(mdf) == 0:
            continue
        mdf = (
            mdf.sort_values(["Hugo_Symbol", "t_depth", "vaf", "Start_Position"],
                            ascending=[True, False, False, True])
            .drop_duplicates("Hugo_Symbol", keep="first")
        )
        mdf["sample_id"] = aid
        mut_rows.append(mdf[["sample_id", "chrom", "Start_Position", "t_alt_count", "t_ref_count", "t_depth", "Hugo_Symbol", "Variant_Classification"]])

        # Parse GATK4 .seg
        try:
            sdf = pd.read_csv(seg_p, sep="\t", dtype=str)
        except Exception:
            continue
        col_l = {c.lower(): c for c in sdf.columns}
        ch_c = col_l.get("chromosome") or col_l.get("chrom")
        st_c = col_l.get("start") or col_l.get("loc.start")
        en_c = col_l.get("end") or col_l.get("loc.end")
        sm_c = col_l.get("segment_mean") or col_l.get("seg.mean")
        if not all([ch_c, st_c, en_c, sm_c]):
            continue
        seg_rows.append(pd.DataFrame({
            "ID": aid,
            "chrom": sdf[ch_c].map(_norm_chr),
            "loc.start": pd.to_numeric(sdf[st_c], errors="coerce"),
            "loc.end": pd.to_numeric(sdf[en_c], errors="coerce"),
            "seg.mean": pd.to_numeric(sdf[sm_c], errors="coerce"),
        }).dropna())

        # Parse AscatNGS allele-specific .seg
        try:
            adf = pd.read_csv(asc_p, sep="\t", dtype=str)
        except Exception:
            continue
        acol = {c.lower(): c for c in adf.columns}
        if not all(k in acol for k in ("chromosome", "start", "end", "copy_number", "major_copy_number", "minor_copy_number")):
            continue
        ascat_rows.append(pd.DataFrame({
            "sample_id": aid,
            "chrom": adf[acol["chromosome"]].map(_norm_chr),
            "start": pd.to_numeric(adf[acol["start"]], errors="coerce"),
            "end": pd.to_numeric(adf[acol["end"]], errors="coerce"),
            "total_cn": pd.to_numeric(adf[acol["copy_number"]], errors="coerce"),
            "major_cn": pd.to_numeric(adf[acol["major_copy_number"]], errors="coerce"),
            "minor_cn": pd.to_numeric(adf[acol["minor_copy_number"]], errors="coerce"),
        }).dropna())

        am = ascat_meta.get(r["files"]["ascat"]["file_id"], {})
        site = r.get("primary_site", "Unknown") or "Unknown"
        meta_by_sid[aid] = {
            "patient_id": r["case_submitter_id"],
            "cancer_type": "CPTAC3-" + site.split(",")[0].strip().title(),
            "ref_purity": am.get("purity", np.nan),
            "ref_ploidy": am.get("ploidy", np.nan),
        }

    mut_df = pd.concat(mut_rows, ignore_index=True).rename(columns={
        "Start_Position": "pos", "Hugo_Symbol": "gene", "Variant_Classification": "variant_class",
    })
    seg_all = pd.concat(seg_rows, ignore_index=True)
    asc_all = pd.concat(ascat_rows, ignore_index=True)

    # Score via released seg_vaf_loh v0.2.0
    scored = score_dataframe(mut_df, seg_all)
    seg_extra = compute_seg_summary_features(seg_all, id_col="ID")
    scored = scored.merge(seg_extra, on="sample_id", how="left")

    # Autosomal median total CN (B) & WGD proxy (>=50% autosomal genome with major_cn >= 2)
    b_rows = []
    for sid, g in asc_all[asc_all["chrom"].isin(AUTOSOMES)].groupby("sample_id", sort=False):
        lens = np.maximum(g["end"].to_numpy() - g["start"].to_numpy(), 1.0)
        tot_len = lens.sum()
        med_b = _weighted_quantile(g["total_cn"].to_numpy(), lens, 0.5)
        frac_maj2 = float(lens[g["major_cn"].to_numpy() >= 2].sum() / tot_len)
        b_rows.append({
            "sample_id": sid,
            "ref_median_B": med_b,
            "ref_wgd": 1.0 if frac_maj2 >= 0.50 else 0.0,
        })
    b_df = pd.DataFrame(b_rows)

    truth_locus = lookup_interval_truth(
        scored, asc_all, "sample_id", "chrom", "start", "end",
        ["total_cn", "major_cn", "minor_cn"],
    )
    for c in ["total_cn", "major_cn", "minor_cn"]:
        scored[c] = truth_locus[c]

    meta_df = pd.DataFrame.from_dict(meta_by_sid, orient="index").reset_index().rename(columns={"index": "sample_id"})
    scored = scored.merge(meta_df, on="sample_id", how="left").merge(b_df, on="sample_id", how="left")

    valid = (
        scored["wt_loss_sig"].notna()
        & scored["minor_cn"].notna()
        & scored["total_cn"].notna()
        & (scored["total_cn"] >= 1)
        & (scored["minor_cn"] >= 0)
        & (2 * scored["minor_cn"] <= scored["total_cn"] + 1e-6)
    )
    scored = scored[valid].copy().reset_index(drop=True)
    scored["y_loh"] = (scored["minor_cn"] == 0).astype(int)
    scored["cohort"] = "CPTAC3_GDC"
    scored["platform"] = "WGS_WES_GATK4"
    scored["ref_caller"] = "AscatNGS"
    scored["assay_version"] = "CPTAC3_GATK4"
    scored["gene_class"] = np.where(scored["gene"].isin(ONCOGENES), "Oncogene", "TSG")
    scored["ref_subclonal_frac"] = np.nan
    scored["caller_mult"] = np.nan
    scored["caller_ccf"] = np.nan
    scored["caller_clonal"] = np.nan
    scored["discrete_cna"] = np.nan

    d_c = 2.0 * (1.0 - scored["ref_purity"]) + scored["ref_purity"] * scored["total_cn"]
    m_star = scored["vaf"] * d_c / scored["ref_purity"]
    scored["W_star"] = scored["total_cn"] - m_star
    scored["M_star"] = m_star
    scored["y_wt_absent"] = ((scored["y_loh"] == 1) & (scored["W_star"] <= 0.50)).astype(int)

    print(
        f"  [CPTAC-3 DONE in {time.time()-t0:.1f}s] Rows={len(scored):,} | Unique patients={scored['patient_id'].nunique():,} | "
        f"Organs={scored['cancer_type'].nunique()} | LOH={int(scored['y_loh'].sum()):,} ({100*scored['y_loh'].mean():.1f}%)",
        flush=True,
    )
    return scored


def build_msk_ffpe() -> pd.DataFrame:
    t0 = time.time()
    print("\n" + "=" * 72, flush=True)
    print("[COHORT 3] Building MSK-IMPACT Clinical FFPE Targeted Panels (vs. FACETS)", flush=True)
    print("=" * 72, flush=True)

    M = Path(os.environ.get("SEG_VAF_LOH_MSK_DIR", "./msk_inputs"))
    PR = M / "outputs/codex_genie_loh_inference_20261213/private_per_patient"
    REF = [M / f"data/staging/public_luad_met_second_hit_20260923_0{i}" for i in (1, 2)]
    SEG_PATH = Path(os.environ.get("SEG_VAF_LOH_EXT_DIR", "./ext_inputs"))
    LOCI19 = {"MET": ("7", 116411990), "EGFR": ("7", 55249071), "KRAS": ("12", 25398284)}

    keep = [
        "sid", "pid", "sampleId", "driver", "pos", "end", "chrom", "ref", "alt",
        "na", "nr", "vaf", "totalCopyNumber", "minorCopyNumber", "loh", "cna", "assay", "kind",
    ]
    lk = pd.read_parquet(PR / "linked.parquet", columns=keep)
    lk = lk[lk["loh"].notna()].copy()

    cl = pd.read_csv(
        REF[0] / "data_clinical_sample.txt", sep="\t", comment="#",
        usecols=["SAMPLE_ID", "purity", "wgd", "ploidy", "fga", "PATHOLOGIST_TUMOR_PURITY"],
    ).rename(columns={"SAMPLE_ID": "sampleId", "purity": "ref_purity", "ploidy": "ref_ploidy", "wgd": "ref_wgd_raw"})
    cl["ref_wgd"] = cl["ref_wgd_raw"].map(lambda x: 1.0 if str(x).lower() in ("true", "1", "1.0") else (0.0 if str(x).lower() in ("false", "0", "0.0") else np.nan))

    refs = []
    for drv in LOCI19:
        src = json.loads((REF[int(drv != "MET")] / (drv.lower() + "_mutations_public.json")).read_text(encoding="utf-8"))
        idcur = set(lk.loc[lk["driver"] == drv, "sampleId"])
        for v in src:
            if v.get("sampleId") not in idcur:
                continue
            a = v.get("alleleSpecificCopyNumber") or {}
            refs.append([
                drv, v.get("sampleId"), str(v.get("chr")), v.get("startPosition"), v.get("endPosition"),
                v.get("referenceAllele"), v.get("variantAllele"),
                a.get("expectedAltCopies"), a.get("ccfExpectedCopies"), a.get("clonal"),
            ])
    ref_df = pd.DataFrame(
        refs, columns=["driver", "sampleId", "chrom", "pos", "end", "ref", "alt", "caller_mult", "caller_ccf", "caller_clonal"]
    ).drop_duplicates()
    ref_df = ref_df[~ref_df.duplicated(["driver", "sampleId", "chrom", "pos", "end", "ref", "alt"], keep=False)]

    lk["chrom"] = lk["chrom"].astype(str).map(_norm_chr)
    lk = lk.merge(cl[["sampleId", "ref_purity", "ref_ploidy", "ref_wgd"]], on="sampleId", how="left")
    lk = lk.merge(ref_df, on=["driver", "sampleId", "chrom", "pos", "end", "ref", "alt"], how="left")

    # Stream GENIE 20.0 clinical .seg for exact target MSK samples
    target_sids = set(lk["sid"].unique())
    seg_chunks = []
    for chunk in pd.read_csv(SEG_PATH, sep="\t", dtype={"ID": str, "chrom": str}, chunksize=500_000):
        hit = chunk[chunk["ID"].isin(target_sids)]
        if len(hit):
            seg_chunks.append(hit)
    seg_df = pd.concat(seg_chunks, ignore_index=True)
    seg_df["chrom"] = seg_df["chrom"].map(_norm_chr)

    # Use actual driver position (matches v0.2.0 & Codex audit)
    mut_in = pd.DataFrame({
        "sample_id": lk["sid"],
        "chrom": lk["chrom"],
        "pos": pd.to_numeric(lk["pos"], errors="coerce"),
        "t_alt_count": pd.to_numeric(lk["na"], errors="coerce"),
        "t_ref_count": pd.to_numeric(lk["nr"], errors="coerce"),
        "t_depth": pd.to_numeric(lk["na"], errors="coerce") + pd.to_numeric(lk["nr"], errors="coerce"),
        "gene": lk["driver"],
        "variant_class": lk["kind"].astype(str),
    })
    scored = score_dataframe(mut_in, seg_df)
    seg_extra = compute_seg_summary_features(seg_df, id_col="ID")
    scored = scored.merge(seg_extra, on="sample_id", how="left")

    attach = lk[[
        "sid", "pid", "totalCopyNumber", "minorCopyNumber", "loh", "cna", "assay",
        "ref_purity", "ref_ploidy", "ref_wgd", "caller_mult", "caller_ccf", "caller_clonal",
    ]].rename(columns={
        "sid": "sample_id", "pid": "patient_id",
        "totalCopyNumber": "total_cn", "minorCopyNumber": "minor_cn",
        "cna": "discrete_cna", "assay": "assay_version",
    })
    scored = scored.merge(attach, on="sample_id", how="left")
    scored = scored[scored["wt_loss_sig"].notna()].copy().reset_index(drop=True)
    scored["major_cn"] = scored["total_cn"] - scored["minor_cn"]
    scored["y_loh"] = scored["loh"].astype(int)
    scored["cohort"] = "MSK_IMPACT_FFPE"
    scored["platform"] = "Targeted_FFPE_Panel"
    scored["ref_caller"] = "FACETS"
    scored["cancer_type"] = "MSK-NSCLC"
    scored["gene_class"] = "Oncogene"
    scored["ref_subclonal_frac"] = np.nan
    # Approximate integer modal ploidy B from FACETS ploidy & WGD (disclosed explicitly as ploidy proxy)
    scored["ref_median_B"] = np.round(scored["ref_ploidy"]).clip(lower=1)
    scored["caller_clonal"] = scored["caller_clonal"].map(
        lambda x: 1.0 if str(x).upper() == "CLONAL" else (0.0 if str(x).upper() == "SUBCLONAL" else np.nan)
    )

    d_c = 2.0 * (1.0 - scored["ref_purity"]) + scored["ref_purity"] * scored["total_cn"]
    m_star = scored["vaf"] * d_c / scored["ref_purity"]
    scored["W_star"] = scored["total_cn"] - m_star
    scored["M_star"] = m_star
    scored["y_wt_absent"] = ((scored["y_loh"] == 1) & (scored["W_star"] <= 0.50)).astype(int)

    print(
        f"  [MSK DONE in {time.time()-t0:.1f}s] Rows={len(scored):,} | Unique patients={scored['patient_id'].nunique():,} | "
        f"LOH={int(scored['y_loh'].sum()):,} ({100*scored['y_loh'].mean():.1f}%)",
        flush=True,
    )
    return scored


def assign_primary_patient_driver(df: pd.DataFrame) -> pd.DataFrame:
    """Deterministic 1-variant-per-patient flag (highest t_depth, tie-break highest vaf, alphabetical gene)."""
    df = df.copy()
    df["patient_uid"] = df["cohort"] + "::" + df["patient_id"].astype(str)
    best_idx = (
        df.sort_values(["patient_uid", "t_depth", "vaf", "gene"], ascending=[True, False, False, True])
        .drop_duplicates("patient_uid", keep="first")
        .index
    )
    df["is_primary_patient_driver"] = False
    df.loc[best_idx, "is_primary_patient_driver"] = True
    return df


def main():
    print(f"Using seg_vaf_loh version: {seg_vaf_loh.__version__} ({seg_vaf_loh.__file__})", flush=True)
    df_tcga = build_tcga_pancan()
    df_cptac = build_cptac3()
    df_msk = build_msk_ffpe()

    common_cols = [
        "cohort", "platform", "ref_caller", "assay_version", "cancer_type",
        "patient_id", "sample_id", "gene", "gene_class", "variant_class",
        "chrom", "pos", "t_depth", "t_alt_count", "t_ref_count", "vaf",
        "seg_auto_med", "seg_dlog2", "R_seg", "wt_loss_sig",
        "p_seg", "p_seg_defined", "w_seg", "exploratory_wseg_flag",
        "est_mutant_copies_diploid_ref", "overlapping_seg_flag",
        "fga_seg", "frac_loss_seg", "frac_gain_seg", "n_seg_auto", "n_loss_steps", "seg_iqr", "homdel_min_R",
        "y_loh", "total_cn", "minor_cn", "major_cn",
        "ref_purity", "ref_ploidy", "ref_wgd", "ref_median_B", "ref_subclonal_frac",
        "W_star", "M_star", "y_wt_absent",
        "caller_mult", "caller_ccf", "caller_clonal", "discrete_cna",
    ]
    full = pd.concat([df_tcga[common_cols], df_cptac[common_cols], df_msk[common_cols]], ignore_index=True)
    full = assign_primary_patient_driver(full)

    # Also compute analytical ploidy-adjusted oracle w_seg_ploidy(B) and p_seg(B)
    # Exact derivation: for L = B - 1, w_seg(B) = w_seg + (B - 2); p_seg(B) = p_seg / (1 - 0.5*(B-2)*p_seg)
    B = full["ref_median_B"]
    full["w_seg_ploidy_oracle"] = full["w_seg"] + (B - 2.0)
    denom_p = 1.0 - 0.5 * (B - 2.0) * full["p_seg"]
    full["p_seg_ploidy_oracle"] = np.where(denom_p > 0.05, full["p_seg"] / denom_p, np.nan)
    # Discrete WGD-only adjustment (B_wgd = 2 if WGD==0 else 4 — tests binary WGD status alone!)
    B_wgd = np.where(full["ref_wgd"] >= 1, 4.0, np.where(full["ref_wgd"] == 0, 2.0, np.nan))
    full["w_seg_wgd_binary"] = full["w_seg"] + (B_wgd - 2.0)

    out_pq = WORK_DIR / "pancancer_3platform_dataset.parquet"
    full.to_parquet(out_pq, index=False)

    print("\n" + "=" * 72, flush=True)
    print(f"SAVED UNIFIED DATASET: {out_pq}", flush=True)
    for coh, g in full.groupby("cohort", sort=False):
        p1 = g[g["is_primary_patient_driver"]]
        print(
            f"  {coh:18s} | total_rows={len(g):6,d} | unique_patients={len(p1):5,d} | "
            f"LOH_1perPt={int(p1['y_loh'].sum()):4,d} ({100*p1['y_loh'].mean():4.1f}%) | "
            f"w_seg_avail={int(p1['w_seg'].notna().sum()):5,d} | "
            f"cancers={g['cancer_type'].nunique():2d} | genes={g['gene'].nunique():2d}",
            flush=True,
        )
    print("=" * 72, flush=True)


if __name__ == "__main__":
    main()
