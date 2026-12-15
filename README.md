# seg-vaf-loh

**BAF-free, BAM-free locus-level Loss of Heterozygosity (LOH) inference from summary clinical `.seg` and MAF tables.**

![seg-vaf-loh Graphical Abstract](docs/seg_vaf_loh_graphical_abstract.png)

Public cancer genomic portals (e.g., cBioPortal, AACR Project GENIE) and routine clinical sequencing exports typically omit raw BAM alignments, germline heterozygous SNP B-allele frequency (BAF) tracks, and tumor purity estimates—providing only somatic mutation VAFs and total copy-number segments (`.seg`). Discrete copy-number calls (`CNA = 0`) routinely conceal copy-neutral LOH (`2:0`), hemizygous loss (`1:0`), and gained-LOH (`≥3:0`).

`seg-vaf-loh` implements two **zero-training, germline-SNP–immune** physics estimators that recover driver-locus LOH—including copy-neutral LOH and gained-LOH—directly from summary `.seg` + somatic VAF files without matched normals, BAMs, or BAFs.

---

## Mathematical Basis

For a clonal somatic variant in a tumor of purity $p$ admixed with diploid normal cells (copy number $2$), with local tumor total copy number $C_T = M + W$ ($M$ mutant copies, $W$ wild-type copies), the diploid-recentered segment copy ratio $R_{\text{seg}} = 2^{\Delta \log_2}$ and observed somatic VAF satisfy:

$$R_{\text{seg}} = \frac{p C_T + 2(1 - p)}{2}, \qquad \text{VAF} = \frac{p M}{p C_T + 2(1 - p)} = \frac{p M}{2 R_{\text{seg}}}$$

Multiplying $R_{\text{seg}}$ by the reference allele fraction $(1 - \text{VAF})$ cancels total copy number $C_T$ and mutant copy number $M$ identically:

$$R_{\text{seg}}(1 - \text{VAF}) = \frac{p W + 2(1 - p)}{2} = 1 - p\!\left(1 - \frac{W}{2}\right)$$

This yields two closed-form statistics requiring **no BAF tracks and no non-target panel SNVs**:

1. **Zero-purity wild-type loss signal (`wt_loss_sig`)** — 100% sample coverage whenever `.seg` exists:
   $$\text{wt\_loss\_sig} = 1 - R_{\text{seg}}(1 - \text{VAF}) = p\!\left(1 - \frac{W}{2}\right)$$
   - **True LOH ($W = 0$: `1:0`, `2:0` CN-LOH, `≥3:0` gained-LOH):** $\text{wt\_loss\_sig} = +p$
   - **Retained 1 wild-type copy ($W = 1$: `1:1`, `2:1`, `≥3:1`):** $\text{wt\_loss\_sig} = +0.5p$
   - **Retained 2 wild-type copies ($W = 2$: `2:2` WGD):** $\text{wt\_loss\_sig} = 0$

2. **Estimated remaining wild-type copy number (`w_seg`)** — using genome-wide hemizygous deletion steps ($\ge 5\text{ Mb}$, $-0.75 \le \Delta\log_2 \le -0.15$) in the same `.seg` file to estimate tumor purity $p_{\text{seg}} = \text{clip}\!\left(2(1 - 2^{\Delta\log_{2,\text{loss}}}),\, 0.12,\, 0.90\right)$:
   $$w_{\text{seg}} = 2 - \frac{2 \cdot \text{wt\_loss\_sig}}{p_{\text{seg}}}$$
   A pre-frozen threshold of **`w_seg <= 0.50`** (midway between $W = 0$ and $W = 1$) calls probable locus LOH.

*(An optional `strip_germline_band()` utility is also provided for S1 heterozygous/homozygous VAF-band filtering of tumor-only panel anchors; however, empirical validation shows `.seg`-only `wt_loss_sig` and `w_seg` outperform panel-SNV purity denominators—especially in low-TMB tumors.)*

---

## Held-Out Germline-BAF Validation (`N = 3,044` Real Tumors, Zero Retraining)

Both estimators were evaluated strictly out-of-sample (frozen equations, zero retraining, zero BAF/BAM inputs) against held-out paired tumor–normal allele-specific ground truth across two independent public NSCLC benchmarks (`benchmarks/benchmark_summary_zero_phi.csv`):

| Held-Out Validation Cohort | Ground Truth | Naive (`CNA<0` / `VAF≥0.55`) | Raw VAF | Panel Anchor (No `.seg`) | `.seg log₂` Alone | **`wt_loss_sig`** *(zero purity)* | **`w_seg <= 0.50`** *(`.seg` loss-step)* |
|---|---|---:|---:|---:|---:|---:|---:|
| **Real Clinical FFPE Targeted Panels** (`MSK-IMPACT` `data_cna_hg19.seg` + MAF; `N = 2,518`, `487` LOH across 3 drivers) | `FACETS` (`nMinor = 0`) | 0.574 | 0.713 | 0.657 | 0.655 | **0.849** (`n=2,518`) | **0.883** (`n=1,880`; PR `0.705`, Sens `83.9%`, Spec `78.8%`) |
| **Independent WES/WGS** (`NCI GDC ALCHEMIST + CPTAC-3` `GATK4 CNV` `.seg` + `IMPACT468` footprint; `N = 526`, `39` LOH) | `ascatNgs` (`nMinor = 0`) | 0.537 | 0.764 | 0.655 | 0.736 | **0.895** (`n=526`) | **0.892** (`n=455`; PR `0.523`, Sens `81.6%`, Spec `86.3%`) |

Key clinical-panel audit findings:
- **Resolves concealed `CNA = 0` states:** Separates true **2-copy CN-LOH (`2:0`) vs. balanced diploid (`1:1`)** at **ROC AUC 0.878** (`n = 1,155` FFPE) and **≥3-copy gained-LOH vs. wild-type–retaining gain** at **ROC AUC 0.881** (`n = 913`, vs. raw VAF `0.757`).
- **Stable across clinical panel generations (zero retraining):** `MSK-IMPACT341` **0.914**, `410` **0.828**, `468` **0.870**, `505` **0.878**.
- **Why `.seg`-only beats panel-SNV purity anchors:** In low-TMB tumors, panel SNV quantiles underestimate tumor purity and inflate false-positive LOH calls (dropping FFPE AUC from `0.883` to `0.821` overall, and severely degrading low-TMB driver cohorts). Using `.seg`-only `wt_loss_sig` / `w_seg` avoids both low-TMB anchor bias and tumor-only germline SNP contamination.

---

## Installation & Quickstart

```bash
pip install git+https://github.com/herndoch/seg-vaf-loh.git
```

### Command Line (Streams Large `.seg` Files)

```bash
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets driver_mutations.tsv \
  --out driver_loh_scored.tsv \
  --w-thresh 0.50
```

`--targets` accepts standard cBioPortal/GENIE MAF column names (`Tumor_Sample_Barcode`, `Chromosome`, `Start_Position`, `vaf` or `t_alt_count` + `t_depth`/`t_ref_count`) as well as canonical `sample_id`, `chrom`, `pos`, `vaf`. Ensure `--seg` and `--targets` use the same genome build (`hg19` or `hg38`).

### Python API

```python
import pandas as pd
from seg_vaf_loh import extract_seg_features, compute_wt_loss_metrics

seg_df = pd.read_csv("data_cna_hg19.seg", sep="\t")
targets_df = pd.read_csv("driver_mutations.tsv", sep="\t")

features = extract_seg_features(seg_df, targets_df)
scored = compute_wt_loss_metrics(features, w_thresh=0.50)

print(scored[["sample_id", "R_seg", "p_seg", "wt_loss_sig", "w_seg", "loh_call_wseg"]].head())
```

---

## Limitations & Appropriate Use

- **Requires continuous `.seg` files:** Without continuous segment log₂ ratios, targeted-panel VAF inference plateaus around `AUC ~0.65` because `2:1` gains mimic `2:0` CN-LOH.
- **Low tumor purity (`<20–25%`):** Normal cell dilution shrinks `wt_loss_sig` toward zero and increases estimator variance (`low_purity_flag = True`).
- **Assumes clonal variants (`CCF ≈ 1`):** Subclonal mutations violate $M \ge 1$ and yield false-negative LOH calls.
- **Unphased DNA:** Summary `.seg` + VAF inference cannot physically phase the mutation onto the retained homolog; when raw BAMs and germline SNPs are available, use allele-specific callers (`FACETS`, `ASCAT`, `Sequenza`, or `PureCN`) directly.
- **Validation scope:** Current held-out validation covers canonical NSCLC driver loci (*MET*ex14, *KRAS*, *EGFR*); pan-cancer tumor-suppressor benchmarking is planned future work.

---

## Running Tests

```bash
python -m unittest discover -s tests -v
```

## License & Citation

Released under the [MIT License](LICENSE).  
If you use `seg-vaf-loh` in your research, please cite this repository (`https://github.com/herndoch/seg-vaf-loh`) and the companion manuscript in preparation (Herndon et al., UCSF, 2026).
