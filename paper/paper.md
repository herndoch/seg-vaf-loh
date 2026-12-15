---
title: 'seg-vaf-loh: Exploratory pan-cancer summary-data LOH ranking from continuous copy-number segments and somatic variant allele fractions'
tags:
  - Python
  - cancer genomics
  - loss of heterozygosity
  - copy number variation
  - bioinformatics
  - clinical sequencing
authors:
  - name: Charles Herndon
    affiliation: 1
affiliations:
  - name: Department of Pathology, University of California, San Francisco, San Francisco, CA, USA
    index: 1
date: 15 December 2026
bibliography: paper.bib
---

# Summary

Allele-specific copy-number inference callers such as FACETS [@Shen2016], ABSOLUTE [@Carter2012], and ASCAT [@VanLoo2010] require aligned BAM/CRAM files or germline heterozygous SNP B-allele frequencies (BAFs). Yet the largest real-world clinical oncology repositories—including AACR Project GENIE [@AACR2017] and cBioPortal [@Cerami2012]—distribute only summary-level continuous copy-number segments (`.seg`) and somatic mutation allele fractions (MAF/VAF) to protect patient genomic privacy. Discrete gene-level copy-number calls (`CNA = 0`) routinely conceal copy-neutral loss of heterozygosity (CN-LOH) and gained LOH.

`seg-vaf-loh` is a lightweight, zero-training Python package and CLI that combines autosomal-median-recentered `.seg` copy ratios ($R_{\mathrm{seg}}$) with target somatic variant allele fractions ($\mathrm{VAF}$) to compute:

1. **`wt_loss_sig`** (primary portable ranking score): $\mathrm{wt\_loss\_sig} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = p(B - W)/D(B)$, where total local copy number ($C = M + W$) and mutant copy number ($M$) cancel identically under a clonal mixture model with tumor purity $p$, autosomal modal copy number $B$, remaining wild-type copies $W$, and mixed dosage $D(x) = 2(1 - p) + px$.
2. **`w_seg`** (conditional diploid-referenced heuristic): $w_{\mathrm{seg}} = 2 - 2\cdot\mathrm{wt\_loss\_sig}/p_{\mathrm{seg}}$, scaled by a $\ge 5\,\mathrm{Mb}$ downward deletion step ($\Delta\log_2 \in [-0.75, -0.15]$) from the same `.seg` file.
3. **`w_seg_ploidy`** and **`p_seg_ploidy`** (optional `v0.3.0` ploidy-adjusted mode via `--ploidy-col`): exact single-step adjustment $w_{\mathrm{seg}}(B) = w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}(B) = p_{\mathrm{seg}}/[1 - \frac{B-2}{2}p_{\mathrm{seg}}]$ when external modal ploidy $B$ is available.

# Statement of Need

While established purity/ploidy and somatic zygosity frameworks—including ABSOLUTE [@Carter2012], PureCN [@Riester2016], SGZ [@Sun2018], and LOHGIC [@LOHGIC2018]—already formalize the underlying VAF–copy-number mixture equations, they require raw read counts across germline SNPs, matched normal baselines, or dedicated panel-specific calibration models. Researchers analyzing de-identified cBioPortal, GENIE, or GDC summary tables lack a transparent, streaming, unit-tested implementation that quantifies both where summary-data LOH ranking succeeds and where ploidy, whole-genome doubling (WGD), subclonality, and calibration transfer break down.

# Pan-Cancer Validation and Audited Boundaries

`seg-vaf-loh` was evaluated across **10,428 unique patients (21,396 canonical driver mutations across 15 oncogenes and 20 tumor suppressors)** spanning three independent platforms and three allele-specific reference callers:

- **TCGA PanCanAtlas (`N = 6,485` patients, 32 cancer types):** strictly BAF-free total-intensity Affymetrix SNP6 CBS `.seg` + MC3 MAF vs. ABSOLUTE (`wt_loss_sig` ROC AUC `0.843`, $+0.148$ over raw VAF; outperforms raw VAF in `28/28` cancer types with $\ge 20$ patients).
- **NCI GDC CPTAC-3 (`N = 1,425` exact tumor-aliquot triples, 21 organ sites):** WGS/WES `GATK4 CNV` `.seg` + Ensemble MAF vs. AscatNGS (`wt_loss_sig` ROC AUC `0.914`, AP `0.879`; $+0.127$ over raw VAF, $+0.121$ over raw `.seg`, $+0.028$ over matched `w_seg`).
- **MSK-IMPACT Clinical FFPE (`N = 2,518` NSCLC tumors, 4 targeted assays):** GENIE 20.0 clinical `.seg` + MAF vs. FACETS (`wt_loss_sig` ROC AUC `0.849`, `w_seg` `0.883`; rescues diploid `B = 2` 2-copy CN-LOH at AUC `0.898` where raw `.seg` is `0.512`).

Adversarial stress testing established three essential guardrails built into the software and documentation:

1. **Sequence-specific wild-type depletion vs. chromosomal LOH:** Because `wt_loss_sig` directly tracks wild-type copy loss ($B - W$), late/post-duplication oncogene mutations that retain wild-type copies on LOH segments (`37.4%` in TCGA oncogenes vs. `20.7%` in TSGs) yield much higher discrimination against true sequence-specific WT absence ($W^* \le 0.50$: AUC `0.911` TCGA oncogenes; `0.909` CPTAC-3 oncogenes; `BRAF 0.970`, `PIK3CA 0.937`).
2. **Exact WGD bias and `(B, L)` joint unidentifiability:** Across all three platforms, unadjusted $w_{\mathrm{seg}}$ obeys $w_{\mathrm{seg}} - W = 2 - B$ for single-copy steps ($L = B - 1$), inflating prevalence calls by `+12.1` to `+14.7 pp`. Supplying autosomal median $B$ collapses mean WGD bias to `~0.0` copies (`+0.01`, `−0.11`, `+0.01`) and halves FPR, yet `12–26%` of tetraploid ($B = 4$) tumors harbor pre-WGD two-copy `4 → 2` steps where single-step adjustment loses sensitivity (`0–1.3%`), demonstrating fundamental `(B, L)` unidentifiability without BAF.
3. **Zero-shot cross-platform robustness vs. within-platform ML:** Gradient-boosted models using 11 `.seg` + VAF features reach AUC `0.946` in TCGA leave-one-cancer-type-out CV, but degrade to `0.820–0.821` under zero-shot transfer to clinical FFPE MSK-IMPACT panels, where zero-training `wt_loss_sig` (`0.849`) and `w_seg` (`0.883`) remain superior.

# References
