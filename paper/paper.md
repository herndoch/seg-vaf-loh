---
title: 'DRAFT — seg-vaf-loh: Exploratory summary-data LOH ranking from continuous copy-number segments and somatic variant allele fractions'
tags:
  - Python
  - cancer genomics
  - loss of heterozygosity
  - copy number variation
  - bioinformatics
authors:
  - name: Charles Herndon
    affiliation: 1
affiliations:
  - name: Department of Pathology, University of California, San Francisco, San Francisco, CA, USA
    index: 1
date: 15 December 2026
bibliography: paper.bib
---

> **DRAFT STATUS:** This software manuscript draft is maintained in-repository for future submission once the package satisfies Journal of Open Source Software (JOSS) eligibility requirements (including ≥6 months of sustained public development history and demonstrated independent research adoption).

# Summary

Dedicated allele-specific copy-number callers such as FACETS [@Shen2016], ABSOLUTE [@Carter2012], ASCAT [@VanLoo2010], and PureCN [@Riester2016] jointly model read depth and germline heterozygous SNP B-allele frequencies (BAFs) to resolve integer allele-specific copy states. However, many large public clinico-genomic repositories—including AACR Project GENIE [@AACR2017] and cBioPortal [@Cerami2012]—commonly distribute summary-level continuous copy-number segments (`.seg`) and somatic mutation allele fractions without aligned BAMs or germline BAF tracks.

`seg-vaf-loh` (`v0.4.1`) is an open-source, MIT-licensed Python package and CLI that computes training-free summary-data ranking scores for enriching caller-defined minor-allele loss of heterozygosity (LOH) from continuous `.seg` files and target somatic VAFs:

1. **`wt_loss_sig`** ($S_{\mathrm{wt}}$, primary portable ranking score): $S_{\mathrm{wt}} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = p(B - W)/D(B)$, requiring zero trained parameters, zero non-target panel SNVs, and no genomic deletion step.
2. **`w_seg`** (conditional step-scaled heuristic): $2 - 2\cdot S_{\mathrm{wt}}/p_{\mathrm{seg}} = 2 - (B - W)/(B - L)$ when a $\ge 5\,\mathrm{Mb}$ downward deletion step ($\Delta\log_2 \in [-0.75, -0.15]$) exists.
3. **`w_seg_ploidy` & `p_seg_ploidy`** (optional `--ploidy-col` unit-step adjustment): $w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}/[1 - \frac{B-2}{2}p_{\mathrm{seg}}]$ alongside unmasked diagnostic `p_seg_ploidy_raw` and `p_seg_ploidy_status`.

# Statement of Need and State of the Field

Prior statistical methods—including ABSOLUTE [@Carter2012], PureCN [@Riester2016], SGZ [@Sun2018], and LOHGIC [@Khiabanian2018]—established the clonal mixture relationships linking somatic VAF, purity, total copy number, and zygosity. `seg-vaf-loh` does not replace these tools when raw BAMs, germline SNPs, or panel-calibrated models exist; instead, it fills a practical engineering gap for streaming summary `.seg` + MAF tables (supporting GENIE, cBioPortal, and native GDC `GDC_Aliquot` / `GDC_Aliquot_ID` schemas) with strict input validation, zero-training ranking, and transparent documentation of exact ploidy and deletion-step failure modes.

# Software Design and Validation Summary

`seg-vaf-loh` is built on `numpy` and `pandas` (Python `>=3.10`), ships with GitHub Actions CI and 20 automated unit/regression tests (including an explicit integer observational-equivalence counterexample for joint `(B, L)` non-identifiability, metric-column alias collision guards across all entrypoints, and strict `csv.reader` row-width validation for every shipped benchmark CSV), and enforces guardrails against blank-ID joins, leading-zero stripping, float chromosome truncation, non-autosomal loci, column collisions, non-finite purities, and extreme focal amplicons.

Evaluated across `10,428` patients (`21,396` patient-gene rows across 35 selected genes) in TCGA PanCanAtlas (`N = 6,485`; ABSOLUTE), CPTAC-3 (`N = 1,425` exact tumor-aliquot triples; AscatNGS), and MSK-IMPACT (`N = 2,518` NSCLC three-gene cohort; FACETS), `wt_loss_sig` achieved E1 ROC AUCs of `0.843`, `0.914`, and `0.849`, improving on raw VAF in all three cohorts (`+0.148`, `+0.127`, `+0.133`) while showing a similar point estimate to pooled raw `.seg` in TCGA (`0.842`, with lower pooled AP `0.785` vs. `0.841`). Direct segment overlap in `B = 4` tumors established that observed two-copy `L = 2` steps break unit-step ploidy adjustment (`1/94` [`1.1%`] TCGA and `1/74` [`1.4%`] CPTAC-3 sensitivity vs. `134/180` [`74.4%`] and `28/35` [`80.0%`] at `L = 3`), while substituting the reference-observed drop recovers sensitivity at false-positive rates of `14.7%` (`21/143`) and `28.2%` (`20/71`), reinforcing that `seg-vaf-loh` is strictly an exploratory ranking tool rather than a clinical or prevalence caller.

# AI Usage Disclosure

AI coding and statistical auditing assistants (Antigravity and Codex) assisted with software testing, adversarial red-team auditing, benchmark script engineering, and manuscript drafting under direct author direction and independent numerical verification.

# References
