> **Chronology Note:** This file preserves the original locally timestamped analysis plan written on 2026-12-15 prior to downloading TCGA PanCanAtlas and CPTAC-3 files (no external immutable third-party registry was used). All six subsequent modifications to ML feature scaling, endpoint framing, tie-break disclosure, cancer-type denominators, and direct `B = 4` copy-state validation are logged in [`../PROTOCOL_AMENDMENTS.md`](../PROTOCOL_AMENDMENTS.md).

# Local Analysis Plan: Pan-Cancer Multi-Platform Adversarial Validation of `seg-vaf-loh`

**Original Local Plan Date:** 2026-12-15  
**Core Scientific Question:** How accurately, and under what exact mathematical and empirical boundaries, can somatic mutation variant allele fraction (VAF) combined with continuous relative copy-number segmentation (`.seg`) rank caller-defined loss of heterozygosity (LOH) without downstream germline B-allele frequency (BAF) columns or raw BAMs across diverse cancer types, gene classes, and sequencing assays?

---

## 1. Planned Cohorts & Sources

| Cohort | Planned `.seg` & MAF Input | Allele-Specific Reference Caller | Role |
|---|---|---|---|
| **TCGA PanCanAtlas** | Affymetrix SNP6 CBS (`broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg`) + MC3 WES MAF | **ABSOLUTE** | Pan-cancer discovery & LOCO CV |
| **NCI GDC CPTAC-3** | WGS/WES `GATK4 CNV` `.seg` + GDC open `Aliquot Ensemble` MAF (exact tumor-aliquot triples) | **AscatNGS** | Multi-organ replication & cross-cohort transfer |
| **MSK-IMPACT NSCLC** | GENIE 20.0 clinical `.seg` + MAF across 4 panel versions (`IMPACT341/410/468/505`) | **FACETS** | Targeted FFPE panel evaluation & transfer |

## 2. Planned Eligibility & Deduplication Rules
1. Exact specimen linkage within each cohort (one tumor per patient; exact tumor-aliquot triples in CPTAC-3).
2. 35 selected genes (15 oncogene-class: `KRAS`, `PIK3CA`, `BRAF`, `NRAS`, `EGFR`, `IDH1`, `CTNNB1`, `ERBB2`, `MET`, `HRAS`, `KIT`, `FGFR3`, `AKT1`, `ALK`, `GNAS`; 20 TSG-class: `TP53`, `PTEN`, `APC`, `RB1`, `VHL`, `STK11`, `KEAP1`, `NF1`, `CDKN2A`, `ARID1A`, `BAP1`, `BRCA1`, `BRCA2`, `SMAD4`, `FBXW7`, `ATM`, `PBRM1`, `SETD2`, `KMT2D`, `NOTCH1`).
3. Autosomal nonsynonymous coding/splice variants (`t_depth >= 20`, `0 < VAF <= 1`).
4. 1-per-patient primary deduplication (see Amendment A4 for exact tie-break and 20-draw / patient-clustered sensitivity).

## 3. Planned Reference Endpoints & Estimators
- **E1 (Primary):** Caller-defined minor-allele LOH (`n_minor == 0`).
- **E2 (Secondary exploratory — later demoted to circularity audit in Amendment A2):** Composite `n_minor == 0` and VAF-derived `W* <= 0.50`.
- **E3 (Descriptive stratification — reframed in Amendment A3):** Gene-class stratification (TSG-class vs. oncogene-class).
- **Estimators:** Zero-training `wt_loss_sig`, conditional `w_seg`, ploidy-adjusted `w_seg_ploidy(B)`, raw VAF, raw `.seg Delta log2`, naive rule, and supervised ML (`LogReg`, `PolyLogReg`, `HGB-Seg` — see Amendment A1 for log2 scaling, 11-feature expansion, frozen-feature control, and post hoc gene-matched training restrictions).
