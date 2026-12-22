---
title: 'DRAFT — seg-vaf-loh: Exploratory summary-data allelic-imbalance screening and input-scale QC from continuous copy-number segments and somatic variant allele fractions'
tags:
  - Python
  - cancer genomics
  - loss of heterozygosity
  - allelic imbalance
  - copy number variation
  - bioinformatics
authors:
  - name: Charles Herndon
    affiliation: 1
affiliations:
  - name: Department of Pathology, University of California, San Francisco, San Francisco, CA, USA
    index: 1
date: 21 December 2026
bibliography: paper.bib
---

> **DRAFT STATUS:** This software manuscript draft is maintained in-repository for future submission once the package satisfies Journal of Open Source Software (JOSS) eligibility requirements (including ≥6 months of sustained public development history and demonstrated independent research adoption).

# Summary

Dedicated allele-specific copy-number callers such as FACETS [@Shen2016], ABSOLUTE [@Carter2012], ASCAT [@VanLoo2010], and PureCN [@Riester2016] jointly model read depth and germline heterozygous SNP B-allele frequencies (BAFs) to resolve integer allele-specific copy states. However, many large public clinico-genomic repositories—including AACR Project GENIE [@AACR2017] and cBioPortal [@Cerami2012]—commonly distribute summary-level continuous copy-number segments (`.seg`) and somatic mutation allele fractions without aligned BAMs or germline BAF tracks.

`seg-vaf-loh` (`v0.4.3`) is an open-source, MIT-licensed Python package and CLI that provides interpretable, training-free summary-data allelic-imbalance screening scores, abstention-guarded heuristics, and input-scale QC guardrails from continuous `.seg` files and target somatic VAFs:

1. **`wt_loss_sig` and screening strata**: $S_{\mathrm{wt}} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = p(B - W)/D(B)$, requiring zero trained parameters and no deletion step, paired with `allelic_imbalance_screen_flag` ($S_{\mathrm{wt}} \ge 0.60$), `high_imbalance_vaf_flag` ($S_{\mathrm{wt}} \ge 0.75$ and $\mathrm{VAF} \ge 0.75$), `segment_gain_flag` ($\Delta\log_2 \ge +0.15$), and summary-only `imbalance_screen_stratum` labels (never claiming physical `2:0` CN-LOH or complete $W = 0$ loss).
2. **`p_seg` and `w_seg` (strict diploid unit-step domain & abstention)**: Using default `loss_step_bounds=(-1.00, -0.15)` (matching the exact physical range of a diploid $2 \to 1$ loss for $p \in (0, 1]$), `v0.4.3` emits unclipped `p_seg_raw`, `p_seg_status`, and `w_seg_status`, and abstains (`NaN`) under `abstain_if_p_seg_gt_one=True` whenever `p_seg_raw > 1.0` (e.g., homozygous $2 \to 0$ or multi-copy WGD steps) rather than capping at $1.0$ and emitting distorted wild-type copy estimates.
3. **`w_seg_ploidy` & `p_seg_ploidy` (strict ploidy-domain abstention)**: When an optional autosomal baseline $B$ (`--ploidy-col`) is supplied, `w_seg_ploidy` and `exploratory_wseg_ploidy_flag` explicitly abstain (`NaN`, tracked via `w_seg_ploidy_status`) whenever `p_seg_ploidy_status != "valid"` (`gt_1`, `denom_le_0.05`, or `abstain_exceeds_diploid_unit_limit`).
4. **Input-scale and MAF QC guardrails (`audit_seg_scale`, `--check-seg-qc`, `zero_vaf_flag`)**: Automated pre-scoring `.seg` scale auditing catches discrete integer-coded `.seg` tables, shifted non-log2 baselines, strictly non-negative files, and compressed profiles, while `zero_vaf_flag` (`allow_zero_vaf=False` by default) blocks silent deletion-only scoring on `vaf == 0.0` MAF indels.

# Statement of Need and State of the Field

The underlying clonal copy-ratio/VAF mixture equations and adjacent zygosity components are well-established prior art: ABSOLUTE [@Carter2012] formalized the somatic copy-ratio and VAF mixture identities and purity/ploidy non-identifiability; Castle et al. [@Castle2014] jointly inferred allele-specific mutant and wild-type DNA copies from exome depth and VAF; PureCN [@Riester2016], SGZ [@Sun2018], and LOHGIC [@Khiabanian2018] modeled somatic/germline zygosity and LOH in targeted panels; Bielski et al. [@Bielski2018] established widespread selection for oncogenic mutant allele imbalance across cancers using allele-specific FACETS models; Siegmund et al. [@Siegmund2022] applied the diploid one-copy deletion-step purity formula $p = 2(1 - 2^{\Delta\log_2})$; and ZygosityPredictor [@Rheinnecker2024] explicitly computes remaining wild-type copies ($W = C - M$, cutoff $0.5$) from supplied purity, copy number, and LOH calls.

`seg-vaf-loh` does not replace full allele-specific callers or trained classifiers when raw BAMs, germline BAFs, or labeled cohorts are available. Instead, it serves as a lightweight, auditable **summary-data screening and QC audit tool** for streaming GENIE, cBioPortal, and native GDC (`GDC_Aliquot` / `GDC_Aliquot_ID`) `.seg` + MAF tables with explicit non-identifiability diagnostics and domain-enforced abstention.

# Software Design, Calibration, and Honest Limitations

`seg-vaf-loh` depends only on `numpy` and `pandas` (Python `>=3.10`), ships with GitHub Actions CI and 28 automated unit/regression tests covering Proposition 2's integer observational-equivalence counterexample, homozygous-deletion and multi-copy WGD abstention, WGD `3:1`/`4:1` screening crossings, all four `.seg` scale QC failure modes, column-collision guards, and strict `csv.reader` checks across every shipped benchmark CSV. Across `29` public cBioPortal and GENIE cohorts (`benchmarks/v0.4.3/`), `audit_seg_scale()` passed `25/29` continuous $\log_2$ sources and flagged all `4` malformed inputs (`luad_oncosg_2020`, `pediatric_dkfz_2017`, `mixed_allen_2018`, and GENIE `UHN`).

Three empirical benchmarks establish clear scientific boundaries on what `seg-vaf-loh` can and cannot claim:

1. **WGD `3:1` / `4:1` non-identifiability and state-stratified calibration (`benchmarks/v0.4.3/`):** Analytically, at tetraploid baseline $B = 4$ with one retained wild-type copy ($W = 1$: `3:1`, `4:1`, or a local balanced `1:1`), ideal $S_{\mathrm{wt}} = 3p / (2 + 2p)$ crosses `0.60` at $p = 2/3$ and reaches `0.75` at $p = 1.0$. Empirically, `allelic_imbalance_screen_flag` ($S_{\mathrm{wt}} \ge 0.60$) flags retained-minor WGD `3:1` / `4:1` controls at **`2.37%` / `1.93%`** in MSK-50K FACETS (`87/3,669` and `20/1,035`), **`10.37%` / `16.36%`** in the TCGA ABSOLUTE 35-gene panel (`17/164` and `9/55`), and **`3.73%` / `4.79%`** in TCGA synonymous exome controls (`34/912` and `14/292`). Thus `seg-vaf-loh` is an allelic-imbalance screen, not a physical $W = 0$ diagnostic.
2. **Held-out 25-unseen-gene comparator benchmark (`18,608` blind-scored records) and 3-platform validation (`N = 10,428`):** Across the initial 35-gene 3-platform benchmark (`TCGA` `N = 6,485`, `CPTAC-3` `N = 1,425`, `MSK` `N = 2,518`), `wt_loss_sig` achieved E1 ROC AUCs of `0.843`, `0.914`, and `0.849`, while direct segment overlap in $B = 4$ tumors showed two-copy `L = 2` steps break unit-step adjustment (`1/94` TCGA and `1/74` CPTAC-3 sensitivity). Crucially, on subsequent untuned, gene-disjoint splits across `25` unseen autosomal genes (`MSK-50K`, `TCGA`, `CPTAC-3`), `wt_loss_sig` **trailed the zero-parameter baseline `VAF - seg_dlog2`** on both unadjusted ROC AUC (`-0.024` to `-0.040`) and continuous purity-adjusted Janes–Pepe `AAUC` (`-0.014` to `-0.023`), and trailed frozen cross-platform `PolyLogReg` (`0.829–0.885` unadjusted AUC). On step-positive tumors, `-w_seg` reduced retained-control purity correlation (`Spearman rho` `+0.08` to `+0.11` vs. `+0.39` to `+0.52` for `wt_loss_sig`) at the cost of `16%–47%` missing-step coverage, lower Average Precision (`-0.055` to `-0.164` AP), and `31.3%–39.5%` FPR in `WGD >= 1` tumors.
3. **Operational pitfalls:** Controlled within-gene / copy-number / purity analyses against truncating nonsense SNVs (`MSK-50K`) demonstrated length-dependent VAF attenuation in indels—reaching **`-5.0 pp` VAF** (`P = 0.00056`) and **`-9.7 pp` `w_seg <= 0.50` sensitivity** (`86.1%` to `76.4%`) for `>=10 bp` indels. Separately, exponential scaling of $R_{\mathrm{seg}} = 2^{\Delta\log_2}$ means a single extreme amplicon (`extreme_r_flag = True`) can dominate parametric downstream regression (inverting raw CPTAC-3 logistic CV AUC from `0.857` to `0.575`), requiring callers to filter `extreme_r_flag` or winsorize scores before regression modeling.

# AI Usage Disclosure

AI coding and statistical auditing assistants (Antigravity and Codex) assisted with software testing, adversarial red-team auditing, benchmark script engineering, and manuscript drafting under direct author direction and independent numerical verification.

# References
