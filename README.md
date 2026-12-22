# `seg-vaf-loh` (`v0.4.3`)

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Exploratory summary-data allelic-imbalance screening scores and input-scale QC from continuous `.seg` copy-number files and somatic mutation VAFs — no raw BAMs or germline BAF inputs required.**

[Visual Intuition Guide](docs/INTUITION.md) · [Interactive Explainer](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html) · [6-Module Proof Workbench](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/proof_workbench.html) · [Audited Benchmarks](docs/BENCHMARKS.md) · [`v0.4.3` Calibration & Stress Bundle](benchmarks/v0.4.3/CALIBRATION_AND_STRESS_V043_SUMMARY_20261221.md)

---

## Scope & Honest Framing (`v0.4.3`)

`seg-vaf-loh` computes the exact summary-data score:

$$
\mathrm{wt\_loss\_sig} = 1 - R_{\mathrm{seg}}\,(1 - \mathrm{VAF}) = \frac{p\,(B - W)}{2(1 - p) + pB}
$$

where $p$ is cellular tumor purity, $B$ is the autosomal copy-number baseline, $W$ is the local wild-type copy count, and mutant amplification ($M$) cancels identically at fixed $(B, W, p)$.

- **What `seg-vaf-loh` IS:** An interpretable, training-free **summary-data screening and QC audit tool** (`.seg` + somatic VAF, zero BAM / zero germline BAF) for exploring allelic imbalance and catching malformed public copy-number / MAF inputs when allele-specific callers (FACETS, ASCAT, ABSOLUTE, PureCN) cannot be run.
- **What `seg-vaf-loh` is NOT:**
  - **NOT an optimal ML classifier:** On held-out, gene-disjoint (`25` unseen autosomal genes) evaluations across MSK-50K, TCGA, and CPTAC-3 (`18,608` blind-scored records), `wt_loss_sig` **loses to zero-parameter `VAF - seg_dlog2`** (unadjusted ROC AUC `−0.024` to `−0.040`; purity-adjusted Janes–Pepe `AAUC` `−0.014` to `−0.023`) and to frozen cross-platform `PolyLogReg`. Meanwhile, `-w_seg` trades `16%–47%` missing-step coverage, lower Average Precision (`−0.055` to `−0.164` AP), and elevated WGD FPR (`31.3%–39.5%`) for reduced control purity drift.
  - **NOT a physical complete-WT-loss ($W = 0$) diagnostic or copy-state caller:** At tetraploid baseline $B = 4$ with one retained wild-type copy ($W = 1$, e.g., `3:1`, `4:1`, or a local balanced `1:1` in a $B = 4$ genome), ideal $\mathrm{wt\_loss\_sig} = 3p / (2 + 2p)$ crosses `0.60` at $p = 2/3$ and reaches `0.75` at $p = 1.0$.
  - **NOT a universal sub-1% physical FPR classifier:** Empirical state-stratified calibration of `allelic_imbalance_screen_flag` (`wt_loss_sig >= 0.60`) on WGD retained-minor controls reaches **`2.37%` (`3:1`) / `1.93%` (`4:1`)** in MSK-50K FACETS, **`10.37%` (`3:1`) / `16.36%` (`4:1`)** in TCGA ABSOLUTE (35-gene panel), and **`3.73%` (`3:1`) / `4.79%` (`4:1`)** in TCGA synonymous controls (`33.2%` [`80/241`] of TCGA oncogene-panel positives retain a modal minor allele).
  - **Abstains instead of emitting distorted numeric $W$ estimates** whenever a deletion step exceeds the diploid unit-loss limit (`loss_step_bounds=(-1.00, -0.15)`, `abstain_if_p_seg_gt_one=True` when `p_seg_raw > 1.0`) or violates the general-ploidy unit-step domain (`w_seg_ploidy` abstains to `NaN` whenever `p_seg_ploidy_status != "valid"`).

---

## Quickstart

```bash
pip install "git+https://github.com/herndoch/seg-vaf-loh.git@v0.4.3"
```

```bash
# CLI (supports GENIE, cBioPortal, and native GDC .seg files; --check-seg-qc audits scale first)
seg-vaf-loh --seg data_cna_hg19.seg --targets target_mutations.tsv --out scored_imbalance.tsv --check-seg-qc
```

```python
from seg_vaf_loh import audit_seg_scale, score_dataframe

qc = audit_seg_scale(seg_df)
assert qc["qc_pass"], f"Invalid .seg scale: {qc['qc_status']}"
scored = score_dataframe(targets_df, seg_df, ploidy_col=None)
```

---

## Key Outputs (`v0.4.3`)

| Column | Role & Honest Interpretation |
|---|---|
| `wt_loss_sig` | Primary continuous allelic-imbalance ranking score (`1 - R_seg * (1 - VAF)`). |
| `allelic_imbalance_screen_flag` | Screening proxy (`wt_loss_sig >= 0.60`, `~extreme_r_flag`). Enriches for LOH; crossed by WGD `3:1`/`4:1` retained-WT loci at high purity (`p >= 2/3`). |
| `high_imbalance_vaf_flag` | Stricter screening proxy (`wt_loss_sig >= 0.75 & VAF >= 0.75`, `~extreme_r_flag`). Still reachable by pure `B = 4` `3:1`/`4:1` loci (`p = 1.0`). |
| `segment_gain_flag` | Flags focal/regional copy-gain segments (`seg_dlog2 >= +0.15`). |
| `imbalance_screen_stratum` | Strictly summary-data score & segment stratum (`high_imbalance_loss_seg`, `high_imbalance_near_neutral_seg`, `high_imbalance_gain_seg`, `below_screen_gain_seg`, `below_screen_threshold`, `unscored`) — does NOT claim physical `2:0` CN-LOH. |
| `p_seg`, `p_seg_raw`, `p_seg_status` | Diploid unit-loss step proxy (`default loss_step_bounds=(-1.00, -0.15)`); abstains (`NaN`, `abstain_exceeds_diploid_unit_limit`) if `p_seg_raw > 1.0` (`abstain_if_p_seg_gt_one=True`). |
| `w_seg`, `w_seg_status` | Conditional diploid-referenced heuristic; abstains when `p_seg` is missing or exceeds the diploid unit limit; structurally biased by `2 - B` in aneuploid genomes. |
| `w_seg_ploidy`, `w_seg_ploidy_status` | Optional unit-step adjustment when external baseline `B` is supplied; **abstains (`NaN`)** whenever `p_seg_ploidy_status != "valid"` (`gt_1`, `denom_le_0.05`, or `abstain_exceeds_diploid_unit_limit`). |
| `zero_vaf_flag` | Flags and blocks `vaf == 0.0` MAF indel artifacts by default (`allow_zero_vaf=False`). |
| `extreme_r_flag` | Flags extreme focal amplicons (`R_seg > 10`) that exert massive exponential leverage in downstream regression. |

---

## Calibration, Held-Out Comparisons & Known Failure Modes

1. **Real-world public `.seg` / MAF ingestion failures (`audit_seg_scale` + `zero_vaf_flag`):**
   - Across `29` real public cBioPortal and GENIE cohorts ([`benchmarks/v0.4.3/table2_v043_audit_seg_scale_real_cohorts.csv`](benchmarks/v0.4.3/table2_v043_audit_seg_scale_real_cohorts.csv)), `audit_seg_scale()` passes `25/29` continuous log2 sources and fails `4` malformed inputs: discrete integer-coded `.seg` (`luad_oncosg_2020`, `pediatric_dkfz_2017` → `fail_discrete_coded_seg`), shifted non-log2 baselines (GENIE `UHN` median `+1.585` → `fail_non_log2_baseline_shift`), and strictly non-negative `.seg` tables (`mixed_allen_2018` min `+0.0001` → `fail_non_negative_or_no_losses`).
   - Zero-VAF genomic indels (e.g., `prad_su2c_2019` `76/81` indels with `t_alt_count = 0`) are quarantined by `zero_vaf_flag` (`wt_loss_sig = NaN`, `imbalance_screen_stratum = "unscored"`).
2. **WGD- & copy-state-stratified calibration (`allelic_imbalance_screen_flag`, `wt_loss_sig >= 0.60`):**
   - Full table in [`benchmarks/v0.4.3/table4_v043_state_stratified_calibration.csv`](benchmarks/v0.4.3/table4_v043_state_stratified_calibration.csv) and [`Figure_Methods_v043_Calibration_NonIdentifiability_and_Abstention.png`](benchmarks/v0.4.3/Figure_Methods_v043_Calibration_NonIdentifiability_and_Abstention.png):
     - **MSK-50K FACETS (QC-passing):** all minor-positive `0.41%`, balanced `1:1` `0.29%`, WGD `3:1` **`2.37%`** (`87/3,669`), WGD `4:1` **`1.93%`** (`20/1,035`); `5.79%` of positive flags support retained WT.
     - **TCGA ABSOLUTE (35-gene panel):** all minor-positive `2.78%`, balanced `1:1` `2.14%`, WGD `3:1` **`10.37%`** (`17/164`), WGD `4:1` **`16.36%`** (`9/55`); `10.47%` of positive flags support retained WT (`33.2%` [`80/241`] of oncogene-panel positives retain a modal minor allele).
     - **TCGA ABSOLUTE (synonymous exome controls):** all minor-positive `0.89%`, balanced `1:1` `0.50%`, WGD `3:1` **`3.73%`** (`34/912`), WGD `4:1` **`4.79%`** (`14/292`).
3. **Held-out 25-unseen-gene comparator benchmark (`18,608` blind-scored records; MSK-50K, TCGA, CPTAC-3):**
   - **`wt_loss_sig` vs. simple & ML baselines:** On untuned, gene-disjoint splits (`25` unseen autosomal genes), `wt_loss_sig` **loses to zero-parameter `VAF - seg_dlog2`** on unadjusted ROC AUC (`−0.024` to `−0.040`: `0.806 vs 0.846` MSK `H1a`, `0.786 vs 0.821` MSK `H1b`, `0.810 vs 0.847` TCGA `H2`, `0.807 vs 0.831` CPTAC-3 `H3b`) AND on continuous purity-adjusted Janes–Pepe `AAUC` (`−0.014` to `−0.023`), and trails frozen cross-platform `PolyLogReg` (`0.829–0.885` unadjusted; `0.855–0.914` `AAUC`).
   - **`-w_seg` purity vs. coverage/AP/WGD trade-off:** Dividing by `p_seg` reduces retained-control purity correlation (`Spearman rho` `+0.08` to `+0.11` vs. `+0.39` to `+0.52` for `wt_loss_sig`), but leaves **`16%–47%`** of tumors unscorable (step-absent), yields **lower Average Precision (`−0.055` to `−0.164` AP)** than `Raw .seg`, `VAF - seg_dlog2`, and `PolyLogReg`, and inflates `WGD >= 1` FPR to **`31.3%–39.5%`**.
4. **Operational pitfalls:**
   - **Long-indel (`>=10 bp`) VAF attenuation:** Controlling for gene, `total_cn`, and purity against truncating nonsense SNVs (`MSK-50K H1b`), indels show monotonic length-dependent VAF attenuation (`<=2 bp` `−2.2 pp`, `3–9 bp` `−3.0 pp`, **`>=10 bp` `−5.0 pp`**, `P = 0.00056`), lowering `w_seg <= 0.50` sensitivity by **`−9.7 pp`** (`86.1% → 76.4%`).
   - **`extreme_r_flag` exponential leverage:** Because `R_seg = 2^(seg_dlog2)` grows exponentially, a single noisy focal amplicon (`R_seg = 44.77`, `extreme_r_flag = True`) in held-out CPTAC-3 `H3b` inverted raw parametric logistic regression CV AUC (`0.857 → 0.575`). Always filter `extreme_r_flag` or winsorize `wt_loss_sig` / `w_seg` prior to downstream regression.
5. **Joint `(B, L)` non-identifiability (Proposition 2):** Even at known `B = 4` inside the valid unit-step domain, `2:2` (`W = 2`, `p = 0.50`, `L = 3`) and `4:0` (`W = 0`, `p = 0.20`, `L = 2`) produce identical `.seg` + VAF summaries.

---

## Prior Art & Scope of Contribution

The underlying somatic copy-ratio / allele-fraction mixture equations and related purity/zygosity components are established prior art and must be credited alongside `seg-vaf-loh`:
- **Mixture equations & copy-ratio/VAF ambiguity:** Carter et al., *ABSOLUTE*, *Nat Biotechnol* 2012 ([doi:10.1038/nbt.2203](https://doi.org/10.1038/nbt.2203)); Castle et al., *Sci Rep* 2014 ([doi:10.1038/srep04743](https://doi.org/10.1038/srep04743)); Riester et al., *PureCN*, *Source Code Biol Med* 2016 ([doi:10.1186/s13029-016-0060-z](https://doi.org/10.1186/s13029-016-0060-z)); Khiabanian et al., *LOHGIC*, *JCO Precis Oncol* 2018 ([doi:10.1200/PO.17.00148](https://doi.org/10.1200/PO.17.00148)).
- **Diploid single-copy deletion-step purity relationship (`p = 2(1 - 2^Delta)`):** Siegmund et al., *Mod Pathol* 2022 ([doi:10.1038/s41379-022-01083-x](https://doi.org/10.1038/s41379-022-01083-x)).
- **Remaining WT copy subtraction (`W = C - M`, cutoff `0.5`):** Rheinnecker et al., *ZygosityPredictor*, Bioconductor release 3.17 (2023) / *Bioinformatics Advances* 2024 ([doi:10.1093/bioadv/vbae017](https://doi.org/10.1093/bioadv/vbae017)).
- **Pan-cancer oncogene allelic imbalance & WT loss:** Bielski et al., *Cancer Cell* 2018 ([doi:10.1016/j.ccell.2018.10.003](https://doi.org/10.1016/j.ccell.2018.10.003)).

`seg-vaf-loh` contributes a compact, training-free **summary-only (`.seg` + somatic VAF, zero-BAM / zero-BAF)** Python/CLI workflow paired with automated `.seg` scale QC (`audit_seg_scale`), zero-VAF indel guards, domain-enforced abstention on non-unit/homozygous deletion steps, constructive non-identifiability proofs, and WGD/copy-state-stratified empirical failure-mode benchmarks.

---

## Testing & License

Requires Python `>=3.10`, `numpy>=1.22`, and `pandas>=1.5`.

```bash
python -m unittest discover -s tests -v
```

See [`CHANGELOG.md`](CHANGELOG.md) and [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md). MIT License.
