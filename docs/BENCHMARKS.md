# Audited Benchmarks, Calibration, Held-Out Comparisons & Formal Derivation (`v0.4.3`)

All aggregate zero-PHI benchmark tables live in:
- **[`benchmarks/v0.4.3/`](../benchmarks/v0.4.3/)** — `v0.4.3` synthetic abstention stress tests, 29-cohort `.seg` scale QC (`audit_seg_scale`), MSK-50K step/abstention benchmark, WGD-stratified calibration, and methods figure ([summary](../benchmarks/v0.4.3/CALIBRATION_AND_STRESS_V043_SUMMARY_20261221.md)).
- **[`benchmarks/pancancer_3platform/`](../benchmarks/pancancer_3platform/)** — Frozen `v0.4.1` 3-cohort (`N = 10,428`) pan-cancer benchmark tables alongside [`PROTOCOL_AMENDMENTS.md`](../benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md) and sanitized study scripts in [`reproducibility/`](../benchmarks/pancancer_3platform/reproducibility/).

![v0.4.3 Calibration, Non-Identifiability, and Abstention](../benchmarks/v0.4.3/Figure_Methods_v043_Calibration_NonIdentifiability_and_Abstention.png)

---

## 1. Formal Mixture Model, WGD Crossings & Joint `(B, L)` Non-Identifiability

Let $p \in (0, 1]$ be cellular tumor purity, $C = M + W$ local tumor total copy number (mutant $M$, wild-type $W$), $B$ the tumor autosomal copy-number baseline corresponding to the length-weighted median of $\log_2$ ratios ($B = 2$ in diploid genomes), $L$ the absolute copy number of the selected $\ge 5\,\mathrm{Mb}$ downward deletion step (default `v0.4.3` `loss_step_bounds=(-1.00, -0.15)`, matching the exact physical domain of a diploid $2 \to 1$ loss for $p \in (0, 1]$; `v0.4.1` used `(-0.75, -0.15)`), $d = B - L$ the step drop, $D(x) = 2(1 - p) + px$ mixed tumor-normal copy dosage, and $\alpha = p / D(B)$. Under this idealized clonal mixture model with unbiased read sampling and diploid normal cells carrying zero mutant reads:

$$R_{\mathrm{seg}} = \frac{D(C)}{D(B)} = 1 + \alpha(C - B), \qquad R_{\mathrm{seg}}\cdot\mathrm{VAF} = \alpha M$$

Denoting `wt_loss_sig` as $S_{\mathrm{wt}}$:

$$S_{\mathrm{wt}} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \alpha(B - W) = \frac{p(B - W)}{2(1 - p) + pB}$$

$$p_{\mathrm{seg}} = 2(1 - R_{\mathrm{step}}) = 2\alpha d, \qquad w_{\mathrm{seg}} = 2 - \frac{2\cdot S_{\mathrm{wt}}}{p_{\mathrm{seg}}} = 2 - \frac{B - W}{d}$$

- **WGD Retained-WT Threshold Crossing ($B = 4, W = 1$):** At diploid baseline $B = 2, W = 1$, $S_{\mathrm{wt}} = p / 2 \le 0.50$ for all $p \le 1$. By contrast, at tetraploid baseline $B = 4$ with one retained wild-type copy ($W = 1$, e.g., `3:1`, `4:1`, or a local balanced `1:1` in a $B = 4$ genome), ideal $S_{\mathrm{wt}} = 3p / (2 + 2p)$ **crosses `0.60` at $p = 2/3$ and reaches `0.75` at $p = 1.00$**. Hence `allelic_imbalance_screen_flag` ($S_{\mathrm{wt}} \ge 0.60$) and `high_imbalance_vaf_flag` ($S_{\mathrm{wt}} \ge 0.75$ and $\mathrm{VAF} \ge 0.75$) are allelic-imbalance screening proxies, NOT physical $W = 0$ diagnostics.
- **Proposition 1 (Unit-Step Ploidy Shift & `v0.4.3` Strict Abstention):** When $d = 1$ ($L = B - 1$), $w_{\mathrm{seg}} - W = 2 - B$ exactly even at infinite depth. Supplying external autosomal baseline $B$ (`--ploidy-col`) gives $w_{\mathrm{seg}}(B) = w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}(B) = p_{\mathrm{seg}} / [1 - \frac{B-2}{2}p_{\mathrm{seg}}]$; physical $p \le 1$ requires $p_{\mathrm{seg}} \le 2/B$ and `denom > 0.05`. In `v0.4.3`:
  - Any deletion step deeper than $-1.00$ (e.g., a homozygous $2 \to 0$ deletion at $\Delta\log_2 = -1.20, p = 0.565$) is excluded by default `loss_step_bounds=(-1.00, -0.15)`, and even if manually widened, `abstain_if_p_seg_gt_one=True` emits `p_seg = NaN`, `w_seg = NaN`, and status `abstain_exceeds_diploid_unit_limit` instead of clamping to $1.0$.
  - Whenever `p_seg_ploidy_status != "valid"` (`gt_1`, `denom_le_0.05`, or `abstain_exceeds_diploid_unit_limit`), `w_seg_ploidy` and `exploratory_wseg_ploidy_flag` **abstain (`NaN`)** with explicit `w_seg_ploidy_status`.
- **Proposition 2 (Joint `(B, L)` Non-Identifiability):** Even at known $B = 4$ inside the valid unit-step domain, State A ($B=4, p=1/2, L=3, C=4, M=2, W=2$) and State B ($B=4, p=1/5, L=2, C=4, M=4, W=0$) generate identical summary segments ($R_{\mathrm{locus}} = 1$, $R_{\mathrm{step}} = 5/6$) and identical $\mathrm{VAF} = 1/3$, giving $w_{\mathrm{seg}} = 0$ and $w_{\mathrm{seg}}(4) = 2.0$ for both (verified in [`tests/test_core.py`](../tests/test_core.py)).
- **Direct Reference-Segment Intersection in Real $B = 4$ Tumors (`pancancer_3platform/table8`):**
  - Observed $L = 3$ (unit step): unit-step $w_{\mathrm{seg}}(B) \le 0.50$ achieves **`134/180` (`74.4%`) sensitivity** (`28/343` [`8.2%`] FPR, `82.7%` PPV) in TCGA and **`28/35` (`80.0%`) sensitivity** (`1/36` [`2.8%`] FPR, `96.6%` PPV) in CPTAC-3.
  - Observed $L = 2$ (two-copy step): unit-step sensitivity collapses to **`1/94` (`1.1%`)** in TCGA (`0/143` FP) and **`1/74` (`1.4%`)** in CPTAC-3 (`0/71` FP). Substituting the reference-observed $d = 2$ recovers sensitivity to `78/94` (`83.0%`) in TCGA and `65/74` (`87.8%`) in CPTAC-3, while raising FPR to **`21/143` (`14.7%`, `78.8%` PPV)** in TCGA and **`20/71` (`28.2%`, `76.5%` PPV)** in CPTAC-3.

---

## 2. `v0.4.3` Calibration, Abstention Stress Test & 29-Cohort `.seg` Scale QC (`benchmarks/v0.4.3/`)

### 2A. Empirical WGD- & Copy-State-Stratified Calibration (`table4_v043_state_stratified_calibration.csv`)

False-positive rate of `allelic_imbalance_screen_flag` (`wt_loss_sig >= 0.60`, `~extreme_r_flag`) on retained-minor (`minor_cn >= 1`) physical controls:

| Physical Control State | MSK-50K FACETS (QC+) | TCGA ABSOLUTE (35-Gene Panel) | TCGA ABSOLUTE (Synonymous Controls) |
|---|---:|---:|---:|
| All minor-positive (retained WT) | `0.41%` (`1,200 / 294,967`) | `2.78%` (`261 / 9,376`) | `0.89%` (`429 / 48,455`) |
| Balanced `1:1` | `0.29%` (`643 / 218,910`) | `2.14%` (`133 / 6,218`) | `0.50%` (`149 / 29,931`) |
| Unbalanced minor-positive | `0.87%` (`517 / 59,502`) | `4.50%` (`96 / 2,135`) | `2.14%` (`260 / 12,175`) |
| **WGD `3:1` (retained 1 WT copy)** | **`2.37%`** (`87 / 3,669`) | **`10.37%`** (`17 / 164`) | **`3.73%`** (`34 / 912`) |
| **WGD `4:1` (retained 1 WT copy)** | **`1.93%`** (`20 / 1,035`) | **`16.36%`** (`9 / 55`) | **`4.79%`** (`14 / 292`) |
| Non-WGD `3:1` (diploid baseline) | `0.18%` (`3 / 1,678`) | `0.00%` (`0 / 80`) | N/A |

Among positive screen flags, `5.79%` (`1,213/20,962`) in MSK-50K and `10.47%` (`263/2,512`) in TCGA support retained WT (`33.2%` [`80/241`] within the TCGA oncogene panel).

### 2B. Synthetic Abstention Stress Test, 29-Cohort `.seg` QC & MSK-50K Step Benchmark (`table1`–`table3`)

- **Synthetic stress test (`table1_v043_synthetic_stress_vs_v041_v042.csv`):** All `6/6` red-team homozygous-deletion (`-1.20` at `p = 0.565`) and multi-copy WGD (`2-`, `3-`, `4-copy` steps) counterexamples cleanly **abstain (`NaN`)** in `v0.4.3` under both default `(-1.00, -0.15)` and widened `(-1.25, -0.15)` bounds, while valid high-purity diploid unit steps up to `p = 1.00` recover exact `p_seg` and `w_seg = W`.
- **Automated `.seg` scale QC (`table2_v043_audit_seg_scale_real_cohorts.csv`):** Across `29` real cBioPortal and GENIE sources, `audit_seg_scale()` passed `25/29` continuous $\log_2$ cohorts (including `MSK_IMPACT_50K` and GENIE `MSK`/`UCSF`/`VICC`/`GRCC`) and automatically failed `4` malformed sources: `luad_oncosg_2020` (`fail_discrete_coded_seg`), `pediatric_dkfz_2017` (`fail_discrete_coded_seg`), `mixed_allen_2018` (`fail_non_negative_or_no_losses`), and `GENIE20_UHN` (`fail_non_log2_baseline_shift`).
- **MSK-50K step & ploidy abstention (`table3_v043_msk50k_step_and_abstention_benchmark.csv`, `N = 44,345` QC-passing samples):** `v0.4.3` achieves `83.18%` (`36,884/44,345`) step coverage with `0` capped deep steps, local `1:1` `w_seg <= 0.50` FPR of `11.75%` (non-WGD) vs. `48.55%` (WGD), and abstains on `5.19%` (`682/13,134`) of WGD step-positive rows where `w_seg_ploidy` falls outside the unit-step domain (`wgd_22_wseg_ploidy_fpr = 2.23%` on valid unit steps).

---

## 3. Held-Out 25-Unseen-Gene Comparator Benchmark (2026-12-19, `18,608` Blind-Scored Records)

Evaluated strictly blind to reference ASCN on **`25` unseen autosomal genes** (`0/39` overlap with earlier panels; same-repository patient-disjoint and gene-disjoint splits across MSK-50K/FACETS, TCGA/ABSOLUTE, and CPTAC-3/AscatNGS; paired bootstrap `B = 2,000` for ROC AUC/AP, `B = 500` for continuous purity-adjusted Janes–Pepe `AAUC`):

| Held-Out Split (`n` / `E1` LOH) | `wt_loss_sig` AUC (AP) | `Raw .seg` AUC | Zero-Param `VAF - seg_dlog2` AUC (`Δ = sig - cmp`, `P`) | Cross-Platform `PolyLogReg` AUC (`Δ = sig - cmp`, `P`) | Purity-Adjusted Janes–Pepe `AAUC` (`sig` vs `VAF - dlog2`) | Step+ `-w_seg` Cov / AUC / AP (`Δ AP` vs `VAF - dlog2`) |
|---|---:|---:|---:|---:|---:|---:|
| **`H1a` MSK Double-Disj** (`3,397` / `1,035`) | `0.806` (`0.725`) | `0.853` | **`0.846`** (`-0.040`, `0.0005`) | **`0.885`** (`-0.078`, `0.0005`) | `0.856` vs **`0.879`** (`-0.023`, `P=0.002`) | `84.0%` / `0.859` / `0.744` (`-0.055`) |
| **`H1b` MSK Bench-Disj** (`14,649` / `4,247`) | `0.786` (`0.676`) | `0.811` | **`0.821`** (`-0.035`, `0.0005`) | **`0.848`** (`-0.062`, `0.0005`) | `0.827` vs **`0.848`** (`-0.021`, `P=0.002`) | `81.3%` / `0.825` / `0.708` (`-0.056`) |
| **`H2` TCGA Double-Disj** (`460` / `108`) | `0.810` (`0.652`) | `0.830` | **`0.847`** (`-0.037`, `0.0005`) | **`0.829`** (`-0.019`, `0.0005`) | `0.901` vs **`0.921`** (`-0.020`, `P=0.036`) | `76.3%` / `0.845` / `0.609` (`-0.151`) |
| **`H3b` CPTAC-3 Gene-Disj** (`621` / `89`) | `0.807` (`0.593`) | `0.794` | `0.831` (`-0.024`, `0.125`; AP `-0.059`, `P=0.026`) | **`0.867`** (`-0.060`, `0.003`) | `0.836` vs `0.850` (`-0.014`, `P=0.380`) | `67.3%` / `0.821` / `0.559` (`-0.125`) |

*Note:* Patient-disjoint `H3a` CPTAC-3 had only `n = 32` (`6` LOH; `53.1%` step coverage, i.e., `46.9%` step-absent).

- **Key scientific conclusion:** `wt_loss_sig` **loses to zero-parameter `VAF - seg_dlog2`** (`-0.024` to `-0.040` unadjusted AUC; `-0.014` to `-0.023` purity-adjusted `AAUC`) and to cross-platform `PolyLogReg` (`AAUC` `0.855–0.914`). On step-positive tumors, `-w_seg` removes most retained-control purity correlation (`Spearman rho` `+0.08` to `+0.11` vs. `+0.39` to `+0.52` for `wt_loss_sig`, cutting FP–TN purity drift from `+10.3–+28.9 pp` to `+2.7–+4.8 pp`), but sacrifices **`16%–47%` coverage**, loses sharply on **Average Precision (`-0.055` to `-0.164` AP)**, and inflates **`WGD >= 1` FPR to `31.3%–39.5%`**.
- **Indel length attenuation (`>=10 bp`):** Comparing truncating indels to truncating nonsense SNVs inside `MSK-50K H1b` `E1 == 1` (controlling for gene, `total_cn`, and purity via HC3 OLS), indels show monotonic VAF attenuation: `<=2 bp` (`-2.2 pp`, `P = 0.0030`), `3–9 bp` (`-3.0 pp`, `P = 0.0199`), and **`>=10 bp` (`-5.0 pp`, `P = 0.00056`, MWU `P = 7.7e-9`), reducing `w_seg <= 0.50` sensitivity by `-9.7 pp` (`86.1% → 76.4%`)**.
- **`extreme_r_flag` exponential leverage:** In `H3b` CPTAC-3 (`n = 621`), a single focal amplification (`seg_dlog2 = +5.484` → `R_seg = 44.77`, `wt_loss_sig = -36.93`, `extreme_r_flag = True`) inverted raw parametric logistic regression CV AUC (`0.857 → 0.575`, `OR = 0.93`). Downstream regression must exclude `extreme_r_flag` or winsorize `wt_loss_sig` / `w_seg`.
- **Circularity warning (`E2` & FACETS `Type-1`):** Within-stratum VAF permutation audits confirmed `+0.030` to `+0.115` mechanical AUC inflation for VAF-derived `E2 (W* <= 0.50)` and `+0.121` to `+0.148` AUC inflation for FACETS `Type-1 Clonal` (`expected_alt_copies` derived from VAF). Only germline-BAF `E1 (minor_cn == 0, total_cn > 0)` avoids VAF-reuse inflation.

---

## 4. Frozen `v0.4.1` 3-Cohort Pan-Cancer Reference Benchmark (`N = 10,428`; `21,396` Rows)

![Graphical Abstract — Frozen v0.4.1 3-Platform Reference Benchmark](seg_vaf_loh_graphical_abstract.png)

Preserved intact in [`benchmarks/pancancer_3platform/`](../benchmarks/pancancer_3platform/) across 35 selected genes (15 oncogene class, 20 TSG class; cohort, assay, mutation spectrum, and reference caller co-vary across sources):

| Cohort (Reference Caller) | Primary N (E1 LOH) | `wt_loss_sig` AUC (AP) | `w_seg` Step+ N / AUC (AP) | Raw VAF / Raw `.seg` AUC | Step-Absent `wt_loss_sig` AUC | Step+ `w_seg ≤ 0.50` Prev Err (w/ Ploidy $B$) |
|---|---:|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (32 projects; SNP6 CBS / ABSOLUTE) | 6,485 (2,375) | **0.843** (0.785) | 5,226 / 0.852 (0.760) | 0.694 / 0.842 (AP 0.841) | 0.718 (n=1,259) | +12.1 pp (`−2.4 pp`) |
| **CPTAC-3 GDC** (21 site labels; exact aliquots; GATK4 / AscatNGS) | 1,425 (512) | **0.914** (0.879) | 1,089 / 0.892 (0.840) | 0.787 / 0.793 | 0.896 (n=336) | +14.7 pp (`+0.4 pp`) |
| **MSK-IMPACT FFPE** (NSCLC 3 oncogenes; GENIE .seg / FACETS) | 2,518 (487) | **0.849** (0.621) | 1,880 / **0.883** (0.705) | 0.716 / 0.655 | 0.844 (n=638) | +13.0 pp (`+2.4 pp`) |

- **Copy-neutral ($B = 2, C = 2$; `2:0` vs. `1:1`):** All rows `wt_loss_sig` / raw VAF / raw `.seg` AUCs are `0.777 / 0.764 / 0.641` (TCGA, $n=2,679$), `0.890 / 0.903 / 0.459` (CPTAC-3, $n=640$), and `0.876 / 0.874 / 0.512` (MSK, $n=1,057$). Note: audit of the TCGA `0.641` raw `.seg` residual revealed genome-wide subclonal-CN / autosomal-median centering (`seg_auto_med`) rather than locus-level copy-neutral signal (`-raw_seg_mean` AUC drops to `0.460` in strictly clonal diploid tumors).
- **Supervised ML ceiling & prevalence non-transportability (`table3`, `table10`, `table13`):** Within-cohort 11-feature `HGB-Seg` reaches `0.946` (TCGA LOCO-CV), `0.938` (CPTAC-3), and `0.893` (MSK). Binary prevalence is non-transportable across platforms: `w_seg <= 0.50` overestimates by `+12.1` to `+14.7 pp`, Rogan–Gladen residuals span `−12.80` to `+14.40 pp`, and zero-shot ML prevalence errors span `−15.5` to `+14.9 pp`.

---

## 5. Prior Art & Built-In Guardrails (`v0.4.3`)

- **Prior art attribution:** The underlying somatic mixture algebra, deletion-step purity relation, and wild-type copy subtraction build directly on ABSOLUTE (Carter et al., *Nat Biotechnol* 2012, `doi:10.1038/nbt.2203`), Castle et al. (*Sci Rep* 2014, `doi:10.1038/srep04743`), PureCN (Riester et al., *Source Code Biol Med* 2016, `doi:10.1186/s13029-016-0060-z`), LOHGIC (Khiabanian et al., *JCO Precis Oncol* 2018, `doi:10.1200/PO.17.00148`), Bielski et al. (*Cancer Cell* 2018, `doi:10.1016/j.ccell.2018.10.003`), Siegmund et al. (*Mod Pathol* 2022, `doi:10.1038/s41379-022-01083-x`), and ZygosityPredictor (Rheinnecker et al., Bioconductor 2023 / *Bioinformatics Advances* 2024, `doi:10.1093/bioadv/vbae017`).
- **Runtime input validation & abstention (`v0.4.3`):** Ships `audit_seg_scale()` / `--check-seg-qc`, `zero_vaf_flag` (`allow_zero_vaf=False`), exact diploid unit-step bounds `(-1.00, -0.15)` with `abstain_if_p_seg_gt_one=True` (`p_seg_raw`, `p_seg_status`, `w_seg_status`), strict `w_seg_ploidy` abstention (`w_seg_ploidy_status`), honest screening columns (`allelic_imbalance_screen_flag`, `high_imbalance_vaf_flag`, `segment_gain_flag`, `imbalance_screen_stratum`), plus blank-ID, leading-zero, float-chromosome, non-autosomal, column-collision, non-finite external purity, inconsistent read-count (`count_inconsistent_flag`), and extreme amplicon (`extreme_r_flag`) guards (`28/28` unit tests).
