# Audited Three-Cohort Benchmarks & Formal Derivation (`v0.4.1`)

![Graphical Abstract — seg-vaf-loh v0.4.1](seg_vaf_loh_graphical_abstract.png)

All aggregate zero-PHI tables live in [`benchmarks/pancancer_3platform/`](../benchmarks/pancancer_3platform/) alongside [`PROTOCOL_AMENDMENTS.md`](../benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md) and sanitized study scripts in [`reproducibility/`](../benchmarks/pancancer_3platform/reproducibility/).

---

## 1. Formal Mixture Model & Joint `(B, L)` Identifiability

Let $p \in (0, 1]$ be cellular tumor purity, $C = M + W$ local tumor total copy number (mutant $M$, wild-type $W$), $B$ the tumor autosomal copy-number baseline corresponding to the length-weighted median of $\log_2$ ratios ($B = 2$ in diploid genomes), $L$ the absolute copy number of the selected $\ge 5\,\mathrm{Mb}$ downward deletion step ($\Delta\log_2 \in [-0.75, -0.15]$), $d = B - L$ the step drop, $D(x) = 2(1 - p) + px$ mixed tumor-normal copy dosage, and $\alpha = p / D(B)$. Under this idealized clonal mixture model with unbiased read sampling and diploid normal cells carrying zero mutant reads:

$$R_{\mathrm{seg}} = \frac{D(C)}{D(B)} = 1 + \alpha(C - B), \qquad R_{\mathrm{seg}}\cdot\mathrm{VAF} = \alpha M$$

Denoting `wt_loss_sig` as $S_{\mathrm{wt}}$:

$$S_{\mathrm{wt}} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \alpha(B - W) = \frac{p(B - W)}{2(1 - p) + pB}$$

$$p_{\mathrm{seg}} = 2(1 - R_{\mathrm{step}}) = 2\alpha d, \qquad w_{\mathrm{seg}} = 2 - \frac{2\cdot S_{\mathrm{wt}}}{p_{\mathrm{seg}}} = 2 - \frac{B - W}{d}$$

- **Proposition 1 (Unit-Step Ploidy Shift):** When $d = 1$ ($L = B - 1$), $w_{\mathrm{seg}} - W = 2 - B$ exactly even at infinite depth. Supplying external autosomal baseline $B$ (`--ploidy-col`) gives $w_{\mathrm{seg}}(B) = w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}(B) = p_{\mathrm{seg}} / [1 - \frac{B-2}{2}p_{\mathrm{seg}}]$ (physical $p \le 1$ requires $p_{\mathrm{seg}} \le 2/B$; `v0.4.x` emits masked `p_seg_ploidy`, unmasked diagnostic `p_seg_ploidy_raw`, and `p_seg_ploidy_status`). In real tumors—which mix step sizes and rely on a noisy VAF-derived reference proxy $W^*$—mean signed errors vary by baseline and are sensitive to extreme values (`table8`, `table9`).
- **Proposition 2 (Joint `(B, L)` Non-Identifiability):** Even at known $B = 4$, State A ($B=4, p=1/2, L=3, C=4, M=2, W=2$) and State B ($B=4, p=1/5, L=2, C=4, M=4, W=0$) generate identical summary segments ($R_{\mathrm{locus}} = 1$, $R_{\mathrm{step}} = 5/6$) and identical $\mathrm{VAF} = 1/3$, giving $w_{\mathrm{seg}} = 0$ and $w_{\mathrm{seg}}(4) = 2.0$ for both (verified in [`tests/test_core.py`](../tests/test_core.py)).
- **Direct Reference-Segment Intersection in Real $B = 4$ Tumors (`table8`):**
  - Observed $L = 3$ (unit step): unit-step $w_{\mathrm{seg}}(B) \le 0.50$ achieves **`134/180` (`74.4%`) sensitivity** (`28/343` [`8.2%`] FPR, `82.7%` PPV) in TCGA and **`28/35` (`80.0%`) sensitivity** (`1/36` [`2.8%`] FPR, `96.6%` PPV) in CPTAC-3.
  - Observed $L = 2$ (two-copy step): unit-step sensitivity collapses to **`1/94` (`1.1%`)** in TCGA (`0/143` FP) and **`1/74` (`1.4%`)** in CPTAC-3 (`0/71` FP). Substituting the reference-observed $d = 2$ recovers sensitivity to `78/94` (`83.0%`) in TCGA and `65/74` (`87.8%`) in CPTAC-3, while raising FPR to **`21/143` (`14.7%`, `78.8%` PPV)** in TCGA and **`20/71` (`28.2%`, `76.5%` PPV)** in CPTAC-3 (persisting at `20/136` and `20/69` even under $\ge 90\%$ overlap and untied steps).

---

## 2. Primary E1 Discrimination & Subgroup Breakdown (`N = 10,428`; `21,396` Rows)

Evaluated across 35 selected genes (15 oncogene class, 20 TSG class; cohort, assay, mutation spectrum, and reference caller co-vary across sources):

| Cohort (Reference Caller) | Primary N (E1 LOH) | `wt_loss_sig` AUC (AP) | `w_seg` Step+ N / AUC (AP) | Raw VAF / Raw `.seg` AUC | Step-Absent `wt_loss_sig` AUC | Step+ `w_seg ≤ 0.50` Prev Err (w/ Ploidy $B$) |
|---|---:|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (32 projects; SNP6 CBS / ABSOLUTE) | 6,485 (2,375) | **0.843** (0.785) | 5,226 / 0.852 (0.760) | 0.694 / 0.842 (AP 0.841) | 0.718 (n=1,259) | +12.1 pp (`−2.4 pp`) |
| **CPTAC-3 GDC** (21 site labels; exact aliquots; GATK4 / AscatNGS) | 1,425 (512) | **0.914** (0.879) | 1,089 / 0.892 (0.840) | 0.787 / 0.793 | 0.896 (n=336) | +14.7 pp (`+0.4 pp`) |
| **MSK-IMPACT FFPE** (NSCLC 3 oncogenes; GENIE .seg / FACETS) | 2,518 (487) | **0.849** (0.621) | 1,880 / **0.883** (0.705) | 0.716 / 0.655 | 0.844 (n=638) | +13.0 pp (`+2.4 pp`) |

- **Balanced TCGA comparator note:** In pooled TCGA, `wt_loss_sig` beats raw VAF by `+0.148` (95% CI `+0.139` to `+0.157`; wins in `30/30` projects with $N \ge 20$ [median `+0.147`], `28/28` plotted with $\ge 5$ pos/neg [median `+0.138`], `24/24` with $\ge 20$ events & $\ge 5$ neg [median `+0.128`]), while matching raw `.seg` AUC (`0.843` vs. `0.842`, $\Delta = +0.0001$, NS) with lower pooled AP (`0.785` vs. `0.841`). In CPTAC-3 ($N \ge 20$), `wt_loss_sig` achieves `7` wins, `1` exact tie (`1.000`), and `1` loss vs. raw VAF.
- **Copy-neutral ($B = 2, C = 2$; 2:0 vs. 1:1):**
  - All rows: `wt_loss_sig` / raw VAF / raw `.seg` AUCs are `0.777 / 0.764 / 0.641` (TCGA, $n=2,679$), `0.890 / 0.903 / 0.459` (CPTAC-3, $n=640$ — raw VAF leads), and `0.876 / 0.874 / 0.512` (MSK, $n=1,057$).
  - Matched step-positive rows (`table13`): `w_seg` vs. `wt_loss_sig` / raw VAF are `0.847` vs. `0.812 / 0.797` (TCGA, $n=1,702$), `0.874` vs. `0.907 / 0.923` (CPTAC-3, $n=420$), and `0.898` vs. `0.853 / 0.842` (MSK, $n=626$).
- **Gained loci ($C \ge 3$, matched step-positive):** `w_seg` vs. `wt_loss_sig` are `0.848` vs. `0.832` (TCGA, $n=2,076$), `0.918` vs. `0.910` (CPTAC-3, $n=356$), and `0.900` vs. `0.874` (MSK, $n=1,065$).
- **Variant-selection sensitivity (`table13`):** Across 20 random 1-variant-per-patient draws and all 21,396 patient-gene rows (2,000-resample patient-clustered CIs), `wt_loss_sig` remains consistent (`TCGA` depth-first `0.843` vs. random mean `0.853`, all-rows `0.848` [CI `0.840–0.856`]; `CPTAC-3` `0.914` vs. `0.901`, all-rows `0.884` [CI `0.869–0.898`]; `MSK` `0.849` [CI `0.830–0.867`]).

---

## 3. Supervised ML & Cross-Cohort Transportability

- **Within-cohort supervised ceiling:** 11-feature `HGB-Seg` outperforms `wt_loss_sig` within every cohort (`TCGA` 32-fold LOCO-CV `0.946` vs. `0.843`; `CPTAC-3` 5-fold CV `0.938` vs. `0.914`; `MSK` 5-fold CV `0.893` vs. `0.849`).
- **Zero-shot cross-cohort transfer (`table3`, `table10`, `table13`):** Training composition substantially alters transfer while assay, tumor type, caller, and sample size remain confounded:
  - All-TCGA `LogReg` (`0.804`), `PolyLogReg` (`0.772`), and `HGB-Seg` (`0.820`) trail `wt_loss_sig` (`0.849`) on MSK; restricting TCGA `LogReg` to `KRAS`/`EGFR`/`MET` ($n = 418$) reaches `0.851` ($\Delta = +0.002$, NS; dual-refit CI `−0.054` to `+0.009`; predicted MSK prevalence collapses to `5.8%` vs. `19.3%`); CPTAC-trained `PolyLogReg` reaches `0.858` on MSK.
  - On step-positive MSK cases ($n = 1,880$), conditional `w_seg` (`0.883`) beats matched `wt_loss_sig` (`0.848`, $\Delta = +0.035$, 95% CI `+0.024` to `+0.047`). Across all 30 TCGA-trained models, step-positive MSK AUCs span **`0.657–0.872`** (highest: all-TCGA `HGB + sig` `0.872`; pointwise paired `w_seg` advantage `+0.011`, 95% CI `−0.006` to `+0.027`, statistically uncertain).
- **Prevalence non-transportability:** Unadjusted step-positive `w_seg ≤ 0.50` overestimates prevalence by `+12.1` to `+14.7 pp`; cross-cohort Rogan–Gladen residuals span `−12.80` to `+14.40 pp`; zero-shot ML prevalence errors span `−7.8` to `+14.9 pp` across the six standard transfers and **`−15.5` to `+14.9 pp`** across the expanded 30-model union.

---

## 4. Documented Failure Modes & Built-In Guardrails (`v0.4.1`)

- **WGD & absolute scatter:** Step-positive `w_seg ≤ 0.50` FPR rises from `16.7%` (`WGD=0`) to `41.3%` (`WGD=1`) and `53.5%` (`WGD≥2`) in TCGA (`15.2% → 30.6%` in MSK). Signed WGD mean errors near zero under `w_seg_ploidy` conceal substantial absolute scatter (`MAE 0.53` TCGA, `1.78` CPTAC-3, `0.69` MSK; `2.43` in CPTAC-3 `B=4, L=3`).
- **Low purity (`<20%`) and subclonality:** `w_seg` sensitivity drops from `87.3%` (FACETS clonal) to `59.1%` (subclonal; `56.3%` at CCF `< 0.8`) and `33.3%` below `20%` purity in MSK.
- **VAF-derived `W*` circularity warning:** Never validate `wt_loss_sig` against a VAF-derived cutoff ($W^* \le 0.50$) as independent proof of sequence-specific WT absence; shared VAF creates mechanical dependence (`0.932` same-shuffle vs. `0.802` separate-shuffle mean AUC in constrained TCGA shuffling).
- **Runtime input validation (`v0.4.1`):** Rejects blank-ID joins, preserves leading-zero string IDs during streaming, normalizes integral float chromosomes (`1.0 → 1`), flags non-autosomal chromosomes (`non_autosomal_flag`), rejects `.seg` and metric-column alias collisions (snapshotting caller inputs before writing outputs), rejects non-finite (`±inf`) external purities, validates `ploidy_col` upfront, and flags extreme focal amplicons (`extreme_r_flag`) and inconsistent read counts (`count_inconsistent_flag`).
