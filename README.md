# `seg-vaf-loh`

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Exploratory summary-data LOH ranking from continuous copy-number segments (`.seg`) and somatic mutation VAFs — audited across 10,428 patients across three cohorts.**

![Graphical Abstract — seg-vaf-loh v0.4.1](docs/seg_vaf_loh_graphical_abstract.png)

> **Research-Only Scope (`v0.4.1`):** `seg-vaf-loh` computes **zero-training, summary-data ranking scores** (`wt_loss_sig`, conditional step-scaled `w_seg`, and optional unit-step ploidy-adjusted `w_seg_ploidy`) for enriching caller-defined minor-allele loss of heterozygosity (LOH) when downstream analysts have only continuous `.seg` files and target somatic VAFs. **It is NOT a clinical caller, an absolute wild-type copy-number measurement in aneuploid tumors, a mutation-timing estimator, or a calibrated cohort LOH prevalence estimator.** Note that while the *downstream scorer* requires no BAM or BAF column, upstream segmentation workflows (such as GDC `GATK4 ModelSegments`) and reference callers may still incorporate paired normals and allelic counts. When BAMs or germline BAFs are available, use dedicated allele-specific callers (FACETS, ASCAT, ABSOLUTE, PureCN).

---

## Visual Intuition & Worked Examples

Worked guide (cell diagrams, stacked-bar atlas, and explicit derivation): **[`docs/INTUITION.md`](docs/INTUITION.md)** · Interactive explainer: **[`herndoch.github.io/seg-vaf-loh`](https://herndoch.github.io/seg-vaf-loh/)** ([`docs/index.html`](docs/index.html)) · Full 6-module proof workbench: **[`proof_workbench.html`](https://herndoch.github.io/seg-vaf-loh/proof_workbench.html)** ([`docs/proof_workbench.html`](docs/proof_workbench.html))

```text
50% purity (1 normal cell + 1 diploid tumor cell) -> Baseline = (W W) + (W W) = 4 copies
Multiplying R_seg by (1 - VAF) removes mutant reads (M -> X), leaving only wild-type (W):

  1:1  NO LOH:      ( W W ) + ( W X )         -> 3 W / 4  (wt_loss_sig = 0.25)
  4:1  Amp, NO LOH: ( W W ) + ( W X X X X )   -> 3 W / 4  (wt_loss_sig = 0.25)  <- gain cancels
  2:0  CN-LOH:      ( W W ) + ( X X )         -> 2 W / 4  (wt_loss_sig = 0.50)
  4:0  Amp LOH:     ( W W ) + ( X X X X )     -> 2 W / 4  (wt_loss_sig = 0.50)  <- gain cancels

Proposition 2 Twin-Tumor Identifiability Limit (B = 4):
  Twin A (50% pure, 2:2 NO LOH, 4->3 step):   W left = 4/6  = 2/3,  step drop = 1/6
  Twin B (20% pure, 4:0 LOH,    4->2 step):   W left = 8/12 = 2/3,  step drop = 2/12 = 1/6
  -> Identical summary .seg + VAF inputs despite opposite true wild-type states (W = 2 vs W = 0).
```

<details>
<summary><strong>Expand cell-level copy accounting diagram (4 panels)</strong></summary>

<br>

![Visual Intuition: Cell-Level Copy Accounting in seg-vaf-loh](docs/cell_drawing_intuition.png)

*See [`docs/INTUITION.md`](docs/INTUITION.md) for the complete stacked-bar atlas (diploid copy states, purity crossover & subclonality, and tetraploid Twin-Tumor proof) plus the explicit step-by-step derivation.*

</details>

---

## 1. Mathematical Basis & Joint `(B, L)` Identifiability Boundary

Let $p \in (0, 1]$ be cellular tumor purity, $C = M + W$ local tumor total copy number (mutant $M$, wild-type $W$), $B$ the tumor autosomal copy-number baseline corresponding to the length-weighted median of log2 ratios ($B = 2$ in diploid genomes), $L$ the absolute copy number of the selected deletion step, $d = B - L$ the downward step size, $D(x) = 2(1 - p) + px$ mixed tumor-normal copy dosage, and $\alpha = p / D(B)$. Under this idealized clonal mixture model with unbiased read sampling and diploid normal cells carrying zero mutant reads:

$$R_{\mathrm{seg}} = \frac{D(C)}{D(B)} = 1 + \alpha(C - B), \qquad R_{\mathrm{seg}}\cdot\mathrm{VAF} = \alpha M$$

Subtracting $R_{\mathrm{seg}}(1 - \mathrm{VAF})$ from 1 eliminates $C$ and $M$ identically:

$$\boxed{\mathrm{wt\_loss\_sig} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \alpha(B - W) = \frac{p(B - W)}{D(B)}}$$

1. **`wt_loss_sig` (Primary Portable Ranking Score):** Requires zero trained parameters, zero non-target panel SNVs, and no deletion step. Because $\alpha = p / D(B)$ varies across tumors (and finite-depth VAF noise, subclonality, centering error, and focal amplifications disturb cross-patient ordering), `wt_loss_sig` should be interpreted strictly as a continuous ranking score for enrichment against minor-allele loss (`E1`), not as a direct cross-patient wild-type copy-number measurement.
2. **`w_seg` (Conditional Step-Scaled Heuristic):** Using $\ge 5\,\mathrm{Mb}$ downward segments ($\Delta\log_2 \in [-0.75, -0.15]$) to form $p_{\mathrm{seg}} = 2(1 - 2^{\Delta\log_2\text{ loss}}) = 2\alpha d$:
   $$w_{\mathrm{seg}} = 2 - \frac{2\cdot\mathrm{wt\_loss\_sig}}{p_{\mathrm{seg}}} = 2 - \frac{B - W}{d}$$
   For a unit downward step ($d = 1$, i.e., $L = B - 1$) under the idealized clonal mixture model, $w_{\mathrm{seg}}$ obeys $w_{\mathrm{seg}} - W = 2 - B$ even at infinite depth (in real tumors—which mix step sizes and use a noisy VAF-derived reference proxy $W^*$—mean signed errors vary by baseline and are sensitive to extreme values; see `table8` and `table9`).
3. **`w_seg_ploidy` & `p_seg_ploidy` (Optional `--ploidy-col` Mode) and Joint `(B, L)` Non-Identifiability:**
   When external autosomal median reference baseline $B$ is supplied and $d = 1$, $w_{\mathrm{seg}}(B) = w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}(B) = p_{\mathrm{seg}} / [1 - \frac{B-2}{2}p_{\mathrm{seg}}]$ (physical $p \le 1$ requires $p_{\mathrm{seg}} \le 2/B$; `v0.4.x` emits both masked `p_seg_ploidy`, unmasked diagnostic `p_seg_ploidy_raw`, and `p_seg_ploidy_status`).
   **However, summary `.seg` + VAF profiles are NOT globally identifiable even at known $B = 4$:** State A ($B=4, p=1/2, L=3, C=4, M=2, W=2$) and State B ($B=4, p=1/5, L=2, C=4, M=4, W=0$) generate **identical** segments ($R_{\mathrm{locus}} = 1$, $R_{\mathrm{step}} = 5/6$) and **identical** VAF ($1/3$), giving $w_{\mathrm{seg}} = 0$ and $w_{\mathrm{seg}}(4) = 2.0$ for both (verified in `tests/test_core.py`). Directly intersecting the selected $\ge 5\,\mathrm{Mb}$ steps in real $B = 4$ tumors with ABSOLUTE and AscatNGS reference segments confirms that when the selected step has two reference copies ($L = 2$), unit-step $w_{\mathrm{seg}}(B) \le 0.50$ detects only **`1/94` (`1.1%`) in TCGA** and **`1/74` (`1.4%`) in CPTAC-3** (versus **`134/180` [`74.4%`]** and **`28/35` [`80.0%`]** when $L = 3$). Substituting the reference-observed two-copy drop recovers sensitivity to `78/94` (`83.0%`) and `65/74` (`87.8%`), but increases false positives from `0/143` to **`21/143` (`14.7%` FPR, `78.8%` PPV)** in TCGA and from `0/71` to **`20/71` (`28.2%` FPR, `76.5%` PPV)** in CPTAC-3.

---

## 2. Three-Cohort Audited Benchmarks (`N = 10,428` Patients; `21,396` Patient-Gene Rows)

Evaluated across 35 selected genes (15 oncogene class, 20 TSG class) in three selected cohorts (full zero-PHI tables in [`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/) — note that cohort, assay, mutation spectrum, and reference caller co-vary across sources):

### A. Primary 1-Variant-Per-Patient E1 (Minor-Allele LOH) Discrimination

| Cohort (Selected Genes / Reference Caller) | Primary N (E1 LOH) | `wt_loss_sig` AUC (AP) | `w_seg` Step+ N / AUC (AP) | Raw VAF / Raw `.seg` AUC | Step-Absent `wt_loss_sig` AUC | Step+ `w_seg ≤ 0.50` Prev Err (w/ Ploidy $B$) |
|---|---:|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (32 projects; SNP6 CBS / ABSOLUTE) | 6,485 (2,375) | **0.843** (0.785) | 5,226 / 0.852 (0.760) | 0.694 / 0.842 (AP 0.841) | 0.718 (n=1,259) | +12.1 pp (`−2.4 pp`) |
| **CPTAC-3 GDC** (21 site labels; exact aliquots; GATK4 / AscatNGS) | 1,425 (512) | **0.914** (0.879) | 1,089 / 0.892 (0.840) | 0.787 / 0.793 | 0.896 (n=336) | +14.7 pp (`+0.4 pp`) |
| **MSK-IMPACT FFPE** (NSCLC 3 oncogenes; GENIE .seg / FACETS) | 2,518 (487) | **0.849** (0.621) | 1,880 / **0.883** (0.705) | 0.716 / 0.655 | 0.844 (n=638) | +13.0 pp (`+2.4 pp`) |

- **Balanced TCGA comparator note:** In pooled TCGA, `wt_loss_sig` improves on raw VAF by `+0.148` (95% CI `+0.139` to `+0.157`; wins in `30/30` projects with $N \ge 20$ [median `+0.147`], `28/28` plotted with $\ge 5$ pos/neg [median `+0.138`], `24/24` with $\ge 20$ events & $\ge 5$ neg [median `+0.128`]), while showing a similar point estimate to raw `.seg` AUC (`0.843` vs. `0.842`, $\Delta = +0.0001$, NS) with lower pooled AP (`0.785` vs. `0.841`). In CPTAC-3 ($N \ge 20$), `wt_loss_sig` achieves `7` wins, `1` exact tie (`1.000`), and `1` loss vs. raw VAF.
- **Copy-state subgroups (separating all-row vs. matched step-positive denominators):** On autosomal-median $B = 2$ (rounded FACETS ploidy in MSK), locus $C = 2$ (2:0 vs. 1:1), all-row `wt_loss_sig` / raw VAF / raw `.seg` AUCs are `0.777 / 0.764 / 0.641` (TCGA, $n=2,679$), `0.890 / 0.903 / 0.459` (CPTAC-3, $n=640$ — raw VAF leads), and `0.876 / 0.874 / 0.512` (MSK, $n=1,057$). Restricted to identical step-positive rows (`table13`), `w_seg` vs. `wt_loss_sig` / raw VAF are `0.847` vs. `0.812 / 0.797` (TCGA, $n=1,702$), `0.874` vs. `0.907 / 0.923` (CPTAC-3, $n=420$), and `0.898` vs. `0.853 / 0.842` (MSK, $n=626$). On $C \ge 3$ gained loci (matched step-positive), `w_seg` vs. `wt_loss_sig` are `0.848` vs. `0.832` (TCGA, $n=2,076$), `0.918` vs. `0.910` (CPTAC-3, $n=356$), and `0.900` vs. `0.874` (MSK, $n=1,065$).
- **Selection sensitivity:** Across 20 random 1-variant-per-patient draws and all 21,396 patient-gene rows (2,000-resample patient-clustered CIs in `table13`), `wt_loss_sig` remains consistent (`TCGA` depth-first `0.843` vs. random mean `0.853`, all-rows `0.848` [CI `0.840–0.856`]; `CPTAC-3` `0.914` vs. `0.901`, all-rows `0.884` [CI `0.869–0.898`]; `MSK` `0.849` [CI `0.830–0.867`]).

### B. Zero-Training Score vs. Supervised ML & Training-Mix Sensitivity

- Within a single cohort, 11-feature `HGB-Seg` outperforms `wt_loss_sig` (`TCGA` 32-fold LOCO-CV `0.946` vs. `0.843`; `CPTAC-3` 5-fold CV `0.938` vs. `0.914`; `MSK` 5-fold CV `0.893` vs. `0.849`).
- Across cohorts zero-shot, training composition alters transfer substantially while assay, tumor type, reference caller, and sample size remain confounded: all-TCGA `LogReg` (`0.804`), `PolyLogReg` (`0.772`), and `HGB-Seg` (`0.820`) trail `wt_loss_sig` (`0.849`) on MSK, whereas restricting TCGA `LogReg` to `KRAS`/`EGFR`/`MET` ($n = 418$) reaches `0.851` ($\Delta = +0.002$, NS; dual refit CI `−0.054` to `+0.009`; predicted MSK prevalence collapses to `5.8%` vs. `19.3%`) and CPTAC-trained `PolyLogReg` reaches `0.858` on MSK. On step-positive MSK cases ($n = 1,880$), conditional `w_seg` (`0.883`) beats matched `wt_loss_sig` (`0.848`, $\Delta = +0.035$, 95% CI `+0.024` to `+0.047`); across all 30 TCGA-trained models, step-positive MSK AUCs span **`0.657–0.872`** (highest: all-TCGA `HGB + sig` `0.872`, pointwise paired `w_seg` advantage `+0.011`, 95% CI `−0.006` to `+0.027`, statistically uncertain).
- **Calibration & prevalence non-transportability:** Unadjusted step-positive `w_seg ≤ 0.50` overestimates prevalence by `+12.1` to `+14.7 pp`; cross-cohort Rogan–Gladen residuals span `−12.80` to `+14.40 pp`; zero-shot ML prevalence errors span `−7.8` to `+14.9 pp` for the three base learners across the six standard transfers, and **`−15.5` to `+14.9 pp`** across the expanded union including restricted and signal-augmented models (`table3`, `table10`).

---

## 3. Installation & Quickstart

```bash
pip install "git+https://github.com/herndoch/seg-vaf-loh.git@v0.4.1"
```

Requires Python `>=3.10`, `numpy>=1.22`, and `pandas>=1.5`.

### Command-Line Usage

```bash
# Standard summary-data scoring (GENIE / cBioPortal / native GDC .seg supported)
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets target_mutations.tsv \
  --out scored_loh.tsv

# Optional: supply external autosomal median reference copy number B (--ploidy-col)
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets target_mutations_with_ploidy.tsv \
  --ploidy-col autosomal_median_B \
  --out scored_loh_ploidy.tsv
```

### Python API

```python
from seg_vaf_loh import score_dataframe, infer_loh_from_files

scored = score_dataframe(targets_df, seg_df, ploidy_col=None)
```

Run the synthetic demonstration (requires `numpy`, `pandas`, and installed `seg-vaf-loh`):

```bash
python examples/run_synthetic_demo.py
```

---

## 4. Documented Limitations & Built-In Guardrails (`v0.4.1`)

- **WGD / high ploidy & step multiplicity:** Step-positive `w_seg ≤ 0.50` FPR rises from `16.7%` (WGD=0) to `41.3%` (WGD=1) and `53.5%` (WGD≥2) in TCGA (`15.2% → 30.6%` in MSK). Signed WGD mean errors near zero under `w_seg_ploidy` conceal substantial absolute scatter (`MAE 0.53` TCGA, `1.78` CPTAC-3, `0.69` MSK; `2.43` in CPTAC-3 $B=4, L=3$) and severe sensitivity collapse (`1.1%–1.4%`) when observed $L = 2$ in $B = 4$ tumors.
- **Low purity (`<20%`) and subclonality:** `w_seg` sensitivity drops from `87.3%` (FACETS clonal) to `59.1%` (subclonal; `56.3%` at CCF `< 0.8`) and `33.3%` below `20%` purity in MSK.
- **VAF-derived `W*` circularity warning:** Never validate `wt_loss_sig` against a VAF-derived wild-type cutoff ($W^* \le 0.50$) as independent biological proof of sequence-specific WT absence; shared VAF creates substantial mechanical dependence (`0.932` same-shuffle vs. `0.802` separate-shuffle mean AUC in our constrained TCGA simulation).
- **Input validation (`v0.4.1`):** Rejects blank-ID joins, preserves leading-zero string IDs during streaming, normalizes integral float chromosomes (`1.0 → 1`), flags non-autosomal chromosomes (`non_autosomal_flag`), rejects both `.seg` and metric-column alias collisions (snapshotting caller inputs before writing outputs), rejects non-finite (`±inf`) external purities, validates `ploidy_col` upfront, and flags extreme focal amplicons (`extreme_r_flag`) and inconsistent read counts (`count_inconsistent_flag`).

---

## 5. Testing, Reproducibility & License

```bash
python -m unittest discover -s tests -v   # 20 unit, Proposition 2, alias-collision, edge-case & strict CSV tests
```

See [`CHANGELOG.md`](CHANGELOG.md), [`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/) (17 zero-PHI aggregate CSVs + `PROTOCOL_AMENDMENTS.md`), and [`benchmarks/pancancer_3platform/reproducibility/`](benchmarks/pancancer_3platform/reproducibility/) (sanitized study scripts, original local plan, pinned study dependencies, and data-acquisition guide). (`paper/paper.md` is an in-progress draft reserved pending JOSS public-development duration and research-impact requirements.) MIT License.
