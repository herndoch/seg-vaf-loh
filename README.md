# `seg-vaf-loh`

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Exploratory summary-data LOH ranking from continuous copy-number segments (`.seg`) and somatic mutation VAFs — audited across 10,428 patients across three cohorts.**

![Graphical Abstract — seg-vaf-loh v0.4.0](docs/seg_vaf_loh_graphical_abstract.png)

> **Research-Only Scope (`v0.4.0`):** `seg-vaf-loh` computes **zero-training, summary-data ranking scores** (`wt_loss_sig`, conditional step-scaled `w_seg`, and optional unit-step ploidy-adjusted `w_seg_ploidy`) for enriching caller-defined minor-allele loss of heterozygosity (LOH) when downstream analysts have only continuous `.seg` files and target somatic VAFs. **It is NOT a clinical caller, an absolute wild-type copy-number measurement in aneuploid tumors, a mutation-timing estimator, or a calibrated cohort LOH prevalence estimator.** Note that while the *downstream scorer* requires no BAM or BAF column, upstream segmentation workflows (such as GDC `GATK4 ModelSegments`) and reference callers may still incorporate paired normals and allelic counts. When BAMs or germline BAFs are available, use dedicated allele-specific callers (FACETS, ASCAT, ABSOLUTE, PureCN).

---

## 1. Mathematical Basis & Joint `(B, L)` Identifiability Boundary

Let $p \in (0, 1]$ be cellular tumor purity, $C = M + W$ local tumor total copy number (mutant $M$, wild-type $W$), $B$ the tumor autosomal copy-number baseline corresponding to the length-weighted median of log2 ratios ($B = 2$ in diploid genomes), $L$ the absolute copy number of the selected deletion step, $d = B - L$ the downward step size, $D(x) = 2(1 - p) + px$ mixed tumor-normal copy dosage, and $\alpha = p / D(B)$. Under this idealized clonal mixture model with unbiased read sampling and diploid normal cells carrying zero mutant reads:

$$R_{\mathrm{seg}} = \frac{D(C)}{D(B)} = 1 + \alpha(C - B), \qquad R_{\mathrm{seg}}\cdot\mathrm{VAF} = \alpha M$$

Subtracting $R_{\mathrm{seg}}(1 - \mathrm{VAF})$ from 1 eliminates $C$ and $M$ identically:

$$\boxed{\mathrm{wt\_loss\_sig} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \alpha(B - W) = \frac{p(B - W)}{D(B)}}$$

1. **`wt_loss_sig` (Primary Portable Ranking Score):** Requires zero trained parameters, zero non-target panel SNVs, and no deletion step. Because $\alpha = p / D(B)$ varies across tumors (and finite-depth VAF noise, subclonality, centering error, and focal amplifications disturb cross-patient ordering), `wt_loss_sig` should be interpreted strictly as a continuous ranking score for enrichment against minor-allele loss (`E1`), not as a direct cross-patient wild-type copy-number measurement.
2. **`w_seg` (Conditional Step-Scaled Heuristic):** Using $\ge 5\,\mathrm{Mb}$ downward segments ($\Delta\log_2 \in [-0.75, -0.15]$) to form $p_{\mathrm{seg}} = 2(1 - 2^{\Delta\log_2\text{ loss}}) = 2\alpha d$:
   $$w_{\mathrm{seg}} = 2 - \frac{2\cdot\mathrm{wt\_loss\_sig}}{p_{\mathrm{seg}}} = 2 - \frac{B - W}{d}$$
   For a unit downward step ($d = 1$, i.e., $L = B - 1$), $w_{\mathrm{seg}}$ obeys $w_{\mathrm{seg}} - W = 2 - B$ even at infinite depth (mean empirical error vs. reference-informed $W^*$: `−0.21` to `−0.25` at $B=2$, `−0.91` to `−1.39` at $B=3$, `−1.25` to `−2.22` at $B=4$).
3. **`w_seg_ploidy` & `p_seg_ploidy` (Optional `--ploidy-col` Mode) and Joint `(B, L)` Non-Identifiability:**
   When external autosomal baseline $B$ is supplied and $d = 1$, $w_{\mathrm{seg}}(B) = w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}(B) = p_{\mathrm{seg}} / [1 - \frac{B-2}{2}p_{\mathrm{seg}}]$ (physical $p \le 1$ requires $p_{\mathrm{seg}} \le 2/B$; `v0.4.0` emits both masked `p_seg_ploidy`, unmasked diagnostic `p_seg_ploidy_raw`, and `p_seg_ploidy_status`).
   **However, summary `.seg` + VAF profiles are NOT globally identifiable even at known $B = 4$:** State A ($B=4, p=1/2, L=3, C=4, M=2, W=2$) and State B ($B=4, p=1/5, L=2, C=4, M=4, W=0$) generate **identical** segments ($R_{\mathrm{locus}} = 1$, $R_{\mathrm{step}} = 5/6$) and **identical** VAF ($1/3$), giving $w_{\mathrm{seg}} = 0$ and $w_{\mathrm{seg}}(4) = 2.0$ for both (verified in `tests/test_core.py`). Directly intersecting the selected $\ge 5\,\mathrm{Mb}$ steps in real $B = 4$ tumors with actual ABSOLUTE and AscatNGS copy-number segments confirms that whenever the selected step has actual copy number $L = 2$ ($d = 2$), unit-step $w_{\mathrm{seg}}(B) \le 0.50$ sensitivity collapses to **`1/94` (`1.1%`) in TCGA** and **`1/74` (`1.4%`) in CPTAC-3** (even inside the low-amplitude subgroup: `0/20` TCGA, `1/50` CPTAC-3), versus **`134/180` (`74.4%`)** and **`28/35` (`80.0%`)** when actual $L = 3$ ($d = 1$).

---

## 2. Three-Cohort Audited Benchmarks (`N = 10,428` Patients; `21,396` Patient-Gene Rows)

Evaluated across 35 selected genes (15 oncogene class, 20 TSG class) in three selected cohorts (full zero-PHI tables in [`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/) — note that cohort, assay, mutation spectrum, and reference caller co-vary across sources):

### A. Primary 1-Variant-Per-Patient E1 (Minor-Allele LOH) Discrimination

| Cohort (Selected Genes / Reference Caller) | Primary N (E1 LOH) | `wt_loss_sig` AUC (AP) | `w_seg` Step+ N / AUC (AP) | Raw VAF / Raw `.seg` AUC | Step-Absent `wt_loss_sig` AUC | Step+ `w_seg ≤ 0.50` Prev Err (w/ Ploidy $B$) |
|---|---:|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (32 projects; SNP6 CBS / ABSOLUTE) | 6,485 (2,375) | **0.843** (0.785) | 5,226 / 0.852 (0.760) | 0.694 / 0.842 (AP 0.841) | 0.718 (n=1,259) | +12.1 pp (`−2.4 pp`) |
| **CPTAC-3 GDC** (21 site labels; exact aliquots; GATK4 / AscatNGS) | 1,425 (512) | **0.914** (0.879) | 1,089 / 0.892 (0.840) | 0.787 / 0.793 | 0.896 (n=336) | +14.7 pp (`+0.4 pp`) |
| **MSK-IMPACT FFPE** (NSCLC 3 oncogenes; GENIE .seg / FACETS) | 2,518 (487) | **0.849** (0.621) | 1,880 / **0.883** (0.705) | 0.716 / 0.655 | 0.844 (n=638) | +13.0 pp (`+2.4 pp`) |

- **Balanced TCGA comparator note:** In pooled TCGA, `wt_loss_sig` improves on raw VAF by `+0.148` (95% CI `+0.139` to `+0.157`; wins in `30/30` projects with $N \ge 20$, `28/28` plotted with $\ge 5$ pos/neg [median gain `+0.138`], `24/24` with $\ge 20$ events), while matching raw `.seg` AUC (`0.843` vs. `0.842`, $\Delta = +0.0001$, NS) with lower pooled AP (`0.785` vs. `0.841`). In CPTAC-3 ($N \ge 20$), `wt_loss_sig` achieves `7` wins, `1` exact tie (`1.000`), and `1` loss vs. raw VAF.
- **Copy-state subgroups:** On $B = 2, C = 2$ (2:0 vs. 1:1), raw `.seg` drops to `0.641` (TCGA), `0.459` (CPTAC-3), and `0.512` (MSK), while `wt_loss_sig` / raw VAF / step+ `w_seg` achieve `0.777 / 0.764 / 0.847` (TCGA), `0.890 / 0.903 / 0.874` (CPTAC-3 — raw VAF leads), and `0.876 / 0.874 / 0.898` (MSK). On $C \ge 3$ gained loci, `wt_loss_sig` / step+ `w_seg` reach `0.827 / 0.848` (TCGA), `0.899 / 0.918` (CPTAC-3), and `0.861 / 0.900` (MSK).
- **Selection sensitivity:** Across 20 random 1-variant-per-patient draws and all 21,396 patient-gene rows, `wt_loss_sig` remains consistent (`TCGA` depth-first `0.843` vs. random mean `0.853`, all-rows `0.848`; `CPTAC-3` `0.914` vs. `0.901`, all-rows `0.884`; `MSK` `0.849`).

### B. Zero-Training Score vs. Supervised ML & Training-Mix Sensitivity

- Within a single cohort, 11-feature `HGB-Seg` outperforms `wt_loss_sig` (`TCGA` 32-fold LOCO-CV `0.946` vs. `0.843`; `CPTAC-3` 5-fold CV `0.938` vs. `0.914`; `MSK` 5-fold CV `0.893` vs. `0.849`).
- Across cohorts zero-shot, performance depends strongly on **both** training gene/cancer composition and cohort/assay differences: all-TCGA `LogReg` (`0.804`), `PolyLogReg` (`0.772`), and `HGB-Seg` (`0.820`) trail `wt_loss_sig` (`0.849`) on MSK, whereas restricting TCGA `LogReg` to the same three genes (`KRAS`/`EGFR`/`MET`, $n = 418$) reaches `0.851` ($\Delta = +0.002$, NS; though predicted prevalence collapses to `5.8%` vs. `19.3%` observed) and CPTAC-trained `PolyLogReg` reaches `0.858` on MSK. On step-positive MSK cases ($n = 1,880$), conditional `w_seg` (`0.883`) exceeds matched `wt_loss_sig` (`0.848`) and all transferred TCGA models (`0.657–0.859`).
- **Calibration & prevalence non-transportability:** Unadjusted step-positive `w_seg ≤ 0.50` overestimates prevalence by `+12.1` to `+14.7 pp`; cross-cohort Rogan–Gladen residuals span `−12.8` to `+14.4 pp`; and zero-shot ML prevalence errors span `−13.6` to `+14.9 pp`.

---

## 3. Installation & Quickstart

```bash
pip install "git+https://github.com/herndoch/seg-vaf-loh.git@v0.4.0"
```

Requires Python `>=3.10`, `numpy>=1.22`, and `pandas>=1.5`.

### Command-Line Usage

```bash
# Standard summary-data scoring (GENIE / cBioPortal / native GDC .seg supported)
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets target_mutations.tsv \
  --out scored_loh.tsv

# Optional: supply external autosomal baseline B (--ploidy-col) for unit-step adjustment
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets target_mutations_with_ploidy.tsv \
  --ploidy-col modal_B \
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

## 4. Documented Limitations & Built-In Guardrails (`v0.4.0`)

- **WGD / high ploidy & step multiplicity:** Step-positive `w_seg ≤ 0.50` FPR rises from `16.7%` (WGD=0) to `41.3%` (WGD=1) and `53.5%` (WGD≥2) in TCGA (`15.2% → 30.6%` in MSK). Signed WGD mean errors near zero under `w_seg_ploidy` conceal substantial absolute scatter (`MAE 0.53` TCGA, `1.78` CPTAC-3, `0.69` MSK) and severe sensitivity collapse (`1.1%–1.4%`) when actual $L = 2$ in $B = 4$ tumors.
- **Low purity (`<20%`) and subclonality:** `w_seg` sensitivity drops from `87.3%` (FACETS clonal) to `59.1%` (subclonal; `56.3%` at CCF `< 0.8`) and `33.3%` below `20%` purity in MSK.
- **VAF-derived `W*` circularity warning:** Never validate `wt_loss_sig` against a VAF-derived wild-type cutoff ($W^* \le 0.50$) as independent biological proof of sequence-specific WT absence; shared VAF creates substantial mechanical circularity (`+0.130` AUC in constrained VAF-shuffle simulations).
- **Input validation (`v0.4.0`):** Rejects blank-ID joins, preserves leading-zero string IDs during streaming, normalizes integral float chromosomes (`1.0 → 1`), flags non-autosomal chromosomes (`non_autosomal_flag`), rejects column collisions and non-finite (`±inf`) external purities, validates `ploidy_col` upfront, and flags extreme focal amplicons (`extreme_r_flag`) and inconsistent read counts (`count_inconsistent_flag`).

---

## 5. Testing, Citation & License

```bash
python -m unittest discover -s tests -v   # 19 unit, Proposition 2, edge-case & CSV schema tests
```

See [`CHANGELOG.md`](CHANGELOG.md) and [`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/) for full zero-PHI aggregate tables. (`paper/paper.md` is an in-progress draft reserved pending JOSS public-development duration and research-impact requirements.) MIT License.
