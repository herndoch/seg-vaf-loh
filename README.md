# `seg-vaf-loh`

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Exploratory summary-data LOH ranking from continuous copy-number segments (`.seg`) and somatic mutation VAFs — audited across 10,428 pan-cancer tumors.**

![Graphical Abstract — seg-vaf-loh v0.3.0](docs/seg_vaf_loh_graphical_abstract.png)

> **Scientific Scope (`v0.3.0`):** `seg-vaf-loh` computes **zero-training, summary-data ranking scores** (`wt_loss_sig`, conditional `w_seg`, and optional ploidy-adjusted `w_seg_ploidy`) for enriching driver-locus loss of heterozygosity (LOH) when only continuous `.seg` files and somatic VAFs are available (e.g., AACR Project GENIE, cBioPortal, GDC open summaries). **It is NOT a clinical LOH caller, an absolute wild-type copy-number measurement in aneuploid tumors, or a calibrated cohort LOH prevalence estimator.** When raw BAMs or germline BAFs are available, use allele-specific callers such as FACETS, ASCAT, ABSOLUTE, or PureCN.

---

## 1. Mathematical Basis & Joint `(B, L)` Identifiability Boundary

Let $p$ be tumor purity, $C = M + W$ local tumor total copy number (mutant $M$, wild-type $W$), $B$ autosomal modal copy number ($B = 2$ in diploid genomes), $L$ the copy number of the selected deletion step, and $D(x) = 2(1 - p) + px$ mixed tumor-normal copy dosage. Under this clonal mixture model:

$$R_{\mathrm{seg}} = \frac{D(C)}{D(B)}, \qquad \mathrm{VAF} = \frac{pM}{D(C)}$$

Multiplying $R_{\mathrm{seg}}$ by $(1 - \mathrm{VAF})$ cancels total copy number ($C$) and mutant copies ($M$) identically:

$$\boxed{\mathrm{wt\_loss\_sig} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \frac{p(B - W)}{D(B)}}$$

1. **`wt_loss_sig` (Primary Portable Ranking Score):** Requires **zero** free parameters, **zero** other panel SNVs, and **no** deletion step. It directly measures *sequence-specific wild-type allele depletion* ($B - W$).
2. **`w_seg` (Conditional Diploid-Referenced Heuristic):** Using $\ge 5\,\mathrm{Mb}$ downward segments ($\Delta\log_2 \in [-0.75, -0.15]$) to form $p_{\mathrm{seg}} = 2(1 - 2^{\Delta\log_2\text{ loss}}) = 2p(B - L)/D(B)$:
   $$w_{\mathrm{seg}} = 2 - \frac{2\cdot\mathrm{wt\_loss\_sig}}{p_{\mathrm{seg}}} = 2 - \frac{B - W}{B - L}$$
   For a single-copy step ($L = B - 1$), this yields an exact structural ploidy bias even at infinite depth:
   $$\boxed{w_{\mathrm{seg}} - W = 2 - B}$$
   Empirical bias across **10,428 real tumors** closely matches this prediction (`−0.22` to `−0.25` at $B=2$, `−0.91` to `−1.39` at $B=3$, `−1.25` to `−2.22` at $B=4$).
3. **`w_seg_ploidy` & `p_seg_ploidy` (Optional `v0.3.0` `--ploidy-col` Mode):** When external modal ploidy $B$ is supplied, the exact single-step transform $w_{\mathrm{seg}}(B) = w_{\mathrm{seg}} + (B - 2)$ and $p_{\mathrm{seg}}(B) = p_{\mathrm{seg}}/[1 - \frac{B-2}{2}p_{\mathrm{seg}}]$ collapses mean WGD bias to `~0.0` copies (`+0.01` TCGA, `−0.11` CPTAC-3, `+0.01` MSK) and halves false-positive rates (`28.2% → 12.7%` TCGA; `21.2% → 10.9%` MSK). **However, `(B, L)` remain jointly unidentifiable without BAF:** `12.3%–26.2%` of tetraploid ($B = 4$) tumors carry two-copy pre-WGD `4 → 2` steps ($B - L = 2$), where single-step adjustment loses sensitivity (`0–1.3%`).

---

## 2. Pan-Cancer Multi-Platform Validation (`N = 10,428` Patients; `21,396` Variants)

Preregistered, zero-leakage evaluation across **35 canonical drivers (15 oncogenes + 20 tumor suppressors)**, **3 completely distinct platforms**, and **3 independent allele-specific callers** (full zero-PHI tables in [`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/)):

### A. Headline 1-Variant-Per-Patient Discrimination

| Cohort & Platform | Upstream `.seg` Provenance | Truth Caller | Patients (LOH) | `wt_loss_sig` AUC (AP) | `w_seg` AUC (AP) | Raw VAF AUC | Raw `.seg` AUC | `w_seg ≤ 0.50` Prev Error |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (32 cancers) | **Pure total-intensity SNP6 CBS (0% BAF)** | ABSOLUTE | 6,485 (2,375) | **0.843** (0.785) | 0.852 (0.760) | 0.694 | 0.842 | +12.1 pp (`−2.4 pp` w/ $B$) |
| **CPTAC-3 GDC** (21 sites, exact aliquots) | WGS/WES `GATK4 CNV` | AscatNGS | 1,425 (512) | **0.914** (0.879) | 0.892 (0.840) | 0.787 | 0.793 | +14.7 pp (`+0.4 pp` w/ $B$) |
| **MSK-IMPACT FFPE** (4 clinical panels) | GENIE 20.0 clinical `.seg` | FACETS | 2,518 (487) | **0.849** (0.621) | **0.883** (0.705) | 0.716 | 0.655 | +13.0 pp (`+2.4 pp` w/ $B$) |

- **Pan-cancer portability:** `wt_loss_sig` outperforms raw VAF in **`28/28` TCGA cancer types** ($\ge 20$ patients; median gain `+0.148`) and **`8/9` CPTAC-3 organ sites** (`Brain 0.970`, `Lung 0.941`, `Pancreas 0.937`, `Kidney 0.908`, `Stomach 0.902`).
- **Rescues `.seg`-blind concealed copy states:** In strictly diploid ($B = 2$) 2-copy CN-LOH (`2:0 vs 1:1`), raw `.seg` fails (`0.459` CPTAC-3, `0.512` MSK, `0.641` TCGA) while `wt_loss_sig` / `w_seg` achieve **`0.890 / 0.874`** (CPTAC-3), **`0.876 / 0.898`** (MSK), and **`0.777 / 0.847`** (TCGA). In $\ge 3$-copy gained LOH, `w_seg` reaches **`0.848`** (TCGA), **`0.918`** (CPTAC-3), and **`0.900`** (MSK).
- **Biological endpoint insight (`E1` vs `E2`):** `37.4%` of TCGA oncogene chromosomal LOH (`n_minor == 0`) cases—vs. `20.7%` of TSG cases—are post-duplication mutations that still retain wild-type copies ($W^* > 0.50$). Evaluated against true sequence-specific WT absence ($W^* \le 0.50$), `wt_loss_sig` rises from **`0.747 → 0.911`** across 5,004 TCGA oncogenes (`BRAF 0.970`, `PIK3CA 0.937`, `ALK 0.897`) and **`0.800 → 0.909`** in CPTAC-3 oncogenes.

### B. Zero-Training Mixture Identity vs. Fair Supervised ML Under Platform Shift

| Evaluation Regime | `wt_loss_sig` (0 params) | `LogReg (VAF, Δlog₂)` | `PolyLogReg (VAF, Δlog₂)` | `HGB-Seg` (11 `.seg`+VAF) |
|---|---:|---:|---:|---:|
| **TCGA 32-fold LOCO-CV** (within SNP6) | 0.843 | 0.873 | 0.897 | **0.946** |
| **CPTAC-3 5-fold CV** (within WGS/WES) | 0.914 | 0.902 | 0.921 | **0.938** |
| **MSK 5-fold CV** (within FFPE panels) | 0.849 | 0.853 | 0.861 | **0.893** |
| **Zero-Shot: TCGA → CPTAC-3** | **0.914** | 0.904 | 0.886 | 0.898 |
| **Zero-Shot: TCGA → MSK FFPE** | **0.849** (`w_seg`: **0.883**) | 0.804 | 0.772 | 0.820 |
| **Zero-Shot: CPTAC-3 → MSK FFPE** | 0.849 (`w_seg`: **0.883**) | 0.841 | **0.858** | 0.821 |
| **Zero-Shot: MSK FFPE → TCGA** | 0.843 | 0.860 | 0.883 | **0.912** |

*\*Within-platform gradient-boosted models leverage genome-wide `.seg` features (`homdel_min_R`, `frac_loss_seg`, `seg_iqr`) to beat `wt_loss_sig` inside a single assay, but degrade significantly when transferred zero-shot onto clinical FFPE panels (`0.820–0.821`), where zero-training `wt_loss_sig` (`0.849`) and `w_seg` (`0.883`) remain robust.*

---

## 3. Installation & Quickstart

```bash
pip install git+https://github.com/herndoch/seg-vaf-loh.git
```

### Command-Line Usage

```bash
# Standard summary-data scoring (GENIE / cBioPortal / native GDC .seg supported)
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets target_mutations.tsv \
  --out scored_loh.tsv

# Optional: supply known autosomal modal ploidy (B) to remove single-step WGD bias
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets target_mutations_with_ploidy.tsv \
  --ploidy-col modal_B \
  --out scored_loh_ploidy.tsv
```

### Python API

```python
import pandas as pd
from seg_vaf_loh import score_dataframe, infer_loh_from_files

# In-memory DataFrame scoring
scored = score_dataframe(targets_df, seg_df, ploidy_col=None)

# Streaming large GENIE / TCGA / GDC .seg files
scored = infer_loh_from_files(
    seg_path="data_cna_hg19.seg",
    targets_path="target_mutations.tsv",
    output_path="scored_loh.tsv",
    overlap_policy="narrowest",
)
```

Run the self-contained synthetic demo (reproducing diploid recovery, exact `w_seg − W = 2 − B` bias, and `--ploidy-col` recovery):

```bash
python examples/run_synthetic_demo.py
```

---

## 4. Known Failure Modes & Honest Limitations

- **Whole-genome doubling / high ploidy:** `w_seg ≤ 0.50` FPR doubles to triples in WGD tumors (`16.7% → 41.3% → 53.5%` in TCGA; `15.2% → 30.7% → 40.0%` in MSK). Never use unadjusted `w_seg ≤ 0.50` for cohort prevalence estimation (`+12.1` to `+14.7 pp` overestimation across all three platforms; Rogan–Gladen transfer fails by `−12.8` to `+14.4 pp`).
- **Low purity (`<20%`) and subclonal mutations (`CCF < 0.8`):** `w_seg` drops sharply in low-purity tumors and subclonal mutations (`87.3%` clonal vs. `59.1%` subclonal sensitivity in MSK).
- **Focal high-level amplifications:** Extreme amplicons ($R_{\mathrm{seg}} \gg 10$) drive `wt_loss_sig` strongly negative; if fitting downstream parametric models (e.g., logistic regression), winsorize `wt_loss_sig` or model `seg_dlog2` on the log2 scale.
- **Upstream `.seg` provenance:** While TCGA SNP6 CBS `.seg` (`DNAcopy`) is strictly BAF-free, GDC `GATK4 ModelSegments` workflows may incorporate allelic counts upstream when placing segment breakpoints.

---

## 5. Development, Testing & Citation

```bash
python -m unittest discover -s tests -v   # 11 unit, WGD-bias, ploidy-recovery & edge-case tests
```

See [`CHANGELOG.md`](CHANGELOG.md), [`paper/paper.md`](paper/paper.md), and [`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/) for full zero-PHI aggregate results. MIT License.
