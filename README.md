# seg-vaf-loh

**Exploratory summary-data LOH ranking scores from continuous clinical `.seg` and somatic VAF tables (without raw BAM or explicit BAF inputs).**

![seg-vaf-loh Graphical Abstract](docs/seg_vaf_loh_graphical_abstract.png)

> **Scope & Intended Use (`v0.2.0`):** `seg-vaf-loh` is an **exploratory ranking utility** for prioritizing driver-locus allele-specific LOH enrichment in summary clinical datasets (e.g., cBioPortal, AACR Project GENIE) where raw BAM alignments and explicit BAF tracks are absent. It is **not** a definitive single-patient LOH caller, **not** an absolute wild-type copy-number estimator in aneuploid/whole-genome–doubled (WGD) tumors, and **not** a calibrated cohort LOH prevalence estimator. See [Limitations & Structural Failure Modes](#limitations--structural-failure-modes) and [CHANGELOG.md](CHANGELOG.md).

---

## Mathematical Basis & General Ploidy Bias

Let $p$ be tumor cellular purity, $C = M + W$ be local tumor total copy number (mutant $M$, wild-type $W$), $B$ be the effective autosomal median tumor copy number (normalization baseline), $L$ be the copy number of the selected deletion step, and $D(x) = 2(1 - p) + px$ be the mixed tumor–normal dosage. Under an idealized clonal mixture model, the autosomal-median–recentered copy ratio $R_{\text{seg}} = D(C) / D(B)$ and somatic $\text{VAF} = pM / D(C)$ satisfy:

$$\text{wt\_loss\_sig} \;=\; 1 - R_{\text{seg}}(1 - \text{VAF}) \;=\; \frac{p(B - W)}{D(B)}$$

Total copy number $C$ and mutant copies $M$ cancel identically—requiring **only** the target variant VAF and continuous `.seg` file (no non-target panel SNVs).

1. **Primary Portable Ranking Score (`wt_loss_sig`):**
   - Under a strictly **diploid baseline** ($B = 2,\, D(B) = 2$), $\text{wt\_loss\_sig} = p(1 - W/2)$ ($+p$ for LOH $W = 0$; $+0.5p$ for $W = 1$; $0$ for $W = 2$).
   - Defined for every sample with a valid covering segment (~99% of segmented tumors), without requiring a genome-wide deletion step. No universal binary cutoff is imposed.

2. **Conditional Diploid-Referenced Heuristic (`w_seg`):**
   - For tumors with $\ge 5\text{ Mb}$ downward segments ($-0.75 \le \Delta\log_2 \le -0.15$; intrinsic implied range $p_{\text{seg}} \in [0.198, 0.811]$):
     $$p_{\text{seg}} = 2(1 - 2^{\Delta\log_{2,\text{loss}}}) = \frac{2p(B - L)}{D(B)}, \qquad w_{\text{seg}} = 2 - \frac{2 \cdot \text{wt\_loss\_sig}}{p_{\text{seg}}} = 2 - \frac{B - W}{B - L}$$
   - **Exact Structural Bias Under Aneuploidy / WGD:** For a single-copy downward step ($L = B - 1$),
     $$w_{\text{seg}} - W \;=\; 2 - B$$
     A triploid baseline ($B = 3$) underestimates $W$ by exactly $1$ copy and a tetraploid baseline ($B = 4$) underestimates $W$ by exactly $2$ copies—even at infinite sequencing depth. Accordingly, `w_seg` retains strong *within-cohort ranking discrimination* (ROC AUC `0.917` in WGD MSK tumors) but exhibits large absolute downward bias and elevated false-positive rates (`30.7%` in WGD; `40.0%` at ploidy $\ge 3.5$) at the exploratory threshold `w_seg <= 0.50`.

---

## Independently Audited Benchmarks (`N = 3,044` NSCLC Tumors, Zero Retraining)

All metrics below are independently reconciled, tie-corrected evaluations against allele-specific caller-defined LOH (`nMinor == 0`; `benchmarks/benchmark_summary_zero_phi.csv`).

### Primary Cohort Discrimination

| Cohort (Reference Caller) | Naive (`CNA<0` / `VAF≥0.55`) | Raw VAF | Panel Q75 (No `.seg`) | `.seg Δlog₂` Alone | **`wt_loss_sig` (Primary)** | **`w_seg` (Conditional)** |
|---|---:|---:|---:|---:|---:|---:|
| **MSK-IMPACT FFPE** (`FACETS`; `N = 2,518`, `487` LOH) | AUC `0.574` (AP `0.278`) | `0.713` (`0.355`) | `0.657` (`0.275`) | `0.655` (`0.471`) | **AUC `0.849`** (`0.830–0.868`; AP **`0.621`**) | **AUC `0.883`** (`n=1,880`; `0.864–0.901`; AP **`0.705`**) |
| **NCI GDC WES/WGS** (`ascatNgs`; `N = 526` case join, `39` LOH) | AUC `0.537` (AP `0.126`) | `0.764` (`0.175`) | `0.655` (`0.109`) | `0.736` (`0.434`) | **AUC `0.895`** (`0.822–0.952`; AP **`0.540`**) | **AUC `0.892`** (`n=455`; `0.814–0.949`; AP **`0.523`**) |
| **NCI GDC Exact Aliquot Triples** (`N = 519`, `39` LOH; removes 7 mismatched aliquots) | — | — | — | — | **AUC `0.897`** (AP **`0.600`**) | **AUC `0.894`** (`n=448`; AP **`0.584`**) |

### Key Audited Findings & Heterogeneity
- **Same-patient incremental value of `w_seg` over `wt_loss_sig`:** Demonstrated in MSK (`n = 1,880`: `0.883` vs. `0.848`, $\Delta = +0.035$, 95% CI `+0.024` to `+0.047`), **not** demonstrated in GDC (`n = 455`: `0.892` vs. `0.896`, $\Delta = -0.004$, 95% CI `-0.021` to `+0.013`). In the `638` step-absent quiet MSK genomes where `w_seg` is undefined, `wt_loss_sig` maintains `AUC 0.844`.
- **Per-driver performance & GDC heterogeneity:**
  - **MSK FFPE (`wt_loss_sig` / `w_seg`):** *MET*ex14 (`n=113/71`) `0.861 / 0.814` (AP `0.918 / 0.926`); *KRAS* (`n=1,464/1,029`) `0.834 / 0.857`; *EGFR* (`n=941/780`) `0.824 / 0.859`.
  - **NCI GDC (`wt_loss_sig` / `w_seg`):** *KRAS* (`n=250/199`, `28/39` LOH) `0.947 / 0.934`; *MET*ex14 (`n=13/12`, `5` LOH) `0.600 / 0.686` (very wide CI); *EGFR* (`n=263/244`, `6` LOH) `0.651 / 0.675`. Pooled GDC metrics are driven primarily by *KRAS* and do not constitute robust standalone *MET*-specific validation.
- **Exact copy-state & panel-generation metrics (for the shipped estimators):**
  - **FACETS 2-copy (`2:0` vs. `1:1`):** `wt_loss_sig` `0.896` (`n=1,152`, `176` LOH); `w_seg` `0.916` (`n=702`, `147` LOH; `0.916` restricted strictly to discrete `CNA = 0`).
  - **FACETS $\ge 3$-copy (`≥3:0` vs. `≥3:1+`):** `wt_loss_sig` `0.861` (`n=1,233`, `178` LOH); `w_seg` `0.900` (`n=1,065`, `156` LOH; `0.891` inside `CNA = 0`).
  - **MSK-IMPACT versions (`wt_loss_sig` / `w_seg`):** `IMPACT341` `0.826 / 0.906`; `IMPACT410` `0.852 / 0.856`; `IMPACT468` `0.849 / 0.892`; `IMPACT505` `0.850 / 0.875`.
- **Exploratory threshold `w_seg <= 0.50` is uncalibrated:**
  - **MSK (`n = 1,880`):** Sens `83.9%`, Spec `78.8%`, PPV `52.9%`, NPV `94.5%`; called prevalence `35.1%` vs. reference `22.1%` (**`+12.98 pp` overestimate**).
  - **GDC (`n = 455`):** Sens `81.6%`, Spec `86.3%`, PPV `35.2%` (**`64.8%` false discovery proportion**), NPV `98.1%`; called prevalence `19.3%` vs. reference `8.4%` (**`+10.99 pp` overestimate**). Cross-cohort logistic probability calibration does not transport (`MSK → GDC` intercept `-0.79`; `GDC → MSK` intercept `+0.95`).

---

## Installation & Quickstart

```bash
pip install git+https://github.com/herndoch/seg-vaf-loh.git
```

### Command Line (Supports Native GENIE, cBioPortal, and GDC `.seg` Headers)

```bash
seg-vaf-loh \
  --seg data_cna_hg19.seg \
  --targets driver_mutations.tsv \
  --out driver_loh_scored.tsv
```

`--targets` accepts canonical (`sample_id`, `chrom`, `pos`, `vaf`) or cBioPortal/GENIE/GDC MAF headers (`Tumor_Sample_Barcode`, `Chromosome`, `Start_Position`, `t_alt_count` + `t_depth`/`t_ref_count` with row-wise fallback). Ensure `--seg` and `--targets` share the same genome build (`hg19` or `hg38`).

### Python API

```python
import pandas as pd
from seg_vaf_loh import extract_seg_features, compute_wt_loss_metrics

seg_df = pd.read_csv("data_cna_hg19.seg", sep="\t")
targets_df = pd.read_csv("driver_mutations.tsv", sep="\t")

features = extract_seg_features(seg_df, targets_df, overlap_policy="narrowest")
scored = compute_wt_loss_metrics(features)

# Primary portable ranking score: wt_loss_sig
# Conditional diploid-referenced heuristic: w_seg (defined when p_seg_defined == True)
print(scored[["sample_id", "R_seg", "wt_loss_sig", "p_seg", "w_seg", "exploratory_wseg_flag"]].head())
```

---

## Limitations & Structural Failure Modes

1. **Aneuploidy / WGD bias (`w_seg - W = 2 - B`):** `p_seg` systematically underestimates purity (`-5.6 pp` non-WGD to `-11.3 pp` WGD in MSK; `-20.6` to `-24.4 pp` in GDC), and `w_seg <= 0.50` FPR doubles in WGD tumors (`15.2% → 30.7%`; `40.0%` at ploidy $\ge 3.5$). Do not interpret `w_seg` as absolute wild-type copy number without independent ploidy information.
2. **Low purity & subclonality:** Under default step bounds (`-0.75` to `-0.15`), `p_seg` has a mathematical floor of `0.1975` and is undefined in most low-purity tumors (`<20%`). Sensitivity drops from `87.3%` in clonal mutations to `59.1%` in subclonal mutations (`56.3%` at `CCF < 0.8`).
3. **Not a prevalence estimator:** Uncalibrated cutoffs and Rogan–Gladen corrections fail across cohorts (e.g., MSK-derived Se/Sp applied to GDC yields `-3.04%` untruncated prevalence).
4. **Upstream provenance & endpoint caveats:** Although `seg-vaf-loh` consumes no explicit BAF column, upstream segmentation workflows may incorporate allelic counts (e.g., GDC `GATK4 ModelSegments`), and GENIE MSK segments coincide with MSK-IMPACT 50K tracks. Furthermore, caller-defined `nMinor == 0` does not prove sequence-level wild-type absence (in `107/487` MSK LOH cases, mutations arose after homolog duplication with annotated mutant copies below total copies). When raw BAMs/BAFs are available, use `FACETS`, `ASCAT`, `Sequenza`, or `PureCN`.
5. **Prior art:** The underlying purity/copy/VAF mixture framework builds on established methods including `ABSOLUTE`, `PureCN`, `SGZ`, and `LOHGIC`; `seg-vaf-loh` contributes a lightweight, zero-training summary-table implementation and benchmark.

---

## Running Tests

```bash
python -m unittest discover -s tests -v
```

## License & Citation

Released under the [MIT License](LICENSE).  
If you use `seg-vaf-loh`, please cite `https://github.com/herndoch/seg-vaf-loh` (v0.2.0, Herndon et al., UCSF, 2026).
