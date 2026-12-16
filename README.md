# `seg-vaf-loh`

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Zero-training LOH ranking from continuous copy-number segments (`.seg`) and somatic mutation VAFs — audited across 10,428 patients in TCGA, CPTAC-3, and MSK-IMPACT.**

**[Interactive Explainer](https://herndoch.github.io/seg-vaf-loh/)** · **[6-Module Proof Workbench](https://herndoch.github.io/seg-vaf-loh/proof_workbench.html)** · **[Visual Guide](docs/INTUITION.md)** · **[Full Benchmarks & Formal Proof](docs/BENCHMARKS.md)**

![Graphical Abstract — seg-vaf-loh v0.4.1](docs/seg_vaf_loh_graphical_abstract.png)

> **Research-Only Scope (`v0.4.1`):** `seg-vaf-loh` outputs summary-data ranking scores (`wt_loss_sig`, conditional step-scaled `w_seg`, optional `--ploidy-col` `w_seg_ploidy`) for enriching minor-allele LOH when downstream analysts have only `.seg` files and somatic VAFs. **Not** a clinical caller, an absolute wild-type copy counter in aneuploid tumors, a mutation-timing estimator, or a calibrated prevalence estimator. When BAMs or germline BAFs are available, use FACETS, ASCAT, ABSOLUTE, or PureCN.

---

## Quickstart

```bash
pip install "git+https://github.com/herndoch/seg-vaf-loh.git@v0.4.1"
```

```bash
# CLI (GENIE / cBioPortal / native GDC .seg supported; optional --ploidy-col)
seg-vaf-loh --seg data_cna_hg19.seg --targets target_mutations.tsv --out scored_loh.tsv
```

```python
from seg_vaf_loh import score_dataframe

scored = score_dataframe(targets_df, seg_df, ploidy_col=None)
```

Requires Python `>=3.10`, `numpy>=1.22`, and `pandas>=1.5`. Run `python examples/run_synthetic_demo.py` for an end-to-end synthetic check.

---

## How It Works

Multiplying the locus DNA ratio $R_{\mathrm{seg}} = 2^{\Delta\log_2}$ by $(1 - \mathrm{VAF})$ strips out mutant copies identically, leaving only wild-type dosage relative to the genome baseline $B$:

$$\mathrm{wt\_loss\_sig} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \frac{p(B - W)}{2(1 - p) + pB}, \qquad w_{\mathrm{seg}} = 2 - \frac{2\cdot\mathrm{wt\_loss\_sig}}{p_{\mathrm{seg}}} = 2 - \frac{B - W}{B - L}$$

```text
50% purity (1 normal cell + 1 diploid tumor cell) -> Baseline = (W W) + (W W) = 4 copies
Multiplying R_seg by (1 - VAF) crosses out mutant copies (M -> X), leaving only wild-type (W):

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
<summary><strong>Expand 4-panel cell-accounting diagram</strong> (full stacked-bar atlas &amp; derivations in <a href="docs/INTUITION.md"><code>docs/INTUITION.md</code></a>)</summary>

<br>

![Visual Intuition: Cell-Level Copy Accounting in seg-vaf-loh](docs/cell_drawing_intuition.png)

</details>

---

## Audited Benchmarks (`N = 10,428` Patients)

Primary 1-variant-per-patient discrimination against caller-defined minor-allele LOH (`E1: n_minor == 0`):

| Cohort (Reference Caller) | N (E1 LOH) | `wt_loss_sig` AUC (AP) | `w_seg` Step+ N / AUC (AP) | Raw VAF / Raw `.seg` AUC | Step+ `w_seg ≤ 0.50` Prev Err (w/ $B$) |
|---|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (SNP6 CBS / ABSOLUTE) | 6,485 (2,375) | **0.843** (0.785) | 5,226 / 0.852 (0.760) | 0.694 / 0.842 (AP 0.841) | +12.1 pp (`−2.4 pp`) |
| **CPTAC-3 GDC** (GATK4 / AscatNGS) | 1,425 (512) | **0.914** (0.879) | 1,089 / 0.892 (0.840) | 0.787 / 0.793 | +14.7 pp (`+0.4 pp`) |
| **MSK-IMPACT FFPE** (GENIE .seg / FACETS) | 2,518 (487) | **0.849** (0.621) | 1,880 / **0.883** (0.705) | 0.716 / 0.655 | +13.0 pp (`+2.4 pp`) |

- **Comparator nuance:** In pooled TCGA, raw `.seg` matches AUC (`0.842`, AP `0.841`) but fails on diploid copy-neutral LOH (`B=2, C=2` AUC `0.641` vs. `wt_loss_sig` `0.777`; CPTAC-3 `0.459` vs. `0.890`; MSK `0.512` vs. `0.876`).
- **Two-copy WGD step collapse (`B = 4, L = 2`):** Unit-step `w_seg(B) ≤ 0.50` detects only **`1/94` (`1.1%`)** in TCGA and **`1/74` (`1.4%`)** in CPTAC-3 (vs. `74.4%` / `80.0%` when `L = 3`); reference `d = 2` recovers `83.0%` / `87.8%` sensitivity at **`14.7%` / `28.2%` FPR**.
- **Supervised ML transfer:** Within-cohort `HGB-Seg` leads (`0.893–0.946`), but zero-shot transfer varies sharply with training composition (`0.657–0.872` across 30 TCGA→MSK step-positive models vs. `w_seg` `0.883`, `Δ = +0.011` vs. top `HGB+sig`, NS) with non-transportable prevalence (`−15.5` to `+14.9 pp`).

Full subgroup breakdowns, paired CIs, and formal derivations: **[`docs/BENCHMARKS.md`](docs/BENCHMARKS.md)** · Aggregate CSVs: **[`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/)**.

---

## Key Limitations & Guardrails (`v0.4.1`)

- **Whole-genome doubling:** Unadjusted `w_seg` has exact unit-step bias `2 − B` (`WGD≥1` FPR rises to `41%–54%` in TCGA, `31%` in MSK); even ploidy-adjusted `w_seg_ploidy` retains high absolute scatter (`MAE 0.53–1.78`) and cannot resolve `L = 2` steps.
- **Low purity & subclonality:** MSK `w_seg` sensitivity drops to `33.3%` below `20%` purity and `56.3%` below `CCF = 0.8`.
- **No VAF-derived circular validation:** Do not treat VAF-derived $W^* \le 0.50$ as independent biological proof of sequence-specific WT absence (shared VAF inflates AUC mechanically).
- **Input guardrails:** Rejects blank-ID joins, metric/segment column alias collisions, non-finite external purities, and missing `ploidy_col`; preserves leading-zero IDs and flags non-autosomal loci, extreme amplicons, and inconsistent read counts.

---

## Testing, Reproducibility & License

```bash
python -m unittest discover -s tests -v   # 20 unit, Proposition 2, alias-collision & strict CSV tests
```

See [`CHANGELOG.md`](CHANGELOG.md), [`benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md`](benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md), and [`benchmarks/pancancer_3platform/reproducibility/`](benchmarks/pancancer_3platform/reproducibility/). (`paper/paper.md` is an in-progress draft pending JOSS development-history criteria.) MIT License.
