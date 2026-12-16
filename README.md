# `seg-vaf-loh`

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Rank driver-locus loss of heterozygosity (LOH) using only standard copy-number segments (`.seg`) and somatic mutation VAFs — no BAMs or germline SNPs required.**

**▶ [Launch Live Interactive Explainer](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)** · **[6-Module Proof Workbench](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/proof_workbench.html)** · **[Visual Guide (`docs/INTUITION.md`)](docs/INTUITION.md)** · **[Audited Benchmarks (`docs/BENCHMARKS.md`)](docs/BENCHMARKS.md)**

[![Visual Intuition: Cell-Level Copy Accounting in seg-vaf-loh](docs/cell_drawing_intuition.png)](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)

> *Research-only ranking tool (`v0.4.1`): designed to enrich for LOH in summary cohorts (e.g., GENIE / cBioPortal) when BAMs or germline BAFs are unavailable — not a clinical caller, aneuploid wild-type copy counter, or prevalence estimator. When raw BAMs/BAFs exist, use FACETS, ASCAT, ABSOLUTE, or PureCN.*

---

## The Core Idea

Multiplying the locus total DNA ratio (`R_seg = 2^(log2_ratio)`) by the non-mutant read fraction (`1 − VAF`) crosses out mutant copies identically, leaving only surviving wild-type DNA relative to the genome baseline:

```text
wt_loss_sig = 1 - R_seg * (1 - VAF)            # missing wild-type signal (mutant gain cancels!)
w_seg       = 2 - 2 * wt_loss_sig / p_seg      # purity-scaled wild-type estimate (diploid baseline)
```

```text
50% purity (1 normal cell + 1 diploid tumor cell) -> Baseline = (W W) + (W W) = 4 copies
Multiplying R_seg by (1 - VAF) crosses out mutant copies (M -> X), leaving only wild-type (W):

  1:1  NO LOH:      ( W W ) + ( W X )         -> 3 W / 4  (wt_loss_sig = 0.25, w_seg = 1.0)
  4:1  Amp, NO LOH: ( W W ) + ( W X X X X )   -> 3 W / 4  (wt_loss_sig = 0.25, w_seg = 1.0) <- gain cancels
  2:0  CN-LOH:      ( W W ) + ( X X )         -> 2 W / 4  (wt_loss_sig = 0.50, w_seg = 0.0)
  4:0  Amp LOH:     ( W W ) + ( X X X X )     -> 2 W / 4  (wt_loss_sig = 0.50, w_seg = 0.0) <- gain cancels

Whole-genome doubling limit (Proposition 2, B = 4):
  Twin A (50% pure, 2:2 NO LOH, 4->3 step):   W left = 4/6  = 2/3,  step drop = 1/6
  Twin B (20% pure, 4:0 LOH,    4->2 step):   W left = 8/12 = 2/3,  step drop = 2/12 = 1/6
  -> Identical summary .seg + VAF inputs despite opposite true wild-type states (W = 2 vs W = 0).
```

See **[`docs/INTUITION.md`](docs/INTUITION.md)** for the stacked-bar visual atlas and step-by-step derivation, or open the **[live interactive explainer](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)**.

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

## Validation & Technical Details

<details>
<summary><strong>Audited Three-Cohort Benchmarks (N = 10,428 patients — TCGA, CPTAC-3, MSK-IMPACT)</strong></summary>

<br>

| Cohort (Reference Caller) | N (E1 LOH) | `wt_loss_sig` AUC (AP) | `w_seg` Step+ N / AUC (AP) | Raw VAF / Raw `.seg` AUC | Step+ `w_seg ≤ 0.50` Prev Err (w/ B) |
|---|---:|---:|---:|---:|---:|
| **TCGA PanCanAtlas** (SNP6 CBS / ABSOLUTE) | 6,485 (2,375) | **0.843** (0.785) | 5,226 / 0.852 (0.760) | 0.694 / 0.842 (AP 0.841) | +12.1 pp (`−2.4 pp`) |
| **CPTAC-3 GDC** (GATK4 / AscatNGS) | 1,425 (512) | **0.914** (0.879) | 1,089 / 0.892 (0.840) | 0.787 / 0.793 | +14.7 pp (`+0.4 pp`) |
| **MSK-IMPACT FFPE** (GENIE .seg / FACETS) | 2,518 (487) | **0.849** (0.621) | 1,880 / **0.883** (0.705) | 0.716 / 0.655 | +13.0 pp (`+2.4 pp`) |

- **Copy-neutral LOH (`B=2, C=2`):** Raw `.seg` drops to `0.641` (TCGA), `0.459` (CPTAC-3), and `0.512` (MSK), while `wt_loss_sig` achieves `0.777`, `0.890`, and `0.876`.
- **Two-copy WGD step collapse (`B=4, L=2`):** Unit-step `w_seg(B) ≤ 0.50` detects only `1/94` (`1.1%`) in TCGA and `1/74` (`1.4%`) in CPTAC-3 (vs. `74.4%` / `80.0%` when `L=3`); reference `d=2` recovers `83.0%` / `87.8%` sensitivity at `14.7%` / `28.2%` FPR.
- **Zero-shot ML comparison:** Across 30 TCGA→MSK step-positive models, AUCs span `0.657–0.872` vs. conditional `w_seg` `0.883` (`Δ = +0.011` vs. top `HGB+sig`, NS) with non-transportable prevalence (`−15.5` to `+14.9 pp`).

![Graphical Abstract — seg-vaf-loh v0.4.1](docs/seg_vaf_loh_graphical_abstract.png)

Full derivations, subgroup CIs, and failure-mode tables: **[`docs/BENCHMARKS.md`](docs/BENCHMARKS.md)** · Zero-PHI CSVs: **[`benchmarks/pancancer_3platform/`](benchmarks/pancancer_3platform/)**.

</details>

<details>
<summary><strong>Known Limitations &amp; Built-In Guardrails (v0.4.1)</strong></summary>

<br>

- **Whole-genome doubling:** Unadjusted `w_seg` has exact unit-step bias `2 − B` (`WGD≥1` FPR rises to `41%–54%` in TCGA, `31%` in MSK); ploidy-adjusted `w_seg_ploidy` retains high absolute scatter (`MAE 0.53–1.78`) and cannot resolve `L = 2` steps.
- **Low purity &amp; subclonality:** MSK `w_seg` sensitivity drops to `33.3%` below `20%` purity and `56.3%` below `CCF = 0.8`.
- **No VAF-derived circular validation:** Do not treat VAF-derived `W* ≤ 0.50` as independent biological proof of sequence-specific WT absence (shared VAF inflates AUC mechanically).
- **Input guardrails (`v0.4.1`):** Rejects blank-ID joins, metric/segment column alias collisions, non-finite external purities, and missing `ploidy_col`; preserves leading-zero IDs and flags non-autosomal loci, extreme amplicons, and inconsistent read counts.

</details>

---

## Testing, Reproducibility & License

```bash
python -m unittest discover -s tests -v   # 20 unit, Proposition 2, alias-collision & strict CSV tests
```

See [`CHANGELOG.md`](CHANGELOG.md), [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md), [`benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md`](benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md), and [`benchmarks/pancancer_3platform/reproducibility/`](benchmarks/pancancer_3platform/reproducibility/). MIT License.
