# `seg-vaf-loh`

[![CI](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml/badge.svg)](https://github.com/herndoch/seg-vaf-loh/actions/workflows/ci.yml)

**Estimate whether a tumor lost its normal (wild-type) copy at a driver gene using only standard `.seg` copy-number files and somatic mutation VAFs — no BAMs or germline SNPs required.**

**▶ [Open the Live Interactive Explainer](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)** · **[6-Module Proof Workbench](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/proof_workbench.html)** · **[Visual Guide](docs/INTUITION.md)** · **[Validation & Benchmarks](docs/BENCHMARKS.md)**

[![Visual Intuition: Cell-Level Copy Accounting in seg-vaf-loh](docs/cell_drawing_intuition.png)](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)

---

## How It Works (The 2-Line Idea)

Multiplying a gene's total DNA ratio (`R_seg`) by the non-mutant read fraction (`1 − VAF`) crosses out all mutant copies (`M`), leaving only the surviving wild-type (`W`) DNA:

```text
50% purity (1 normal cell + 1 diploid tumor cell) -> Baseline = (W W) + (W W) = 4 copies
Cross out every mutant copy (M -> X) and count surviving wild-type copies (W):

  1:1  NO LOH:      ( W W ) + ( W X )         -> 3 W / 4  (wt_loss_sig = 0.25, w_seg = 1.0)
  4:1  Amp, NO LOH: ( W W ) + ( W X X X X )   -> 3 W / 4  (wt_loss_sig = 0.25, w_seg = 1.0) <- mutant gain cancels
  2:0  CN-LOH:      ( W W ) + ( X X )         -> 2 W / 4  (wt_loss_sig = 0.50, w_seg = 0.0)
  4:0  Amp LOH:     ( W W ) + ( X X X X )     -> 2 W / 4  (wt_loss_sig = 0.50, w_seg = 0.0) <- mutant gain cancels
```

- **`wt_loss_sig = 1 − R_seg × (1 − VAF)`** — missing wild-type DNA signal relative to the genome baseline.
- **`w_seg = 2 − 2 × wt_loss_sig / p_seg`** — purity-scaled estimate of remaining tumor wild-type copies using a deleted segment elsewhere (`p_seg`) as a purity dipstick.

Try it interactively in the **[Live Explainer](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)** or read the full step-by-step walkthrough in **[`docs/INTUITION.md`](docs/INTUITION.md)**.

---

## Quickstart

```bash
pip install "git+https://github.com/herndoch/seg-vaf-loh.git@v0.4.1"
```

```bash
# CLI (supports GENIE, cBioPortal, and native GDC .seg files)
seg-vaf-loh --seg data_cna_hg19.seg --targets target_mutations.tsv --out scored_loh.tsv
```

```python
from seg_vaf_loh import score_dataframe

scored = score_dataframe(targets_df, seg_df, ploidy_col=None)
```

*Research-only exploratory ranking tool (`v0.4.1`): designed to enrich for LOH in summary cohorts when BAMs or germline BAFs are unavailable — not a clinical caller or prevalence estimator.*

---

## Validation, Limitations & Technical Details

<details>
<summary><strong>Audited Validation Across 10,428 Patients (TCGA, CPTAC-3, MSK-IMPACT)</strong></summary>

<br>

Primary 1-variant-per-patient ROC AUC against caller-defined minor-allele LOH (`E1: n_minor == 0`):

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
<summary><strong>Scope, Known Limitations &amp; Input Guardrails (v0.4.1)</strong></summary>

<br>

- **When raw BAMs or germline BAFs are available:** Use dedicated allele-specific callers (FACETS, ASCAT, ABSOLUTE, PureCN).
- **Whole-genome doubling &amp; Proposition 2:** Unadjusted `w_seg` has exact unit-step bias `2 − B` (`WGD≥1` FPR rises to `41%–54%` in TCGA, `31%` in MSK); even with known `B = 4`, two opposite tumors (Twin A `2:2` NO LOH at `50%` purity with `4→3` step vs. Twin B `4:0` LOH at `20%` purity with `4→2` step) yield identical `.seg` + VAF summaries.
- **Low purity &amp; subclonality:** MSK `w_seg` sensitivity drops to `33.3%` below `20%` purity and `56.3%` below `CCF = 0.8`.
- **No VAF-derived circular validation:** Do not treat VAF-derived `W* ≤ 0.50` as independent biological proof of sequence-specific WT absence (shared VAF inflates AUC mechanically).
- **Input guardrails (`v0.4.1`):** Rejects blank-ID joins, metric/segment column alias collisions, non-finite external purities, and missing `ploidy_col`; preserves leading-zero IDs and flags non-autosomal loci, extreme amplicons, and inconsistent read counts.

</details>

<details>
<summary><strong>Testing, Reproducibility &amp; License</strong></summary>

<br>

Requires Python `>=3.10`, `numpy>=1.22`, and `pandas>=1.5`.

```bash
python -m unittest discover -s tests -v   # 20 unit, Proposition 2, alias-collision & strict CSV tests
python examples/run_synthetic_demo.py
```

See [`CHANGELOG.md`](CHANGELOG.md), [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md), [`benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md`](benchmarks/pancancer_3platform/PROTOCOL_AMENDMENTS.md), and [`benchmarks/pancancer_3platform/reproducibility/`](benchmarks/pancancer_3platform/reproducibility/). MIT License.

</details>
