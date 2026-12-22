# Visual Intuition, Worked Examples & Explicit Derivation (`v0.4.3`)

This guide pairs cell-level copy accounting (ASCII diagrams + vector figures) with the explicit step-by-step derivation of `wt_loss_sig`, `w_seg`, WGD `3:1`/`4:1` threshold crossings, strict `v0.4.3` abstention boundaries, and Proposition 2 (joint `(B, L)` non-identifiability). Live browser interactive explainer: **[Interactive Explainer](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)** · **[Full 6-Module Proof Workbench](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/proof_workbench.html)**.

![Visual Intuition: Cell-Level Copy Accounting in seg-vaf-loh](cell_drawing_intuition.png)

---

## 1. Symbol & Output Definitions (`v0.4.3`)

All model parameters and `v0.4.3` observables used below:

| Symbol / Output | Plain-English Meaning | Example / `v0.4.3` Guardrail |
|---|---|---|
| **`p`** | **Tumor purity** — fraction of cells in the biopsy that are tumor cells (the rest, `1 − p`, are normal diploid stroma cells with 2 wild-type copies everywhere) | `0.50` (50% tumor, 50% normal) |
| **`W`** | **Tumor wild-type (normal) copies** at the target gene inside each tumor cell *(what we want to know — is `W = 0`?)* | `0` (LOH), `1` (retained), `2` (tetraploid balanced) |
| **`M`** | **Tumor mutant copies** at the target gene inside each tumor cell | `1`, `2`, or `4` |
| **`C`** | **Total tumor copies** at the target gene (`C = M + W`) | `2` (`1:1` or `2:0`), `5` (`4:1`) |
| **`B`** | **Tumor genome baseline** — the typical number of copies across the rest of the tumor's chromosomes | `2` (diploid), `3` (triploid), `4` (tetraploid / WGD) |
| **`L`** | **Copies left at a large deletion elsewhere** in the tumor genome (used to estimate purity) | `1` (`2 → 1` diploid loss), `3` (`4 → 3`), `2` (`4 → 2`) |
| **`R_seg`** | **Observed total DNA ratio** at the target gene from the `.seg` file (`2^(seg_dlog2)`), normalized so `1.00 = genome baseline` | `1.00` (copy-neutral), `1.75` (amplified); `R_seg > 10` sets `extreme_r_flag` |
| **`VAF`** | **Variant Allele Fraction** — fraction of sequencing reads carrying the mutant base | `vaf == 0.0` sets `zero_vaf_flag` & returns `NaN` by default |
| **`wt_loss_sig`** | **Missing wild-type DNA signal** (`1 − R_seg × (1 − VAF)`): gap between observed wild-type DNA and the `1.00` genome baseline | Higher = stronger allelic imbalance (purity- and ploidy-dependent) |
| **`allelic_imbalance_screen_flag`** | Summary-data screening proxy (`wt_loss_sig >= 0.60`, `~extreme_r_flag`); `high_imbalance_vaf_flag` adds `>= 0.75` on both score and VAF | Enriches for LOH, **NOT** physical `W = 0` (crossed by `B = 4` `3:1`/`4:1` at `p >= 2/3`) |
| **`imbalance_screen_stratum`** | Summary-data score & segment-direction stratum (`high_imbalance_loss_seg`, `high_imbalance_near_neutral_seg`, `high_imbalance_gain_seg`, etc.) | Paired with `segment_gain_flag` (`seg_dlog2 >= +0.15`); does NOT claim physical `2:0` CN-LOH |
| **`p_seg` / `p_seg_raw` / `p_seg_status`** | Segment-estimated purity from a `≥ 5 Mb` deletion step in default `loss_step_bounds=(-1.00, -0.15)`: `2 × (1 − R_step)` | Abstains (`NaN`, `abstain_exceeds_diploid_unit_limit`) whenever `p_seg_raw > 1.0` |
| **`w_seg` / `w_seg_status`** | Conditional diploid-referenced heuristic (`B = 2`, `d = 1`): `2 − 2 × wt_loss_sig / p_seg` | Abstains (`NaN`) if step is missing or exceeds diploid unit limit; biased by `2 − B` |
| **`w_seg_ploidy` / `w_seg_ploidy_status`** | Optional ploidy-shifted estimate when external baseline `B` is supplied: `w_seg + (B − 2)` | **Abstains (`NaN`)** whenever `p_seg_ploidy_status != "valid"` (`gt_1`, `denom_le_0.05`, deep step) |

---

## 2. Cell-Level Copy Accounting (ASCII Worked Examples)

Consider a `50%`-purity mixture — **1 Normal cell + 1 Tumor cell**.
Symbols: **`W`** = wild-type allele, **`M`** = mutant allele, **`X`** = mutant allele removed by multiplying by `(1 − VAF)`, and **`_`** = deleted allele.

### Drawing 1 — Diploid Tumor (Why Mutant Amplification Cancels Out)

```text
BASELINE (boring control gene elsewhere):

     NORMAL CELL          TUMOR CELL
     .---------.          .---------.
    /           \        /           \
   |   W     W   |  +   |   W     W   |   =  4 copies  <-- [ BASELINE = 4 ]
    \           /        \           /
     '---------'          '---------'

Now draw the target gene 4 ways, CROSS OUT every M -> X, and count surviving W's:

1) 1:1 (NO LOH)                 Cross out M:
   ( W W ) + ( W M )      --->  ( W W ) + ( W X )
                                -> 3 W's left out of 4  (missing 1/4 = 0.25)

2) 4:1 (Amp, STILL NO LOH)      Cross out all 4 M's:
   ( W W ) + ( W M M M M ) ---> ( W W ) + ( W X X X X )
                                -> STILL 3 W's left!    (missing 1/4 = 0.25)

3) 2:0 (CN-LOH)                 Cross out both M's:
   ( W W ) + ( M M )      --->  ( W W ) + ( X X )
                                -> ONLY 2 W's left      (missing 2/4 = 0.50)

4) 4:0 (Amp LOH)                Cross out all 4 M's:
   ( W W ) + ( M M M M )  --->  ( W W ) + ( X X X X )
                                -> STILL ONLY 2 W's!    (missing 2/4 = 0.50)
```

> **Key takeaway:** Crossing out `M`'s is literally ALL that `R_seg × (1 − VAF)` does. In Case 2 (`4:1`), total DNA is `7/4` (`R_seg`) and the non-mutant fraction is `3/7` (`1 − VAF`). Multiply them: `(7/4) × (3/7) = 3/4`. The `7` cancels, leaving `3 W`s out of `4` baseline — missing `1/4 = 0.25`, identical to `1:1`!

### Drawing 2 — How `p_seg` Finds Purity (1-Copy Loss Elsewhere) & Why `v0.4.3` Abstains Beyond `-1.00`

```text
1-COPY DELETION ELSEWHERE (2 -> 1 in tumor):

     NORMAL CELL          TUMOR CELL
     .---------.          .---------.
    /           \        /           \
   |   W     W   |  +   |   W     _   |   =  3 copies (vs BASELINE = 4)
    \           /        \           /
     '---------'          '---------'

   Drop = 1/4 (0.25)  --->  Double it:  p_seg = 2 x 0.25 = 0.50 (50% purity)

   Compare Missing W (wt_loss_sig) vs Purity (p_seg):
   - Cases 3 & 4: missing 0.50 / 0.50 = 100% gone --> 0 W left (w_seg = 0, LOH!)
   - Cases 1 & 2: missing 0.25 / 0.50 =  50% gone --> 1 W left (w_seg = 1, NO LOH)
```

> **Why `v0.4.3` enforces `loss_step_bounds=(-1.00, -0.15)` and abstains if `p_seg_raw > 1.0`:**
> Even at `100%` purity (`p = 1.0`), a diploid `2 → 1` loss drops DNA by half (`R_step = 0.50`, `Δlog2 = -1.00`). Any step deeper than `-1.00` (such as a homozygous `2 → 0` deletion giving `Δlog2 = -1.20` at `p = 0.565`) produces `p_seg_raw > 1.0` and cannot be a diploid unit step. Rather than clamping `p_seg = 1.0` and outputting a distorted numeric `w_seg` (e.g., `0.871` for a true `W = 0` locus), `v0.4.3` emits `p_seg = NaN` and `w_seg = NaN` (`abstain_exceeds_diploid_unit_limit`).

### Drawing 3 — Why High-Purity WGD `3:1` and `4:1` Cross the `0.60` / `0.75` Screening Thresholds

In a diploid tumor (`B = 2`), retaining one wild-type copy (`W = 1`) caps `wt_loss_sig = p / 2 <= 0.50` even at `100%` purity. In a tetraploid WGD tumor (`B = 4`), however, retaining one wild-type copy (`W = 1` — whether `3:1`, `4:1`, or a local `1:1` deletion) removes **3 of 4** tumor baseline wild-type copies:

$$S_{\mathrm{wt}}(B = 4, W = 1) = \frac{p\,(4 - 1)}{2(1 - p) + 4p} = \frac{3p}{2 + 2p}$$

- At `p = 2/3` (`66.7%` purity): `wt_loss_sig = 2 / (10/3) = 0.60` → crosses `allelic_imbalance_screen_flag`!
- At `p = 1.00` (`100%` purity): `wt_loss_sig = 3 / 4 = 0.75` (with `VAF = 0.75` at `3:1` and `0.80` at `4:1`) → crosses `high_imbalance_vaf_flag` too!

This exact algebra explains why empirical WGD `3:1`/`4:1` retained-WT flag rates reach `2.37%`/`1.93%` in MSK-50K FACETS and `10.37%`/`16.36%` in the TCGA ABSOLUTE 35-gene panel (`benchmarks/v0.4.3/table4_v043_state_stratified_calibration.csv`).

### Drawings 4 & 5 — Why Whole-Genome Doubling (`B = 4`) Creates Identical Twins (Proposition 2)

```text
DRAWING 4 — TWIN A: Tetraploid 2:2 NO LOH (50% Purity = 1 Normal + 1 Tumor)
  Baseline:       ( W W ) + ( W W W W )  =  6 copies
  At target 2:2:  ( W W ) + ( W W X X )  -> 4 W's left / 6 = 2/3  (missing 1/3)
  1-copy loss:    ( W W ) + ( W W W _ )  =  5 / 6  -> Drop = 1/6  -> p_seg = 1/3

DRAWING 5 — TWIN B: Tetraploid 4:0 TRUE LOH (20% Purity = 4 Normal + 1 Tumor)
  Baseline:       4x( W W ) + ( W W W W ) = 12 copies
  At target 4:0:  4x( W W ) + ( X X X X ) -> 8 W's left / 12 = 2/3 (missing 1/3)
  2-copy loss:    4x( W W ) + ( W W _ _ ) = 10 / 12 -> Drop = 2/12 = 1/6 -> p_seg = 1/3

WHAT A PUBLIC PORTAL SEES (ONLY REDUCED FRACTIONS):
+-----------------------------------+-----------------------------------+
|  TWIN A (2:2 — NO LOH, W = 2)     |  TWIN B (4:0 — TRUE LOH, W = 0)   |
+-----------------------------------+-----------------------------------+
|  W left:    4 / 6   =  2/3        |  W left:    8 / 12  =  2/3   SAME |
|  Missing:   2 / 6   =  1/3 (0.33) |  Missing:   4 / 12  =  1/3   SAME |
|  Del drop:  1 / 6   =  1/6 (0.17) |  Del drop:  2 / 12  =  1/6   SAME |
+-----------------------------------+-----------------------------------+
```

Because a summary portal (`.seg` + VAF) only hands you reduced fractions (`2/3`, `1/3`, `1/6`) and cannot separate normal stroma wild-type DNA from tumor wild-type DNA, **Twin A and Twin B produce 100% identical inputs and outputs** — even if you already know `B = 4`.

---

## 3. Stacked-Bar Visual Atlas (Every Biological Scenario)

In each chart below, every bar shows the DNA mixture at the target gene normalized to **`1.00 = Genome Baseline`**:
- **Light Blue** = Normal stroma wild-type DNA
- **Dark Blue** = Tumor wild-type DNA
- **Red** = Tumor mutant DNA
- **Orange Gap** = `wt_loss_sig` (empty space between the top of Blue and `1.00`)

### A. All 5 Diploid Copy States (50% Purity)
All three LOH states (`1:0` deletion, `2:0` CN-LOH, `4:0` amplified LOH) have zero Dark Blue and hit the exact same `Orange Gap = 0.50` (`w_seg = 0.00`). Both retained states (`1:1`, `4:1`) land on `Orange Gap = 0.25` (`w_seg = 1.00`).

![Stacked Bar Page 1 — All 5 Diploid Copy States](stacked_bar_p1_diploid.png)

### B. Purity Crossover & Subclonal Mutations
Low-purity LOH (`20%` purity, `Orange Gap = 0.20`) has a *smaller* raw `wt_loss_sig` than high-purity NO-LOH (`80%` purity, `Orange Gap = 0.40`). Dividing by `p_seg` uncrosses them (`w_seg = 0.00` vs `1.00`). On the far right, a subclonal mutation (`CCF = 50%`) adds extra Dark Blue from unmutated tumor cells, shrinking the Orange Gap and causing a false negative.

![Stacked Bar Page 2 — Purity Crossover and Subclonality](stacked_bar_p2_purity_subclonal.png)

### C. Whole-Genome Doubling (`B = 4`) & The Twin-Tumor Trap
Twin A (`2:2` NO LOH) and Twin B (`4:0` TRUE LOH) have **identical total Blue (`0.67`), identical Red (`0.33`), identical Orange Gap (`0.33`), and identical `p_seg` (`0.33`)**. Because the portal cannot see the seam between Light Blue and Dark Blue, no summary-only formula can tell them apart.

![Stacked Bar Page 3 — Tetraploid B=4 and Twin-Tumor Trap](stacked_bar_p3_wgd_twins.png)

---

## 4. Explicit Step-by-Step Derivation

Every weighted copy average across the biopsy is `(normal fraction × 2) + (tumor fraction × tumor copies)`:

- **Average copies per cell at the genome baseline:** `2(1 − p) + p·B`
- **Average copies per cell at the target gene:** `2(1 − p) + p·(M + W)`
- **Average mutant copies per cell at the target gene:** `p·M` *(normal cells have 0 mutant copies)*
- **Average wild-type copies per cell at the target gene:** `2(1 − p) + p·W`

### Proof 1 — Why Mutant Copies (`M`) and Total Copies (`C`) Cancel Out

1. **Observed total DNA ratio (`R_seg`):**
   $$R_{\mathrm{seg}} = \frac{2(1 - p) + p(M + W)}{2(1 - p) + p B}$$

2. **Observed mutant read fraction (`VAF`):**
   $$\mathrm{VAF} = \frac{p M}{2(1 - p) + p(M + W)}$$

3. **Observed wild-type fraction (`1 − VAF`):**
   $$1 - \mathrm{VAF} = \frac{2(1 - p) + p W}{2(1 - p) + p(M + W)}$$

4. **Multiply `R_seg × (1 − VAF)`** — the entire denominator `2(1 − p) + p(M + W)` cancels cleanly:
   $$R_{\mathrm{seg}} \cdot (1 - \mathrm{VAF}) = \frac{2(1 - p) + p W}{2(1 - p) + p B}$$
   Notice that **`M` and `C` are completely gone** — only wild-type copies (`W`) remain!

5. **Subtract from `1` to get the missing wild-type gap (`wt_loss_sig`, written $S_{\mathrm{wt}}$ below):**
   $$S_{\mathrm{wt}} = 1 - R_{\mathrm{seg}}(1 - \mathrm{VAF}) = \frac{[2(1 - p) + p B] - [2(1 - p) + p W]}{2(1 - p) + p B} = \frac{p(B - W)}{2(1 - p) + p B}$$

   - **When the tumor is diploid (`B = 2`):** the denominator simplifies to `2(1 − p) + 2p = 2`, giving:
     $$S_{\mathrm{wt}} = \frac{p(2 - W)}{2}$$
     So `W = 0` (LOH) gives `p`, and `W = 1` (retained) gives `p / 2` — regardless of whether mutant copies are `1`, `2`, `4`, or `20`.

### Proof 2 — Why `w_seg` Has an Exact `2 − B` Bias Under Whole-Genome Doubling

At a large deletion segment elsewhere in the genome with `L` copies remaining (a drop of `d = B − L` copies):

1. **Observed ratio at the deleted segment (`R_step`):**
   $$R_{\mathrm{step}} = \frac{2(1 - p) + p L}{2(1 - p) + p B}$$

2. **Segment purity heuristic (`p_seg = 2 × (1 − R_step)`):**
   $$p_{\mathrm{seg}} = 2 \cdot \frac{p(B - L)}{2(1 - p) + p B} = \frac{2 p d}{2(1 - p) + p B}$$

3. **Divide `2 × wt_loss_sig` by `p_seg`** — both `p` and the entire denominator `2(1 − p) + p·B` cancel out!
   $$\frac{2 \cdot S_{\mathrm{wt}}}{p_{\mathrm{seg}}} = \frac{B - W}{d}$$

4. **Plug into `w_seg = 2 − (2 × wt_loss_sig) / p_seg`:**
   $$w_{\mathrm{seg}} = 2 - \frac{B - W}{d}$$

   - **For a 1-copy deletion (`d = 1`, i.e., `L = B − 1`):**
     $$w_{\mathrm{seg}} = W + (2 - B) \quad \Longrightarrow \quad w_{\mathrm{seg}} - W = 2 - B$$
     - Diploid (`B = 2`): bias = `0` → exact `W`!
     - Triploid (`B = 3`): bias = `−1` copy!
     - Tetraploid (`B = 4`): bias = `−2` copies!
   - **Adding `B − 2` (`w_seg_ploidy`)** fixes `d = 1` steps inside the physical unit-step domain (`p_seg <= 2/B`, `denom > 0.05`). In `v0.4.3`, multi-copy WGD steps that violate `p_seg_ploidy_status == "valid"` (e.g., `4 → 2` when `p > 1/3`, or `4 → 1` / `4 → 0`) **abstain (`NaN`)** rather than emitting invalid numeric values. When `d = 2` still falls inside the valid unit-step domain (`p <= 1/3`, as in Twin B below), adding `B − 2` shifts `W = 0` up to `2.00` — an irreducible non-identifiability barrier.

### Proof 3 — Exact Numeric Check of the Twin-Tumor Counterexample

| Quantity | Twin A (`B=4, p=0.50, L=3, M=2, W=2`) | Twin B (`B=4, p=0.20, L=2, M=4, W=0`) |
|---|---|---|
| Baseline average copies `2(1 − p) + p·B` | `2(0.5) + 0.5(4) = 3.00` | `2(0.8) + 0.2(4) = 2.40` |
| Target total ratio `R_seg` | `3.00 / 3.00 = 1.000` | `2.40 / 2.40 = 1.000` |
| Mutant read fraction `VAF` | `(0.5 × 2) / 3.00 = 1/3` | `(0.2 × 4) / 2.40 = 1/3` |
| Deletion step ratio `R_step` | `(1.0 + 1.5) / 3.00 = 5/6` | `(1.6 + 0.4) / 2.40 = 5/6` |
| Observed `wt_loss_sig` | `1/3 = 0.333` | `1/3 = 0.333` |
| Observed `p_seg` | `1/3 = 0.333` | `1/3 = 0.333` |
| Computed `w_seg` / `w_seg_ploidy` | `0.00` / `2.00` | `0.00` / `2.00` |
| **True Biological State** | **NO LOH (`W = 2`)** | **COMPLETE LOH (`W = 0`)** |

---

## 5. Interactive Explainers & Demo

- **Minimal Interactive Explainer:** **[Launch in Browser](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/index.html)** ([`docs/index.html`](index.html)) — single-screen cell dish + stacked bar covering amplification cancellation and Twin A vs. Twin B with a **Portal View** toggle.
- **Full 6-Module Interactive Proof Workbench:** **[Launch in Browser](https://raw.githack.com/herndoch/seg-vaf-loh/main/docs/proof_workbench.html)** ([`docs/proof_workbench.html`](proof_workbench.html)) — complete interactive derivations (cancellation, `p_seg` dipstick, WGD `2 − B` ruler with `v0.4.3` abstention, Proposition 2 split-screen, check-yourself lab, and audited benchmarks; zero external dependencies).
- **Reproducible Python Demo (includes `v0.4.3` WGD non-unit step abstention):**
  ```bash
  python examples/run_synthetic_demo.py
  ```
