# Changelog

## [0.4.3] — 2026-12-21 (Post-Red-Team Hardening: Strict Abstention, Honest Imbalance Naming, & `.seg` Scale QC)

### New Features & Hardening (Relative to `v0.4.1`)
1. **Honest summary-data allelic-imbalance screening outputs (no physical copy-state or universal sub-1% FPR claims):**
   - Added `allelic_imbalance_screen_flag` (`wt_loss_sig >= 0.60`, `~extreme_r_flag`), `high_imbalance_vaf_flag` (`wt_loss_sig >= 0.75 & vaf >= 0.75`, `~extreme_r_flag`), `segment_gain_flag` (`dlog2 >= +0.15`), and `imbalance_screen_stratum` (`high_imbalance_loss_seg`, `high_imbalance_near_neutral_seg`, `high_imbalance_gain_seg`, `below_screen_gain_seg`, `below_screen_threshold`, `unscored`) strictly reflecting summary-data score and segment direction rather than physical copy states (`2:0` CN-LOH or `W = 0`).
   - Explicitly documented the analytical `B = 4, W = 1` (`3:1` / `4:1` / local `1:1`) threshold crossings (`wt_loss_sig >= 0.60` at `p >= 2/3`, reaching `0.75` at `p = 1.0`) and shipped WGD-stratified empirical calibration across MSK-50K FACETS and TCGA ABSOLUTE (`benchmarks/v0.4.3/`).
2. **Exact diploid unit-step bounds & abstention on deep/homozygous deletions (`p_seg_raw > 1.0`):**
   - Updated default `loss_step_bounds` from `(-0.75, -0.15)` in `v0.4.1` to `(-1.00, -0.15)` (the exact physical domain of a diploid `2 -> 1` single-copy deletion for `p in (0, 1]`), recovering high-purity diploid deletions up to `p = 1.00` while excluding deeper homozygous (`2 -> 0`, e.g., `-1.20` at `p = 0.565`) and multi-copy WGD steps.
   - Emits unclipped `p_seg_raw`, `p_seg_status`, `w_seg_status`, and `n_clipped_deep_loss_segs`, plus `loss_step_quantile` (`default 0.50`). Under default `abstain_if_p_seg_gt_one=True` (`cap_p_seg_at_one=False`), any step with `p_seg_raw > 1.0` (e.g., if bounds are manually widened below `-1.00`) abstains (`p_seg = NaN`, `w_seg = NaN`, status `"abstain_exceeds_diploid_unit_limit"`) rather than silently capping at `1.0` and emitting distorted numeric `w_seg` estimates.
3. **Strict `w_seg_ploidy` abstention on invalid/singular multi-copy WGD steps:**
   - Added `w_seg_ploidy_status` and masked `w_seg_ploidy` and `exploratory_wseg_ploidy_flag` to `NaN` whenever `p_seg_ploidy_status != "valid"` (`gt_1`, `denom_le_0.05`, or `abstain_exceeds_diploid_unit_limit`), preventing invalid numeric outputs on 2-, 3-, and 4-copy WGD steps.
4. **Zero-VAF MAF artifact guardrail (`zero_vaf_flag`):**
   - Rejects `vaf == 0.0` records by default (`allow_zero_vaf=False`, returning `NaN`, `zero_vaf_flag = True`, `imbalance_screen_stratum = "unscored"`), blocking silent deletion-only scoring on MAF indels with zero ALT reads.
5. **Built-in `.seg` input-scale QC guardrail (`audit_seg_scale` + CLI `--check-seg-qc`):**
   - Added `audit_seg_scale(seg_df)` and CLI `--check-seg-qc` (fail-fast exit code `2`) to detect discrete integer-coded `.seg` files (`luad_oncosg_2020`, `pediatric_dkfz_2017`), non-log2 shifted baselines (GENIE `UHN`), strictly non-negative `.seg` tables (`mixed_allen_2018`), and compressed near-constant inputs before scoring (`25/29` public cohorts pass, `4/4` malformed sources caught).
6. **Zero-ID `v0.4.3` benchmark bundle, held-out comparator disclosure, & expanded test suite (`28/28` unit tests):**
   - Added `benchmarks/v0.4.3/` (synthetic stress table, 29-cohort `.seg` QC audit, MSK-50K step/abstention benchmark, WGD-stratified calibration table, and methods figure).
   - Documented the 2026-12-19 held-out 25-unseen-gene comparison (showing `wt_loss_sig` trails zero-parameter `VAF - seg_dlog2` and cross-platform `PolyLogReg`), `>=10 bp` indel VAF attenuation, `extreme_r_flag` leverage, and full prior-art attribution across `README.md`, `docs/BENCHMARKS.md`, `docs/INTUITION.md`, and `paper/paper.md`.
   - Note: an unpublished internal prototype (`v0.4.2`, never publicly tagged) tested wider `(-1.25, -0.15)` bounds with `p_seg = 1.0` capping and physical flag names; independent red-team audit identified homozygous-deletion cap distortion, non-abstaining `w_seg_ploidy`, and WGD `3:1`/`4:1` FPR crossings, directly motivating the strict abstention and honest naming shipped in `v0.4.3`.

---

## [0.4.1] — 2026-12-15 (Metric-Alias Collision Fix, Direct `B = 4` FPR/PPV, Step-Positive CIs, & Reproducibility Bundle)

### Software Patch (`v0.4.1`)
1. **Metric-column alias collision guard & input snapshotting:** `compute_wt_loss_metrics()`, `score_dataframe()`, and `infer_loh_from_files()` now reject existing columns colliding with generated metric outputs (including explicitly named inputs such as `ploidy_col="w_seg"` or `external_purity_col="wt_loss_sig"`) unless `allow_overwrite=True`, AND snapshot all caller-specified input arrays before writing any generated column so inputs are never overwritten before use.
2. **CLI wording & dynamic version:** Updated `--ploidy-col` help text to specify autosomal length-weighted median copy number (`B`) and wired CLI banner directly to `seg_vaf_loh.__version__`.
3. **Expanded test suite (`20/20` tests) & strict CSV verification:** Added 6 alias-collision regression assertions across all three entrypoints (`compute_wt_loss_metrics`, `score_dataframe`, `infer_loh_from_files`) and upgraded benchmark CSV checks to verify exact uniform row widths via `csv.reader`.
4. **Bibliography & demo cleanup:** Updated `Khiabanian2018` BibTeX in `paper/paper.bib` to match publisher metadata (`doi:10.1200/PO.17.00148`, `JCO Precision Oncology`, 2018, 2:1–15) and corrected `examples/run_synthetic_demo.py` docstring.

### Benchmark & Reproducibility Additions (`benchmarks/pancancer_3platform/`)
- Upgraded `table8_direct_B4_step_copy_states.csv` with E1-negative denominators, False Positives, FPR, PPV (`21/143 [14.7%]` TCGA, `20/71 [28.2%]` CPTAC-3 under reference-observed step size), `>=90%` overlap/untied checks, valid-purity sensitivity checks, and mean/median/5%-trimmed/MAE scatter.
- Added `table13_rev3_paired_cis_and_clustered_bootstraps.csv` (2,000-resample paired step-positive MSK CIs across all 30 TCGA-trained models [`0.657–0.872`], 2,000-resample patient-clustered all-row CIs, matched-denominator `B=2,C=2` and `C>=3` step-positive comparisons, frozen-protocol ML controls, and MSK rounded `B==4` [`16/130`] vs. ploidy `>=3.5` [`20/139`] reconciliation).
- Added sanitized reconstruction scripts, original local plan, pinned study environment (`requirements_study.txt`), and data-acquisition guide under `benchmarks/pancancer_3platform/reproducibility/`.

---

## [0.4.0] — 2026-12-15 (Second Red-Team Audit Hardening & Direct `B = 4` Step Validation)

### Software Fixes (Targeted Edge-Case & Schema Hardening)
1. **Blank / whitespace-only IDs:** `_normalize_id_series()` maps blank/missing IDs to `None` so empty keys never join across rows.
2. **Leading-zero preservation when streaming:** `infer_loh_from_files()` peeks at target headers and enforces `dtype=str` on `sample_id` and `chrom` columns.
3. **Integral float chromosome normalization & non-autosomal guardrail:** `_normalize_chrom()` maps `1.0 → "1"`; non-autosomal chromosomes (`X`, `Y`, `M`) emit a `UserWarning`, set `non_autosomal_flag = True`, and return `NaN` for diploid-normal autosomal scores.
4. **Generated-column collision guard:** `extract_seg_features()` raises `ValueError` if input `targets_df` already contains reserved output column names (e.g., `R_seg`, `p_seg`) unless `allow_overwrite=True`.
5. **Non-finite external purity rejection & upfront `ploidy_col` validation:** `compute_wt_loss_metrics()` rejects `±inf` in `external_purity_col` and validates `ploidy_col` upfront even if `p_seg` is absent.
6. **Transparent ploidy-adjusted purity diagnostics & extreme-amplicon / count flags:** Emits `p_seg_ploidy` (valid physical `(0, 1]`), `p_seg_ploidy_raw` (unmasked analytical inverse), `p_seg_ploidy_status` (`valid` / `gt_1` / `denom_le_0.05` / `missing_input`), `extreme_r_flag` (`R_seg > 10`), and `count_inconsistent_flag`; invalid explicit VAF values stay `NaN` rather than silently falling back to read counts.
7. **Legacy CSV schema repair & automated CI validation:** Repaired malformed rows 27, 28, and 32 in `benchmarks/benchmark_summary_zero_phi.csv`; aligned `pyproject.toml` `requires-python = ">=3.10"` with GitHub Actions CI; expanded test suite to **19 unit tests** including Proposition 2's exact integer observational-equivalence counterexample and automated CSV parsing checks across `benchmarks/`.

### Scientific & Benchmark Additions (`benchmarks/pancancer_3platform/table8..table12*.csv`)
- Added **direct ABSOLUTE & AscatNGS copy-number `L` overlap** at selected `≥5 Mb` deletion steps in `B = 4` tumors (`table8`): confirmed unit-step `w_seg+(B-2)` sensitivity collapses to `1/94` (`1.1%`) in TCGA and `1/74` (`1.4%`) in CPTAC-3 when actual `L = 2` vs. `74.4%` and `80.0%` when `L = 3`.
- Added **100% API parity & MAE table** (`table9`), **gene-class-controlled `TCGA → MSK` transfer** (`table10`), **20-draw random selection + all-row + E2 circularity audit** (`table11`), and **explicit TCGA/CPTAC-3 denominator audit** (`table12`).
- Demoted VAF-derived E2 (`W* <= 0.50`) strictly to sensitivity analysis with explicit circularity warning; rebuilt Graphical Abstract (`v0.4.0`) and README around E1.

---

## [0.3.0] — 2026-12-15
- Initial 10,428-patient 3-platform pan-cancer benchmark, `--ploidy-col` mode, `score_dataframe()`, `GDC_Aliquot_ID` alias, GitHub Actions CI, and synthetic demo.

## [0.2.0] — 2026-12-14
- Post–first red-team audit reframing (`wt_loss_sig` primary, `w_seg` conditional, general-ploidy bias) and first 7 synthetic code bug fixes.

## [0.1.0] — 2026-12-14
- Initial public release.
