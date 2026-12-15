# Changelog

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
