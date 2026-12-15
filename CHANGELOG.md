# Changelog

## [0.4.0] — 2026-12-15 (Second Red-Team Audit Hardening & Direct `B = 4` Step Validation)

### Software Fixes (All 7 Independent Audit Defects Resolved)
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
