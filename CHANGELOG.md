# Changelog

All notable changes to `seg-vaf-loh` are documented in this file.

## [0.2.0] - 2026-12-14

Major scientific framing, benchmark reconciliation, and edge-case bug-fix release following an independent adversarial red-team audit of `v0.1.0` (commit `028d1b4`).

### Scientific & Framing Corrections
- **Elevated `wt_loss_sig` to the primary portable ranking score** and reframed `w_seg` as a **conditional, diploid-referenced heuristic ranking score** rather than an absolute wild-type copy-number measurement or calibrated prevalence estimator.
- **Documented exact ploidy / whole-genome doubling (WGD) bias:** Added the general derivation `w_seg - W = 2 - B` for autosomal median copy number `B` and single-copy deletion step `L = B - 1`, along with empirical WGD false-positive rates (`15.2%` non-WGD → `30.7%` WGD → `40.0%` ploidy ≥ 3.5 in MSK).
- **Removed overstated claims:** Removed `100% coverage` (actual MSK locus coverage `2,518/2,543 = 99.0%`), `100% germline-SNP immune`, `no-.seg ceiling ~0.65` (raw VAF reaches `0.713` MSK / `0.764` GDC), the disproved low-TMB panel-anchor specificity explanation, and prevalence-recovery claims (at `w_seg <= 0.50`, prevalence is overestimated by `+12.98 pp` in MSK and `+10.99 pp` in GDC, with GDC FDP `64.8%`).
- **Disclosed upstream provenance and selection caveats:** Added transparent disclosure of reference-dependent cohort filtering, the `638` step-absent MSK genomes, non-transportable cross-cohort calibration (`MSK -> GDC` / `GDC -> MSK`), GDC `GATK4 ModelSegments` upstream allelic inputs, MSK GENIE `.seg` track coincidence with MSK-IMPACT 50K, and the 7 mismatched GDC case-vs-aliquot triples (`N = 519` exact triples improve AP from `0.540 -> 0.600`).

### Reconciled Benchmark Table (`benchmarks/benchmark_summary_zero_phi.csv`)
- Removed rows belonging to an unshipped combined-purity estimator (`w_hat_combined`) and replaced them with exact `wt_loss_sig` and `w_seg` metrics across all copy-number strata (`2-copy`, `>=3-copy`, and `CNA = 0`-restricted), all 4 `MSK-IMPACT` assay versions, per-driver breakdowns, and exact `N = 519` GDC tumor-aliquot triples.
- Corrected MSK `wt_loss_sig` tie-corrected average precision (`0.621`, previously `0.612`), naive rule tie-corrected AP (`0.278` MSK / `0.126` GDC), and removed mismatched Sens/Spec values copied onto GDC `wt_loss_sig`.

### Code & Edge-Case Bug Fixes (`src/seg_vaf_loh/core.py`, `cli.py`)
- **Fixed native GDC `.seg` header parsing:** Resolve `GDC_Aliquot`, `Chromosome`, `Start`, `End`, `Segment_Mean` case-insensitively *before* streaming chunks.
- **Fixed row-wise depth fallback & zero-depth handling:** Fall back row-by-row from missing/non-positive `t_depth` to `t_alt_count + t_ref_count`; coerce zero/invalid depths cleanly to `NaN`.
- **Fixed invalid VAF handling:** Strictly coerce VAF values outside `[0.0, 1.0]` to `NaN` rather than producing bogus calls.
- **Fixed mixed external purity unit corruption:** Replaced silent `max > 1.0` division with explicit `external_purity_scale` (`"fraction"` or `"percent"`), raising `ValueError` on mixed or out-of-range scales.
- **Fixed order-dependent overlapping segments:** Added deterministic `overlap_policy` (`"narrowest"`, `"nan"`, `"error"`) plus an `overlapping_seg_flag` output column.
- **Removed dead `purity_clip` defaults & misleading `low_purity_flag`:** Under default `loss_step_bounds = (-0.75, -0.15)`, `p_seg` lies intrinsically in `[0.1975, 0.8108]`. Replaced `low_purity_flag` with `p_seg_defined`, added `1e-12` boundary tolerance for exact `0.50` comparisons, and renamed `loh_call_wseg` to `exploratory_wseg_flag`.
- **Expanded unit tests (`tests/test_core.py`):** Added automated tests covering WGD/triploid/tetraploid structural bias (`w_seg - W = 2 - B`) and every edge-case bug above.

## [0.1.0] - 2026-12-14
- Initial public release.
