# `seg-vaf-loh v0.4.3` Stress-Test, `.seg` QC, & State-Stratified Calibration Summary

**Date:** 2026-12-21  
**Package Path:** [`src/seg_vaf_loh/`](../../src/seg_vaf_loh/) (`v0.4.3`, `28/28` unit tests passing)  
**Benchmark Path:** [`benchmarks/v0.4.3/`](./)  
**Privacy Status:** Aggregate counts and synthetic benchmarks only; **zero patient or sample identifiers**.

---

## 1. Key Engineering & Calibration Findings

1. **100% Abstention on Red-Team Synthetic Counterexamples ([table1_v043_synthetic_stress_vs_v041_v042.csv](table1_v043_synthetic_stress_vs_v041_v042.csv)):**
   - All 6 homozygous-deletion (`-1.20` at `p = 0.565`) and multi-copy WGD (`2-copy`, `3-copy`, `4-copy` steps) counterexamples that produced distorted numeric estimates in the archived internal `v0.4.2` prototype (`w_seg = 0.871`, `w_seg_ploidy = 2.50 / 2.935 / 2.857`) cleanly **abstain (`NaN`)** in `v0.4.3` under both default `(-1.00, -0.15)` and widened `(-1.25, -0.15)` bounds.
   - True high-purity diploid unit-step deletions (`p = 0.95` and `p = 1.00`) still recover exact `p_seg` and exact `w_seg = W`.
2. **Automated `.seg` Input-Scale QC Across `29` Real Public Cohorts & GENIE Centers ([table2_v043_audit_seg_scale_real_cohorts.csv](table2_v043_audit_seg_scale_real_cohorts.csv)):**
   - `audit_seg_scale()` passed `25/29` valid continuous log2 cohorts (including `MSK_IMPACT_50K` and GENIE `MSK`/`UCSF`/`VICC`/`GRCC`) and automatically failed `4` problematic sources: `luad_oncosg_2020` (`fail_discrete_coded_seg`), `mixed_allen_2018` (`fail_non_negative_or_no_losses`), `pediatric_dkfz_2017` (`fail_discrete_coded_seg`), and `GENIE20_UHN` (`fail_non_log2_baseline_shift`).
3. **Real MSK-50K Step-Coverage & Ploidy-Abstention Benchmark ([table3_v043_msk50k_step_and_abstention_benchmark.csv](table3_v043_msk50k_step_and_abstention_benchmark.csv)):**
   - Evaluates `v0.4.1 (-0.75)` vs internal prototype `v0.4.2 (-1.25 + cap)` vs `v0.4.3 (-1.00 + abstain)` directly across QC-passing MSK-50K samples (`1` highest-depth autosomal mutation per sample; `N = 44,345`), quantifying step coverage (`83.18%`), `p_seg` deep-step abstentions, non-WGD (`11.75%`) vs WGD (`48.55%`) local `1:1` FPR, and `w_seg_ploidy` non-unit WGD abstention rates (`5.19%`, `682/13,134`).
4. **Honest WGD- & Copy-State-Stratified Calibration ([table4_v043_state_stratified_calibration.csv](table4_v043_state_stratified_calibration.csv)):**
   - Replaces the retired universal sub-1% physical FPR claim with empirical WGD-stratified calibration of `allelic_imbalance_screen_flag` (`wt_loss_sig >= 0.60`): MSK-50K FACETS WGD `3:1` = `2.37%` (`87/3,669`), WGD `4:1` = `1.93%` (`20/1,035`); TCGA ABSOLUTE 35-gene panel WGD `3:1` = `10.37%` (`17/164`), WGD `4:1` = `16.36%` (`9/55`); TCGA synonymous controls WGD `3:1` = `3.73%` (`34/912`), WGD `4:1` = `4.79%` (`14/292`).

## 2. Deliverables

- [table1_v043_synthetic_stress_vs_v041_v042.csv](table1_v043_synthetic_stress_vs_v041_v042.csv)
- [table2_v043_audit_seg_scale_real_cohorts.csv](table2_v043_audit_seg_scale_real_cohorts.csv)
- [table3_v043_msk50k_step_and_abstention_benchmark.csv](table3_v043_msk50k_step_and_abstention_benchmark.csv)
- [table4_v043_state_stratified_calibration.csv](table4_v043_state_stratified_calibration.csv)
- [Figure_Methods_v043_Calibration_NonIdentifiability_and_Abstention.png](Figure_Methods_v043_Calibration_NonIdentifiability_and_Abstention.png)
