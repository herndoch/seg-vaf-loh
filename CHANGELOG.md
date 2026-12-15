# Changelog

## [0.3.0] — 2026-12-15 (Pan-Cancer Multi-Platform Validation, Ploidy Mode & CI)

### Added
- **Pan-cancer multi-platform benchmark (`N = 10,428` unique patients, `21,396` canonical driver mutations across 15 oncogenes and 20 tumor suppressors)** in `benchmarks/pancancer_3platform/`:
  - **TCGA PanCanAtlas (`N = 6,485`, 32 cancer types):** strictly BAF-free Affymetrix SNP6 total-intensity CBS `.seg` + MC3 MAF vs. ABSOLUTE (`wt_loss_sig` AUC `0.843`, $+0.148$ over raw VAF; beats raw VAF in `28/28` cancer types with $\ge 20$ patients).
  - **NCI GDC CPTAC-3 (`N = 1,425` exact 1-per-case tumor-aliquot triples, 21 organ sites):** WGS/WES `GATK4 CNV` `.seg` + Ensemble MAF vs. AscatNGS (`wt_loss_sig` AUC `0.914`, AP `0.879`; $+0.127$ over raw VAF, $+0.121$ over raw `.seg`).
  - **MSK-IMPACT FFPE (`N = 2,518` NSCLC across 4 targeted clinical assays):** GENIE 20.0 clinical `.seg` + MAF vs. FACETS (`wt_loss_sig` AUC `0.849`, `w_seg` `0.883`).
- **Optional ploidy-adjusted mode (`ploidy_col` / `--ploidy-col`):** implements exact single-step correction `w_seg_ploidy = w_seg + (B - 2)` and `p_seg_ploidy = p_seg / (1 - 0.5*(B - 2)*p_seg)` when autosomal modal copy number $B$ is supplied, alongside empirical documentation of the `(B, L)` joint unidentifiability boundary (`12–26%` of tetraploid tumors exhibit two-copy pre-WGD `4 -> 2` steps).
- **In-memory `score_dataframe()` convenience API** exported at top level (`from seg_vaf_loh import score_dataframe`).
- **Native `GDC_Aliquot_ID` header alias** (caught on real CPTAC-3 `GATK4 CNV` `.seg` files).
- **GitHub Actions CI** (`.github/workflows/ci.yml` testing Python 3.10–3.12), runnable zero-dependency synthetic demo (`examples/run_synthetic_demo.py`), and JOSS software paper (`paper/paper.md`, `paper/paper.bib`).
- **Updated pan-cancer Graphical Abstract (`v0.3.0`)** in `docs/`.

---

## [0.2.0] — 2026-12-14 (Post–Red-Team Audit Revision)

### Scientific Reframing
- Repositioned `wt_loss_sig` as the **primary portable ranking score** and `w_seg` as a **conditional, diploid-referenced heuristic** rather than an absolute wild-type copy caller or calibrated prevalence estimator.
- Derived and documented exact general-ploidy bias (`w_seg - W = 2 - B` for single-copy steps `L = B - 1`), WGD FPR inflation, failed cross-cohort probability calibration, upstream `.seg` provenance, and post-duplication mutation caveats.

### Bug Fixes (All 7 Synthetic Red-Team Audit Failures Resolved)
1. Native GDC `.seg` headers resolved case-insensitively before chunked streaming.
2. Row-wise VAF fallback from missing/non-positive `t_depth` to `t_alt_count + t_ref_count`.
3. Zero depth and out-of-range VAFs strictly coerced to `NaN`.
4. Explicit `external_purity_scale` (`"fraction"` / `"percent"`) raising `ValueError` on mixed or out-of-range units.
5. Order-independent overlapping segment resolution (`overlap_policy` + `overlapping_seg_flag`).
6. Removed dead `purity_clip` default and misleading `low_purity_flag`; added `p_seg_defined`, exact `0.50` boundary tolerance, and renamed `loh_call_wseg` -> `exploratory_wseg_flag`.
7. Reconciled zero-PHI benchmark CSV against exact shipped estimators.

---

## [0.1.0] — 2026-12-14
- Initial public release.
