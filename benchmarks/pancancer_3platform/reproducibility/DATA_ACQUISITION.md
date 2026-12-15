# Data Acquisition, Eligibility, and Reconstruction Guide

This guide documents every public data source, GDC file UUID, eligibility filter, and column convention required to reconstruct the 10,428-patient, three-cohort benchmark (`benchmarks/pancancer_3platform/table1..table13*.csv`). No raw sequencing data, patient identifiers, or local file paths are stored in this repository.

## 1. Public Input Sources

### A. TCGA PanCanAtlas (`N = 6,485` unique patients; `15,097` patient-gene rows; `32` projects)
All four files are open-access via the NCI Genomic Data Commons (GDC) REST API (`https://api.gdc.cancer.gov/data/<UUID>`):

| File | GDC UUID | Role |
|---|---|---|
| `mc3.v0.2.8.PUBLIC.maf.gz` | `1c8cfe5f-e52d-41ba-94da-f15ea1337efc` | Somatic mutation read counts (`FILTER == "PASS"`) |
| `broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.seg` | `00a32f7a-c85f-4f86-850d-be53973cbc4d` | Continuous Affymetrix SNP 6.0 CBS `.seg` track (748,983 raw normal-type sample rows [`10`/`11`] excluded prior to scoring) |
| `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` | `4f277128-f793-4354-a13d-30cc7fe9f6b5` | ABSOLUTE `call status == "called"`, purity, ploidy, genome doublings |
| `TCGA_mastercalls.abs_segtabs.fixed.txt` | `0f4f5701-7b61-41ae-bda9-2805d1ca9781` | ABSOLUTE allele-specific segments (`Modal_HSCN_1`, `Modal_HSCN_2`, `Modal_Total_CN`, autosomal length-weighted median baseline `B`) |

Case-to-project mapping is queried from `https://api.gdc.cancer.gov/cases` filtered to `project.program.name == "TCGA"`.

### B. NCI GDC CPTAC-3 (`N = 1,425` unique cases; `3,781` patient-gene rows; `21` site labels)
Open-access tumor-aliquot triples are queried via `https://api.gdc.cancer.gov/files` restricted to `cases.project.project_id == "CPTAC-3"`, `access == "open"`, and matching exact tumor `aliquot_id` across:
1. `Aliquot Ensemble Somatic Variant Merging and Masking` (`Masked Somatic Mutation` MAF; `FILTER` in `{"PASS", "."}`; 7 empty MAFs excluded upstream)
2. `GATK4 CNV` (`Copy Number Segment` `.seg`)
3. `AscatNGS` (`Allele-specific Copy Number Segment`, plus file-level AscatNGS purity and ploidy metadata)

Note: The GDC WGS `GATK4 ModelSegments` workflow uses allelic counts during upstream segmentation; `seg-vaf-loh` downstream inputs remain `.seg` and somatic VAF only.

### C. MSK-IMPACT NSCLC (`N = 2,518` unique patients; `3` oncogene-class genes)
- **Reference FACETS allele-specific calls:** Public MSK-IMPACT 50K FACETS dataset archived on Zenodo (`doi:10.5281/zenodo.18445440`).
- **Clinical continuous `.seg` and panel MAF:** AACR Project GENIE Release 20.0-public (`data_cna_hg19.seg`, `data_mutations_extended.txt`, `data_clinical_sample.txt`) via Synapse (`syn7222066`, free academic registration and data-use agreement required).
- **Upstream attrition:** Among 2,788 MSK NSCLC index cases with usable reference calls in the three-gene workflow (`KRAS`, `EGFR`, `MET` hotspot/splice alleles, competing-driver exclusion, `t_depth >= 30`, `t_alt_count >= 3`), 240 failed FACETS QC leaving 2,548 QC-passing cases, of which 2,518 had target-locus GENIE `.seg` coverage. Because gene-level FACETS output does not distribute continuous autosomal median segments, rounded FACETS ploidy approximates `B` in MSK.

---

## 2. Eligibility & Deduplication Rules
- **35 Selected Genes:**
  - *15 oncogene-class:* `KRAS`, `PIK3CA`, `BRAF`, `NRAS`, `EGFR`, `IDH1`, `CTNNB1`, `ERBB2`, `MET`, `HRAS`, `KIT`, `FGFR3`, `AKT1`, `ALK`, `GNAS`
  - *20 TSG-class:* `TP53`, `PTEN`, `APC`, `RB1`, `VHL`, `STK11`, `KEAP1`, `NF1`, `CDKN2A`, `ARID1A`, `BAP1`, `BRCA1`, `BRCA2`, `SMAD4`, `FBXW7`, `ATM`, `PBRM1`, `SETD2`, `KMT2D`, `NOTCH1`
- **TCGA & CPTAC-3 variant filters:** Autosomal chromosomes `1–22`, `t_depth >= 20`, `0 < VAF <= 1`, nonsynonymous coding/splice `Variant_Classification` (`Missense_Mutation`, `Nonsense_Mutation`, `Frame_Shift_Del`, `Frame_Shift_Ins`, `Splice_Site`, `In_Frame_Del`, `In_Frame_Ins`, `Translation_Start_Site`, `Nonstop_Mutation`; plus `MET` `Splice_Region` / `Intron` rule — verified in independent audit that no non-canonical extra classes survived).
- **1-per-patient primary deduplication:** Highest `t_depth`, tie-broken by descending `vaf`, then ascending `gene` (evaluated against 20 random 1-per-patient draws and 2,000-resample patient-clustered all-row bootstraps in `table11` and `table13`).

---

## 3. Running the Sanitized Reconstruction Scripts

Set `SEG_VAF_LOH_WORK_DIR` (or pass `--base-dir`) to a local working folder containing downloaded `data/` inputs:

```bash
pip install -r benchmarks/pancancer_3platform/reproducibility/requirements_study.txt

# 1. Download open-access TCGA PanCanAtlas & CPTAC-3 files
python benchmarks/pancancer_3platform/reproducibility/01_download_pancan_and_cptac3.py --base-dir ./study_work

# 2. Build the private working dataset (add --msk-dir pointing to Zenodo FACETS + GENIE 20.0 .seg)
python benchmarks/pancancer_3platform/reproducibility/02_build_pancancer_dataset.py --base-dir ./study_work --msk-dir ./msk_inputs

# 3. Reproduce Tables 1–7, Tables 8–12, and Table 13 (zero-PHI aggregates)
python benchmarks/pancancer_3platform/reproducibility/03_run_pancancer_benchmark.py --base-dir ./study_work
python benchmarks/pancancer_3platform/reproducibility/06_run_p0_p1_revision_analyses.py --base-dir ./study_work
python benchmarks/pancancer_3platform/reproducibility/09_run_rev3_addendum_analyses.py --base-dir ./study_work
```

## 4. Legacy Column & Label Dictionary
- `wt_loss_sig_step_absent_quiet` (in `table1` and `table4`): Historical column label referring strictly to **step-absent tumors** (tumors lacking a qualifying `>=5 Mb` segment in `Delta log2 in [-0.75, -0.15]`). As documented in Revision 2/3, step-absent tumors are not uniformly genomically quiet (`182` TCGA, `39` CPTAC-3, and `17` MSK step-absent tumors have `FGA >= 20%`).
- `p_seg_ploidy_oracle` (in `table4`): Earlier diagnostic inverse retaining analytical values `> 1.0` when `denom > 0.05`; `table9` reports the `seg_vaf_loh v0.4.x` API outputs separating `valid` `(0, 1]`, `gt_1`, and `denom_le_0.05`.
