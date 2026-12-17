# MEHHP and insulin resistance in non-diabetic adults (NHANES 2011–2018)

Analysis code for the manuscript:

> **Within-family resolution of phthalate mixtures identifies the DEHP metabolite MEHHP as a survey-weighted insulin-resistance signal in US adults**

Dong Cui†, Xiangyu Ma†, Jingbin Zhang, Yuan Kong*, Hao Yu* — Department of Endocrinology, General Hospital of Northern Theater Command

## Study design

Four-tier framework:

1. **Survey-weighted single-exposure analysis** of 25 endocrine-disrupting chemicals (PFAS, phenols/parabens, phthalate metabolites) against log-HOMA-IR in 2,254 non-diabetic adults (NHANES 2011–2018), with Benjamini–Hochberg FDR control within chemical class.
2. **Restricted cubic spline** dose–response characterization for DEHP metabolites.
3. **Quantile g-computation** mixture analysis with directional weights (DEHP subset, all-phthalate, PFAS, phenols/parabens), plus survey-weighted qgcomp and WQS regression as sensitivity analyses. **Independent-cycle replication** (added 2026-12-01): the primary single-exposure models were re-estimated in NHANES 2005–2010 (n=1,651, non-overlapping cycles); MEHHP replicated at β=0.064 (P=2.3×10⁻⁴), two-period pooled β=0.060 (P=2.6×10⁻⁷, I²=0%) (Table S19). **Machine-learning layer** (added 2026-12-01): LightGBM with nested CV predicting early insulin resistance (HOMA-IR >2.6); out-of-fold TreeSHAP ranks MEHHP first among DEHP metabolites (7th of 27 exposures overall), while the chemical panel adds no incremental AUC over clinical covariates (ΔAUC −0.005) (Table S20, Supplementary Fig. S2). **Robustness extensions** (added 2026-12-01): E-values for unmeasured confounding of the MEHHP association (point 1.36, CI limit 1.22; Table S21); DEHP-only panel ML rerun (Table S22); continuous-outcome ML (Table S23); obesity-stratified MEHHP SHAP attribution (Supplementary Fig. S3); second cis-MR outcome, MAGIC fasting insulin — liver NR3C2 FDR-significant (Table S24). **Exposure-trend analysis** (added 2026-12-17): survey-weighted geometric means and design-based trend tests across the four cycles for eight urinary biomarkers plus ΣDEHP molar sum (Table S37); DEHP metabolites declined 20–45% across 2011–2018 while the DINCH substitute marker MHNCH rose +154%, documenting the plasticizer-substitution transition within the study window.
4. **Computational toxicology**: experimental BioAssay target spectrum (Tox21/ToxCast via PubChem), background-corrected pathway enrichment, and external transcriptomic validation in MEHP-treated human liver organoids (GSE293605). Three bounding layers added 2026-12-01: (i) ChEMBL/Tox21 in-vitro potency vs human urinary exposure (margin-of-exposure, Table S16); (ii) liver cell-type localization in the Human Protein Atlas single-cell consensus (Table S18); (iii) target-level cis-Mendelian randomization, GTEx v10 lead cis-eQTLs (eQTL Catalogue) against FinnGen R12 type 2 diabetes (Table S17). Qualitative replication in a second transcriptome (GSE160826, MEHP-treated HepG2).

## Data sources (all public)

- NHANES 2011–2018 laboratory, examination, and questionnaire files (primary), plus NHANES 2005–2010 for independent-cycle replication — https://www.cdc.gov/nchs/nhanes/
- PubChem BioAssay records for DEHP (CID 8343), MEHP (20393), MEHHP (170295), MECPP (148386)
- GSE293605 (MEHP- vs vehicle-treated human liver organoids) — https://www.ncbi.nlm.nih.gov/geo/
- GSE160826 (MEHP-treated HepG2 ± macrophage co-culture) — qualitative replication
- ChEMBL (EBI REST API) quantitative bioactivity for DEHP (CHEMBL402794) / MEHP (CHEMBL1867438)
- Human Protein Atlas single-cell RNA consensus (`rna_single_cell_type_tissue.tsv.zip`, v23)
- GTEx v10 cis-eQTL via eQTL Catalogue (liver QTD000266, n=261; whole blood QTD000356, n=800)
- FinnGen R12 type 2 diabetes summary statistics (82,878 cases / 403,489 controls)

## Repository layout

```
R/
  install_packages.R           # R package dependencies
  analysis_BlockA_final.R      # main survey-weighted single-exposure / RCS / qgcomp analyses
  analysis_sensitivity_pack.R  # S5–S10: weighted qgcomp, weighted WQS, LOCO,
                               #        obesity interaction, ROS multiple imputation, RCS SE
  table1_full.R                # Table 1 (weighted baseline characteristics)
  run_replication_2005_2010.R  # Table S19: independent-cycle replication (NHANES 2005-2010)
  run_evalue_s21.R             # Table S21: E-values for unmeasured confounding
python/
  build_nhanes_matrix.py       # download/merge NHANES cycles into analysis matrix
  prepare_blockA_dataset.py    # analytic dataset construction (inclusion/exclusion)
  add_detection_flags.py       # detection-rate flags for low-detection analytes
  make_table1.py               # Table 1 export
  make_tables_final.py         # main tables
  make_supplementary.py        # Supplementary tables S1–S13
  run_blockA_signal_check.py   # single-exposure signal check
  run_dehp_priority.py         # DEHP-family prioritization
  run_subgroup_analysis.py     # subgroup / interaction analyses
  run_network_tox_ctd.py       # compound–target spectrum from PubChem BioAssay
  run_target_spectrum_pubchem.py
  plot_fig6_concept.py          # Figure 1: index-construction concept figure
  run_trend_s37.py              # Table S37: survey-weighted exposure trends, 2011-2018 (design-based Taylor linearization)
  analyze_chembl_moe2.py        # Table S16: ChEMBL potency vs urinary exposure (MoE)
  fetch_chembl_pages.py         #   helper: paginated ChEMBL fetch
  analyze_singlecell_liver.py   # Table S18: HPA liver cell-type enrichment of core targets
  query_finngen_t2d.py          # tabix-over-HTTP client for FinnGen R12 T2D (no local sumstats)
  finalize_mr_s17.py            # Table S17: cis-MR Wald-ratio estimates + FDR
  analyze_gse160826.py          # second transcriptome sign-concordance (needs GEO FPKM matrix)
  browser_slice_download.py     # helper: range-slice download through WebBridge browser
  apply_p2346_backfill.py       # manuscript backfill script for the three new layers (auditable)
  replication_build_2005_2010.py # build NHANES 2005-2010 replication dataset
  make_table_s19.py             # Table S19 markdown export
  run_ml_early_ir.py            # Table S20 + Fig S2: nested-CV LightGBM, TreeSHAP, calibration, DCA
  run_ml_extensions.py          # Tables S22/S23 + Fig S3: DEHP-only, continuous outcome, SHAP x obesity
  make_tables_s21_s23.py        # Tables S21-S23 markdown export
  scan_magic_fi.py              # scan MAGIC fasting-insulin sumstats for the 17 lead cis-eQTLs
  make_table_s24.py             # Table S24 markdown export
  run_enrichment.py            # background-corrected pathway enrichment
  run_geo_validation.py        # GSE293605 organoid validation + hypergeometric test
  run_mechanism_sensitivity.py # direct-evidence sensitivity spectrum
  plot_from_R.py               # Figures 2–4 from R outputs
  plot_fig1.py                 # Figure 1 (flowchart)
  plot_fig5.py                 # Figures 5A–C (network, enrichment, seed recovery)
  plot_fig5d.py                # Figure 5D (GEO validation)
  plot_graphical_abstract.py
  plot_ga_er.py                # Graphical abstract (Environmental Research version, 1328x531)
```

## Requirements

- R ≥ 4.4 (`survey`, `qgcomp`, `gWQS`, `NADA`, `rms`, `tidyverse`; see `R/install_packages.R`)
- Python ≥ 3.10 (`pandas`, `numpy`, `matplotlib`, `requests`, `openpyxl`)

## Notes

- Bayesian kernel machine regression (BKMR) is included as an unweighted sensitivity layer for the DEHP four-metabolite mixture (fixed random subsample n=1,000 for computational feasibility; 3,000 MCMC iterations with variable selection; `R/analysis_bkmr.R`; Table S32). Mixture inference in the main text relies on qgcomp + WQS.
- Quantile g-computation was fitted on unweighted complete cases; survey-weighted qgcomp/WQS are provided as sensitivity analyses (Tables S9–S10).
- Weight variable naming: columns named `wt_*_placeholder` are the final analysis weights, not temporary placeholders (the suffix is a legacy artifact from the data-build stage and is kept for column-name compatibility with the shipped analytic dataset). The exposure weight `wt_exposure_blockA_8yr_placeholder` combines the cycle-specific phthalate subsample weights exactly as documented by NHANES: WTSA2YR for 2011–2012 (phthalate subsample A) and WTSB2YR for 2013–2018 (subsample B), divided by 4 to form 8-year weights. Fasting-subsample analyses use WTSAF2YR/4 (`wt_fasting_8yr_placeholder`).

## Contact

Hao Yu (yuhao198005@sina.com), Yuan Kong (17790992168@163.com), Department of Endocrinology, General Hospital of Northern Theater Command, Shenyang, China.
