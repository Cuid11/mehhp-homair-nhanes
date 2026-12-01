# -*- coding: utf-8 -*-
"""生成 Supplementary Materials（Markdown 版）。
输入: R复核包 blockA_results_final + network_tox 各表
输出: 投稿包/Supplementary_Materials.md"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(".")
RES = ROOT / "R复核包" / "nhanes_matrix_out" / "blockA_results_final"
ROOT2 = Path(".")
NT = ROOT / "nhanes_matrix_out" / "network_tox"
OUT = ROOT / "投稿包" / "Supplementary_Materials.md"

abbr_map = pd.read_csv(ROOT / "投稿包" / "tables" / "Table2_detection_single_exposure.csv")[["code", "abbr"]].set_index("code")["abbr"].to_dict()

def fp(p):
    if pd.isna(p): return "—"
    return "<0.001" if p < 0.001 else f"{p:.3f}"

def single_table(csv, note, logistic=False):
    d = pd.read_csv(RES / csv)
    d["abbr"] = d["exposure"].map(abbr_map).fillna(d.exposure)
    lines = []
    for g in ["PHTHALATE", "PHENOL_PARABEN", "PFAS"]:
        dd = d[d.group == g] if "group" in d.columns else d
        for _, r in dd.iterrows():
            lo, hi = r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se
            if logistic:
                cell = f"{np.exp(r.estimate):.2f} ({np.exp(lo):.2f}, {np.exp(hi):.2f})"
            else:
                cell = f"{r.estimate:+.3f} ({lo:+.3f}, {hi:+.3f})"
            lines.append(f"| {g} | {r.abbr} | {cell} | {fp(r.p_value)} | {fp(r.q_value)} |")
    return lines

L = []
A = L.append
A("# Supplementary Materials")
A("")
A("**Multi-class endocrine-disrupting chemical exposure and early glucose dysregulation in non-diabetic US adults: mixture analysis of NHANES 2011–2018 prioritizes the DEHP oxidative metabolite MEHHP**")
A("")
A("---")
A("")
A("## Supplementary Methods: sensitivity analyses")
A("")
A("Four pre-specified sensitivity analyses were conducted: **S1** excluded 37 participants self-reporting \"borderline\" diabetes; **S2** remodelled the eight analytes with <70% detection as detected/undetected binary indicators; **S3** re-weighted using fasting-subsample weights; **S4** additionally adjusted for smoking status, current alcohol use, and physical activity. All models are survey-weighted (strata/PSU, NHANES 8-year weights) with the primary covariate set (age, sex, race/ethnicity, poverty–income ratio, education, BMI, log urinary creatinine, survey cycle).")
A("")
A("## Table S1. Single-exposure associations with secondary outcomes (OR per log-unit)")
A("")
A("### S1a. Elevated HOMA-IR (>2.6), survey-weighted logistic regression")
A("")
A("| Class | Analyte | OR (95% CI) | p | FDR q |")
A("|---|---|---|---|---|")
L += single_table("single_high_HOMA_IR_2_6.csv", "", logistic=True)
A("")
A("### S1b. Prediabetes (ADA criteria), survey-weighted logistic regression")
A("")
A("| Class | Analyte | OR (95% CI) | p | FDR q |")
A("|---|---|---|---|---|")
L += single_table("single_prediabetes.csv", "", logistic=True)
A("")
A("## Table S2. S1 — excluding borderline diabetes (n=37), log HOMA-IR")
A("")
A("| Class | Analyte | β (95% CI) | p | FDR q |")
A("|---|---|---|---|---|")
L += single_table("single_log_HOMA_IR_sensNoBorderline.csv", "")
A("")
A("## Table S3. S2 — low-detection analytes as detected/undetected, log HOMA-IR")
A("")
s2 = pd.read_csv(RES / "single_log_HOMA_IR_sensDichotomized.csv")
s2["abbr"] = s2["exposure"].map(abbr_map).fillna(s2.exposure)
A("| Analyte | β detected vs below LOD (95% CI) | p | FDR q |")
A("|---|---|---|---|")
for _, r in s2.iterrows():
    lo, hi = r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se
    A(f"| {r.abbr} | {r.estimate:+.3f} ({lo:+.3f}, {hi:+.3f}) | {fp(r.p_value)} | {fp(r.q_value)} |")
A("")
A("## Table S4. S3 — fasting-subsample weights, log HOMA-IR")
A("")
A("| Class | Analyte | β (95% CI) | p | FDR q |")
A("|---|---|---|---|---|")
L += single_table("single_log_HOMA_IR_sensFastingWeight.csv", "")
A("")
A("## Table S5. S4 — additional behavioral adjustment (smoking, alcohol, physical activity), log HOMA-IR")
A("")
A("| Class | Analyte | β (95% CI) | p | FDR q |")
A("|---|---|---|---|---|")
L += single_table("single_log_HOMA_IR_sensBehavioral.csv", "")
A("")
A("## Table S6. DEHP-family core target spectrum (70 targets after human-ortholog harmonization, from 929 experimental BioAssay records)")
A("")
core = pd.read_csv(NT / "sensitivity" / "core_targets_cleaned.csv").sort_values("total_support", ascending=False)
A("| Gene | Compounds with support | Total supporting assays | In literature seed set |")
A("|---|---|---|---|")
for _, r in core.iterrows():
    A(f"| {r.gene_symbol} | {int(r.n_compounds)}/4 | {int(r.total_support)} | {'Yes' if r.in_seed else 'No'} |")
A("")
A("## Table S7. Pathway enrichment of 70 core targets (background-corrected hypergeometric; top 20 by BH q)")
A("")
enr = pd.read_csv(NT / "sensitivity" / "enrichment_core70_bg278.csv").sort_values("qvalue_BH").head(20)
A("| Library | Term | BH q | Overlap n |")
A("|---|---|---|---|")
for _, r in enr.iterrows():
    A(f"| {r.library} | {r.term} | {r.qvalue_BH:.2e} | {int(r.overlap)} |")
A("")
A("## Table S8. External transcriptomic validation (GSE293605, MEHP vs DMSO human liver organoids, n=3 per group)")
A("")
v = pd.read_csv(NT / "GSE293605_MEHP_core_target_validation.csv").sort_values("padj")
A("| Gene | Set | log2FC | p | padj |")
A("|---|---|---|---|---|")
for _, r in v.iterrows():
    A(f"| {r.gene_upper} | {str(r['set']).replace('core75', 'core')} | {r.log2FoldChange:+.3f} | {r.pvalue:.2e} | {r.padj:.2e} |")
A("")
SENS = ROOT2 / "nhanes_matrix_out" / "blockA_sensitivity"

A("## Table S9. S5 — survey-weighted quantile g-computation (mixture joint effects)")
A("")
qg = pd.read_csv(SENS / "S5_qgcomp_weighted_psi.csv")
A("| Mixture | ψ (weighted) | 95% CI (bootstrap B=1000) |")
A("|---|---|---|")
for _, r in qg.iterrows():
    A(f"| {r.mixture} | {r.psi_boot:+.3f} | {r.ci_low:+.3f} to {r.ci_high:+.3f} |")
A("")
A("Note: unweighted primary estimates were DEHP subset ψ=+0.019 (−0.012 to +0.049) and all-13 phthalates ψ=−0.049 (−0.129 to +0.032).")
A("")

A("## Table S10. S6 — survey-weighted WQS regression (DEHP subset)")
A("")
wqs = pd.read_csv(SENS / "S6_WQS_DEHP.csv")
A("| Direction | WQS β | p |")
A("|---|---|---|")
for _, r in wqs.iterrows():
    if pd.notna(r.estimate):
        A(f"| {r.direction} | {r.estimate:+.3f} | {r.p_value:.3f} |")
    else:
        A(f"| {r.direction} | not estimable | — |")
A("")

A("## Table S11. S7 — leave-one-cycle-out sensitivity (MEHHP, survey-weighted)")
A("")
lo = pd.read_csv(SENS / "S7_LOCO_MEHHP.csv")
A("| Omitted cycle | n | β (95% CI) | p |")
A("|---|---|---|---|")
for _, r in lo.iterrows():
    A(f"| {r.omitted_cycle} | {int(r.n)} | {r.beta:+.3f} ({r.lo:+.3f} to {r.hi:+.3f}) | {r.p:.2e} |")
A("")

A("## Table S12. S8 — MEHHP × obesity interaction without BMI adjustment")
A("")
it = pd.read_csv(SENS / "S8_interaction_noBMI.csv")
A("| Term | β | 95% CI | p |")
A("|---|---|---|---|")
for _, r in it.iterrows():
    A(f"| MEHHP × obesity interaction | {r.beta:+.3f} | {r.lo:+.3f} to {r.hi:+.3f} | {r.p_interaction:.3f} |")
    A(f"| MEHHP, non-obese stratum | {r.beta_nonobese:+.3f} | {r.beta_nonobese - 1.96 * r.se_nonobese:+.3f} to {r.beta_nonobese + 1.96 * r.se_nonobese:+.3f} | — |")
    A(f"| MEHHP, obese stratum | {r.beta_obese:+.3f} | {r.beta_obese - 1.96 * r.se_obese:+.3f} to {r.beta_obese + 1.96 * r.se_obese:+.3f} | — |")
A("")

A("## Table S13. S9 — ROS multiple-imputation sensitivity for low-detection analytes (m=20, Rubin pooling)")
A("")
ros = pd.read_csv(SENS / "S9_ROS_imputation.csv")
A("| Analyte | β (95% CI) | p |")
A("|---|---|---|")
for _, r in ros.iterrows():
    if pd.notna(r.beta):
        A(f"| {r.exposure} | {r.beta:+.4f} ({r.lo:+.4f} to {r.hi:+.4f}) | {r.p:.3f} |")
A("")
A("MEHHP (URXMHH, 99.4% detection) is included as a positive control; ROS imputation should leave its estimate essentially unchanged.")
A("")

A("## Table S14. S14 — paired bootstrap test of the mixture-effect difference (Δψ = ψ_DEHP subset − ψ_all-13 phthalates, B=500)")
A("")
lab = {"psi_DEHP_subset": "ψ, DEHP subset", "psi_all13_phthalate": "ψ, all-13 phthalates", "delta_psi": "Δψ (difference)"}
for tag, ttl in [("unweighted", "Unweighted (primary)"), ("weighted", "Survey-weighted")]:
    dp = pd.read_csv(SENS / f"S14_delta_psi_bootstrap_{tag}.csv")
    A(f"**{ttl}**")
    A("")
    A("| Item | Point | 95% bootstrap CI | One-sided p | Two-sided p |")
    A("|---|---|---|---|---|")
    for _, r in dp.iterrows():
        p1 = f"{r.p_one_sided:.3f}" if pd.notna(r.p_one_sided) else ""
        p2 = f"{r.p_two_sided:.3f}" if pd.notna(r.p_two_sided) else ""
        A(f"| {lab.get(r['item'], r['item'])} | {r.point:+.4f} | {r.ci_low:+.4f} to {r.ci_high:+.4f} | {p1} | {p2} |")
    A("")
A("B=500 paired bootstrap resamples per version; CI from the percentile bootstrap; two-sided p = 2 × min(P(Δ≤0), P(Δ≥0)). In the unweighted version Δψ=+0.067 (two-sided p=0.056); the survey-weighted version is smaller (Δψ=+0.018, two-sided p=0.70), so the pooled-vs-resolved contrast is interpreted as suggestive. Point estimates differ slightly from the main-text values (B=1000) owing to bootstrap resampling variability.")
A("")

A("## Table S15. S15 — creatinine-corrected concentrations (μg/g creatinine, log) as exposures, survey-weighted")
A("")
ccr = pd.read_csv(SENS / "S15_creatinine_corrected.csv")
A("| Analyte | β | 95% CI | p |")
A("|---|---|---|---|")
for _, r in ccr.iterrows():
    A(f"| {r.exposure} | {r.beta:+.4f} | {r.ci_low:+.4f} to {r.ci_high:+.4f} | {r.p:.4f} |")
A("")
A("Creatinine-corrected concentrations replace the log-creatinine covariate; estimates are per log-unit of the creatinine ratio.")
A("")

import os as _os
if _os.path.exists(SENS / "S11_BKMR_PIP.csv"):
    A("## Table S16. S11 — BKMR posterior inclusion probabilities (DEHP subset)")
    A("")
    pip = pd.read_csv(SENS / "S11_BKMR_PIP.csv")
    A("| Exposure | PIP |")
    A("|---|---|")
    for _, r in pip.iterrows():
        A(f"| {r.variable} | {r.PIP:.3f} |")
    A("")
    A("BKMR is unweighted (the bkmr package does not accept sampling weights) and serves as a non-linearity/interaction sensitivity analysis.")
    A("")

# --- P4/P6/P3 elevation tables (2026-12-01) ---
NTS = ROOT2 / "nhanes_matrix_out" / "sensitivity"
for md_name in ["TableS16_chembl_potency_vs_exposure.md",
                "TableS17_cisMR_T2D.md",
                "TableS18_liver_celltype.md",
                "TableS19_replication_2005_2010.md",
                "TableS20_ml_early_IR.md",
                "TableS21_evalue.md",
                "TableS22_ml_dehp_only.md",
                "TableS23_ml_continuous.md",
                "TableS24_cisMR_MAGIC_FI.md",
                "TableS25_attenuation_correction.md",
                "TableS26_phthalate_spearman.md",
                "TableS27_trio_qgcomp.md",
                "TableS28_hidetection_qgcomp.md"]:
    p = NTS / md_name
    if _os.path.exists(p):
        A("")
        A(p.read_text(encoding="utf-8"))
        A("")

A("## Supplementary Figure S1")
A("")
A("Subgroup associations of MEHHP with log HOMA-IR (forest plot; see main text Figure Legends). File: `figures/FigS1_subgroup_forest.png`.")
A("")
A("## Supplementary Figure S2")
A("")
A("Machine-learning layer for early insulin resistance (HOMA-IR > 2.6; LightGBM, nested cross-validation). "
  "A: top-15 features by aggregated out-of-fold TreeSHAP (red = EDC exposures, grey = covariates). "
  "B: calibration curves on out-of-fold predictions for the full model versus covariates only. "
  "C: decision curve analysis (net benefit across threshold probabilities). "
  "File: `figures/FigS2_ML_early_IR.png`.")
A("")
A("## Supplementary Figure S3")
A("")
A("MEHHP SHAP dependence in the machine-learning layer. "
  "A: per-sample TreeSHAP attribution of MEHHP versus log urinary MEHHP, coloured by obesity status "
  "(blue: BMI < 30; red: BMI \u2265 30). "
  "B: mean absolute MEHHP attribution by obesity stratum \u2014 32% larger in non-obese participants, "
  "independently mirroring the survey-weighted obesity interaction (\u00a73.6). "
  "File: `figures/FigS3_SHAP_MEHHP_obesity.png`.")
A("")
A("---")
A("*All epidemiological estimates are survey-weighted final versions (R 4.5.2, survey package; qgcomp B=1000 bootstrap).*")

OUT.write_text("\n".join(L), encoding="utf-8")
print("wrote", OUT, len(L), "lines")
