# -*- coding: utf-8 -*-
"""Build Tables S21 (E-value), S22 (DEHP-only ML), S23 (continuous ML)."""
import json
import pandas as pd
from pathlib import Path

SENS = Path("nhanes_matrix_out/sensitivity")

# ---------- S21: E-value ----------
ev = pd.read_csv(SENS / "evalue_S21.csv")
b = ev.iloc[0]; c = ev.iloc[1]
L = []
A = L.append
A("**Table S21. E-value sensitivity analysis for unmeasured confounding of the MEHHP\u2013HOMA-IR association**")
A("")
A("E-values follow VanderWeele & Ding (Ann Intern Med 2017): the minimum strength of association "
  "(risk-ratio scale) that an unmeasured confounder would need to have with both the exposure and "
  "the outcome, conditional on the measured covariates, to fully explain away the observed "
  "exposure\u2013outcome association. Because the outcome is common (prevalence 39.4%), odds ratios "
  "were converted to approximate risk ratios by the square-root approximation (VanderWeele 2020); "
  "the continuous standardized effect was converted through Cohen's d \u2192 OR (Chinn 2000) \u2192 RR.")
A("")
A("| Outcome model | Estimate | Approx. RR (lower 95% CI) | E-value (point) | E-value (CI limit) |")
A("|---|---|---|---|---|")
A(f"| Binary, HOMA-IR > 2.6 (survey-weighted logistic) | OR 1.102 (0.951 to 1.277) | "
  f"{b.rr_approx:.3f} ({b.rr_lower:.3f}) | {b.evalue_point:.2f} | Not estimable (CI includes the null) |")
A(f"| Continuous, log-HOMA-IR (survey-weighted linear; primary analysis) | "
  f"d = 0.081 per SD of log-MEHHP | {c.rr_approx:.3f} ({c.rr_lower:.3f}) | {c.evalue_point:.2f} | {c.evalue_ci:.2f} |")
A("")
A("Interpretation: for the primary continuous association, an unmeasured confounder associated with "
  "both urinary MEHHP and HOMA-IR by a risk ratio of at least "
  f"{c.evalue_point:.2f}-fold each (above and beyond the measured covariates) could explain away the "
  f"association; the confidence-interval limit requires {c.evalue_ci:.2f}-fold. These are modest "
  "robustness values, typical of environmental-epidemiology effect sizes, and quantify \u2014 rather "
  "than eliminate \u2014 the concern of residual confounding. The dichotomized analysis is shown for "
  "completeness; loss of power on dichotomization is why the primary analysis retained the "
  "continuous outcome.")
(SENS / "TableS21_evalue.md").write_text("\n".join(L), encoding="utf-8")

# ---------- S22 + S23: ML extensions ----------
ext = json.load(open(SENS / "ml_extensions_summary.json"))
summ20 = json.load(open(SENS / "ml_early_ir_summary.json"))
auc_full27 = summ20["auc_full"]
s22 = ext["S22"]; s23 = ext["S23"]; fs3 = ext["FigS3"]

L = []
A = L.append
A("**Table S22. DEHP-only panel machine-learning rerun (test of the directional-cancellation prediction)**")
A("")
A("If the null all-phthalate mixture estimate reflects cancellation between oppositely directed "
  "metabolites, removing the counter-directed analytes should improve the incremental discrimination "
  "of the remaining DEHP-only panel. Same nested-CV LightGBM protocol as Table S20 "
  "(HOMA-IR > 2.6; n = 2,134; covariates identical).")
A("")
A("| Feature panel | Out-of-fold AUC | \u0394AUC vs covariates only (95% bootstrap CI) |")
A("|---|---|---|")
A(f"| Covariates only | {s22['auc_base']:.3f} | \u2014 |")
A(f"| Covariates + full 27-analyte panel | {auc_full27:.3f} | {s22['full_panel_delta']:+.4f} "
  f"({s22['full_panel_delta_ci'][0]:+.4f} to {s22['full_panel_delta_ci'][1]:+.4f}) |")
A(f"| Covariates + DEHP metabolites only (MEHP, MEHHP, MEOHP, MECPP) | {s22['auc_dehp']:.3f} | "
  f"{s22['delta']:+.4f} ({s22['delta_ci'][0]:+.4f} to {s22['delta_ci'][1]:+.4f}) |")
A("")
A(f"The DEHP-only panel likewise yielded no incremental discrimination: the upper bound of its "
  f"\u0394AUC confidence interval ({s22['delta_ci'][1]:+.3f}) excludes even a 0.01 gain. The directional-cancellation "
  "hypothesis therefore does not translate into predictive signal at the individual level \u2014 "
  "consistent with a small population-level effect shared among highly correlated metabolites, "
  "and with the mixture-level evidence remaining the appropriate level of inference.")
(SENS / "TableS22_ml_dehp_only.md").write_text("\n".join(L), encoding="utf-8")

L = []
A = L.append
A("**Table S23. Continuous-outcome machine learning (log-HOMA-IR) \u2014 robustness to outcome dichotomization**")
A("")
A("Same nested-CV protocol with a LightGBM regressor on log-HOMA-IR; performance expressed as "
  "out-of-fold R\u00b2 and \u0394R\u00b2 versus the covariates-only model (paired bootstrap, B = 2,000).")
A("")
A("| Feature panel | Out-of-fold R\u00b2 | \u0394R\u00b2 vs covariates only (95% bootstrap CI) |")
A("|---|---|---|")
A(f"| Covariates only | {s23['r2_base']:.4f} | \u2014 |")
A(f"| Covariates + full 27-analyte panel | {s23['r2_full']:.4f} | {s23['delta_r2']:+.4f} "
  f"({s23['delta_r2_ci'][0]:+.4f} to {s23['delta_r2_ci'][1]:+.4f}) |")
A(f"| Covariates + DEHP metabolites only | {s23['r2_dehp']:.4f} | {s23['delta_r2_dehp']:+.4f} "
  f"({s23['delta_r2_dehp_ci'][0]:+.4f} to {s23['delta_r2_dehp_ci'][1]:+.4f}) |")
A("")
A(f"The point estimate for the full panel is near zero ({s23['delta_r2']:+.4f} of variance explained), and "
  f"its confidence interval excludes a large predictive contribution (upper bound {s23['delta_r2_ci'][1]:+.4f}). The "
  "conclusion of \u00a73.8 therefore does not depend on the HOMA-IR > 2.6 cut-point: the exposure "
  "panel carries at most a small, population-level signal.")
A("")
A("Obesity-stratified MEHHP attribution (Supplementary Fig. S3): mean |SHAP| for MEHHP was "
  f"{fs3['mean_abs_shap_nonobese']:.4f} in non-obese participants (n = {fs3['n_nonobese']}) versus "
  f"{fs3['mean_abs_shap_obese']:.4f} in participants with obesity (n = {fs3['n_obese']}), "
  f"a {100*(fs3['mean_abs_shap_nonobese']/fs3['mean_abs_shap_obese']-1):.0f}% larger attribution "
  "in the non-obese stratum \u2014 independently mirroring the survey-weighted interaction "
  "(P_interaction = 0.007, \u00a73.6).")
(SENS / "TableS23_ml_continuous.md").write_text("\n".join(L), encoding="utf-8")

print("wrote TableS21/S22/S23")
