# -*- coding: utf-8 -*-
"""Build Table S19 (independent-cycle replication, NHANES 2005-2010) markdown."""
import pandas as pd
from pathlib import Path

SENS = Path("nhanes_matrix_out/sensitivity")
res = pd.read_csv(SENS / "replication_2005_2010_results.csv")
cyc = pd.read_csv(SENS / "replication_2005_2010_by_cycle.csv")
meta = pd.read_csv(SENS / "replication_meta_MEHHHP.csv")

# main-period anchors (survey-weighted, NHANES 2011-2018)
main_beta = {"log_MEHHP": 0.055, "log_MEOHP": 0.041, "log_MECPP": 0.039,
             "log_MCNP": -0.042, "log_MEP": -0.031}
names = {"log_MEHHP": "MEHHP", "log_MEOHP": "MEOHP", "log_MECPP": "MECPP",
         "log_MCNP": "MCNP", "log_MEP": "MEP"}

L = []
A = L.append
A("**Table S19. Independent-cycle replication in NHANES 2005\u20132010 (non-diabetic fasting adults \u226520 years, n=1,651; survey-weighted linear models on log-HOMA-IR)**")
A("")
A("Single-exposure models (mutually separate), adjusted for age, sex, race/ethnicity, poverty-income ratio, education, BMI, log-urinary creatinine and survey cycle; six-year fasting-subsample weights.")
A("")
A("| Metabolite | 2005\u20132010 \u03b2 (95% CI) | 2005\u20132010 P | 2011\u20132018 \u03b2 (primary) | Direction match |")
A("|---|---|---|---|---|")
for _, r in res.iterrows():
    ex = r.exposure
    mb = main_beta[ex]
    match = "Yes" if (r.beta * mb > 0) else "No"
    sig = "*" if r.p < 0.05 else ""
    A(f"| {names[ex]} | {r.beta:+.3f} ({r.ci_low:+.3f} to {r.ci_high:+.3f}) | {r.p:.2e}{sig} | {mb:+.3f} | {match} |")
A("")
A("Per-cycle MEHHP estimates:")
A("")
A("| Cycle | n | \u03b2 (95% CI) | P |")
A("|---|---|---|---|")
for _, r in cyc.iterrows():
    A(f"| {r.cycle} | {int(r.n)} | {r.beta:+.3f} ({r.ci_low:+.3f} to {r.ci_high:+.3f}) | {r.p:.3f} |")
A("")
A("Fixed-effect combination of the MEHHP estimate across periods:")
A("")
A("| Period | \u03b2 | SE | P |")
A("|---|---|---|---|")
for _, r in meta.iterrows():
    A(f"| {r.period} | {r.beta:+.4f} | {r.se:.4f} | {r.p:.2e} |")
A("")
A("Heterogeneity between periods: Cochran's Q=0.161 (P=0.688), I\u00b2=0.0%. "
  "The replication period (2005\u20132010) shares no participants with the primary period (2011\u20132018); "
  "both used the same NHANES laboratory methods for urinary phthalate metabolites, fasting glucose and insulin.")
A("")

out = SENS / "TableS19_replication_2005_2010.md"
out.write_text("\n".join(L), encoding="utf-8")
print("wrote", out)
