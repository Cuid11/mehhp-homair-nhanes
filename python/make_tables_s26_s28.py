# -*- coding: utf-8 -*-
"""Generate Table S26 (Spearman matrix), S27 (oxidative-trio qgcomp), S28 (high-detection mixture)
from R outputs in nhanes_matrix_out/blockA_sensitivity/."""
import os
import pandas as pd

SENS = os.path.join("nhanes_matrix_out", "blockA_sensitivity")
OUT = os.path.join("nhanes_matrix_out", "sensitivity")
os.makedirs(OUT, exist_ok=True)

NAME = {"URXCNP":"MCNP","URXCOP":"MCOP","URXECP":"MECPP","URXMBP":"MnBP","URXMC1":"MCPP","URXMEP":"MEP",
        "URXMHH":"MEHHP","URXMHNC":"MHNCH","URXMHP":"MEHP","URXMIB":"MiBP","URXMNP":"MINP","URXMOH":"MEOHP","URXMZP":"MBzP"}

# ---------- S26 ----------
cm = pd.read_csv(os.path.join(SENS, "S26_phthalate_spearman_matrix.csv"), index_col=0)
short = [NAME.get(c.replace("log_", ""), c.replace("log_", "")) for c in cm.columns]
cm.index = short; cm.columns = short
lines = ["# Table S26. Spearman correlation matrix of the 13 log-transformed urinary phthalate metabolites (complete-case analytic sample, n=2,236)", ""]
lines.append("| | " + " | ".join(short) + " |")
lines.append("|" + "---|" * (len(short) + 1))
for idx, row in cm.iterrows():
    lines.append("| " + idx + " | " + " | ".join(f"{v:.2f}" for v in row.values) + " |")
lines += ["",
    "DEHP-family correlations are extremely high (MEHHP–MEOHP r=0.97, MEHHP–MECPP r=0.92, MEOHP–MECPP r=0.93, MEHP with oxidative metabolites r=0.67–0.72). At such collinearity, conditional (joint-model) coefficients are variance-inflated and can flip sign: the negative directional weights of MEOHP and MEHP in the DEHP-subset qgcomp therefore reflect coefficient instability under collinearity, not biological antagonism — both metabolites have positive marginal single-exposure associations. Directional-weight interpretation is robust only for contrasts between weakly correlated metabolites (e.g., the inverse weights of MCNP and MHNCH).",
    ""]
open(os.path.join(OUT, "TableS26_phthalate_spearman.md"), "w", encoding="utf-8").write("\n".join(lines))

# ---------- S27 ----------
rows = []
for ver in ["unweighted", "weighted"]:
    p = pd.read_csv(os.path.join(SENS, f"S27_trio_qgcomp_psi_{ver}.csv"))
    rows.append((ver, p.iloc[0]))
lines = ["# Table S27. Quantile g-computation restricted to the three oxidative DEHP metabolites (MEHHP, MECPP, MEOHP; detection >=99%)", "",
         "| Model | psi (joint effect per simultaneous quartile increase) | 95% CI | p |",
         "|---|---:|---:|---:|"]
for ver, r in rows:
    lines.append(f"| {ver} | {r.psi:+.4f} | {r.ci_low:+.4f} to {r.ci_high:+.4f} | {r.p:.3f} |")
wt = pd.read_csv(os.path.join(SENS, "S27_trio_qgcomp_weights_unweighted.csv"))
lines += ["", "Directional weights (unweighted): " +
          "; ".join(f"{NAME.get(r.exposure.replace('log_',''), r.exposure)} {r.weight:.2f} ({'positive' if r.dir=='pos' else 'negative'})" for r in wt.itertuples()) + ".",
          "",
          "The oxidative-trio joint estimate is directionally positive in both unweighted and weighted models, consistent with the DEHP-subset result; confidence intervals cross zero. MEOHP again takes a negative conditional weight despite a positive marginal association (see Table S26 collinearity note).",
          ""]
open(os.path.join(OUT, "TableS27_trio_qgcomp.md"), "w", encoding="utf-8").write("\n".join(lines))

# ---------- S28 ----------
rows = []
for ver in ["unweighted", "weighted"]:
    p = pd.read_csv(os.path.join(SENS, f"S28_hidetection_qgcomp_psi_{ver}.csv"))
    rows.append((ver, p.iloc[0]))
lines = ["# Table S28. Phthalate mixture restricted to analytes with >=70% detection (10 of 13; MINP, MHNCH and MEHP excluded)", "",
         "| Model | psi | 95% CI | p |",
         "|---|---:|---:|---:|"]
for ver, r in rows:
    lines.append(f"| {ver} | {r.psi:+.4f} | {r.ci_low:+.4f} to {r.ci_high:+.4f} | {r.p:.3f} |")
wt = pd.read_csv(os.path.join(SENS, "S28_hidetection_qgcomp_weights_unweighted.csv"))
pos = "; ".join(f"{NAME.get(r.exposure.replace('log_',''), r.exposure)} {r.weight:.2f}" for r in wt[wt.dir == "pos"].itertuples())
neg = "; ".join(f"{NAME.get(r.exposure.replace('log_',''), r.exposure)} {r.weight:.2f}" for r in wt[wt.dir == "neg"].itertuples())
lines += ["",
          f"Directional weights (unweighted): positive — {pos}; negative — {neg}.",
          "",
          "Excluding the three low-detection, LOD/√2-imputed analytes attenuates the inverse joint estimate (from psi=-0.049 to -0.021 unweighted), indicating that part of the inverse all-phthalate signal was contributed by imputation-heavy analytes. The remaining inverse weight is carried mainly by MCNP, and the positive weight by the DEHP oxidative metabolites (MEHHP 0.52, MECPP 0.20), leaving the qualitative directional-cancellation pattern intact.",
          ""]
open(os.path.join(OUT, "TableS28_hidetection_qgcomp.md"), "w", encoding="utf-8").write("\n".join(lines))

print("S26/S27/S28 written")
