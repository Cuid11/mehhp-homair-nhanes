# -*- coding: utf-8 -*-
"""Table 1 (signal version): baseline characteristics by HOMA-IR group (<=2.6 vs >2.6).
Weighted means/proportions use wt_fasting_8yr_placeholder; p-values are
signal-level (WLS+HC1 for continuous, weighted chi-square for categorical).
Final version to be replaced by R/survey output."""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

OUT = "nhanes_matrix_out"
df = pd.read_csv(f"{OUT}/BlockA_analytic_dataset_v2.csv")
df = df[df["analysis_core_blockA"] == True].copy()
WT = "wt_fasting_8yr_placeholder"
GRP = "high_HOMA_IR_2_6"  # True = HOMA-IR > 2.6
df["grp"] = df[GRP].astype(int)
w = df[WT].astype(float)

def wmean_sd(x, w):
    x = np.asarray(x, float); w = np.asarray(w, float)
    ok = ~np.isnan(x)
    x, w = x[ok], w[ok]
    m = np.average(x, weights=w)
    v = np.average((x - m) ** 2, weights=w)
    return m, np.sqrt(v)

def p_cont(x):
    d = pd.DataFrame({"y": x, "g": df["grp"], "w": w}).dropna()
    d["w"] = d["w"] / d["w"].mean()
    X = sm.add_constant(d["g"])
    f = sm.WLS(d["y"], X, weights=d["w"]).fit(cov_type="HC1")
    return f.pvalues["g"]

def p_cat(x):
    d = pd.DataFrame({"x": x, "g": df["grp"], "w": w}).dropna()
    d["w"] = d["w"] / d["w"].sum() * len(d)  # rescale to effective n (signal-level approx)
    tab = d.pivot_table(index="x", columns="g", values="w", aggfunc="sum", fill_value=0)
    return stats.chi2_contingency(tab)[1]

def row_cont(label, var, fmt="{:.1f} ({:.1f})"):
    x = pd.to_numeric(df[var], errors="coerce")
    cells = []
    for g in [0, 1]:
        m = df["grp"] == g
        mm, ss = wmean_sd(x[m], w[m])
        cells.append(fmt.format(mm, ss))
    m_all, s_all = wmean_sd(x, w)
    return [label, fmt.format(m_all, s_all)] + cells + [p_cont(x)]

def row_cat(label, var, levels, names):
    rows = []
    x = df[var]
    p = p_cat(x)
    for i, (lv, nm) in enumerate(zip(levels, names)):
        cells = []
        for g in [0, 1]:
            m = df["grp"] == g
            sub = df[m]
            pct = np.average((x[m] == lv).astype(float), weights=w[m]) * 100
            n_unw = int(((sub[var] == lv)).sum())
            cells.append(f"{n_unw:,} ({pct:.1f})")
        tot_pct = np.average((x == lv).astype(float), weights=w) * 100
        tot_n = int((x == lv).sum())
        rows.append([f"  {nm}", f"{tot_n:,} ({tot_pct:.1f})"] + cells + [p if i == 0 else ""])
    rows.insert(0, [label, "", "", "", ""])
    return rows

RACE = {1: "Mexican American", 2: "Other Hispanic", 3: "Non-Hispanic White",
        4: "Non-Hispanic Black", 5: "Other race / multi-racial"}
EDU = {1: "<9th grade", 2: "9–11th grade", 3: "High school / GED",
       4: "Some college / AA", 5: "College graduate or above"}
SMOKE = {0.0: "Never", 1.0: "Former", 2.0: "Current"}

lines = ["# Table 1. Baseline characteristics of 2,254 non-diabetic adults by HOMA-IR status (NHANES 2011–2018)", "",
         "| Characteristic | Overall (n=2,254) | HOMA-IR ≤2.6 | HOMA-IR >2.6 | p |",
         "|---|---|---|---|---|"]
n0, n1 = int((df.grp == 0).sum()), int((df.grp == 1).sum())
lines[2] = f"| Characteristic | Overall (n={len(df):,}) | HOMA-IR ≤2.6 (n={n0:,}) | HOMA-IR >2.6 (n={n1:,}) | p |"

def emit(r):
    p = r[4]
    ps = ("<0.001" if p < 0.001 else f"{p:.3f}") if isinstance(p, (float, np.floating)) else (p or "")
    lines.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {ps} |")

emit(row_cont("Age, years", "RIDAGEYR"))
emit(row_cont("BMI, kg/m²", "BMXBMI"))
emit(row_cont("Waist circumference, cm", "BMXWAIST"))
emit(row_cont("PIR (family income-to-poverty ratio)", "INDFMPIR", "{:.2f} ({:.2f})"))
emit(row_cont("Fasting glucose, mg/dL", "fasting_glucose_mgdl"))
emit(row_cont("Fasting insulin, µU/mL", "fasting_insulin_uuml"))
emit(row_cont("HOMA-IR", "HOMA_IR", "{:.2f} ({:.2f})"))
emit(row_cont("HOMA-β", "HOMA_BETA", "{:.1f} ({:.1f})"))
emit(row_cont("HbA1c, %", "HBA1C", "{:.2f} ({:.2f})"))
emit(row_cont("Sedentary time, min/day", "sedentary_min", "{:.0f} ({:.0f})"))
emit(row_cont("Urinary creatinine, mg/dL", "URXUCR", "{:.0f} ({:.0f})"))

for r in row_cat("Sex", "RIAGENDR", [1, 2], ["Male", "Female"]):
    emit(r)
for r in row_cat("Race/ethnicity", "RIDRETH1", list(RACE), list(RACE.values())):
    emit(r)
for r in row_cat("Education", "DMDEDUC2", list(EDU), list(EDU.values())):
    emit(r)
lvls = [l for l in [0.0, 1.0, 2.0] if l in set(df["smoking_status"].dropna())]
for r in row_cat("Smoking status", "smoking_status", lvls, [SMOKE.get(l, l) for l in lvls]):
    emit(r)
# current drinker / pa_active / prediabetes as yes/no
for lab, var in [("Current alcohol drinker", "current_drinker"),
                 ("Meets PA guidelines (active)", "pa_active"),
                 ("Prediabetes (ADA)", "prediabetes")]:
    x = df[var]
    xb = pd.to_numeric(x, errors="coerce")
    if xb.isna().all():
        xb = x.astype(str).str.lower().map({"true": 1, "false": 0, "yes": 1, "no": 0})
    dfx = df.copy(); dfx["_v"] = xb
    p = p_cat(xb)
    cells = []
    for g in [0, 1]:
        m = df["grp"] == g
        nn = int((xb[m] == 1).sum())
        pct = np.average((xb[m] == 1).astype(float), weights=w[m]) * 100
        cells.append(f"{nn:,} ({pct:.1f})")
    tn = int((xb == 1).sum()); tp = np.average((xb == 1).astype(float), weights=w) * 100
    emit([lab, f"{tn:,} ({tp:.1f})"] + cells + [p])

lines += ["",
"Weighted means (SD) or unweighted n (weighted %). Weights: fasting subsample weights rescaled to 8-year. "
"p values are signal-level (WLS+HC1 for continuous; weighted Pearson chi-square for categorical); "
"final version pending R/survey (svyglm / svychisq)."]
open(f"{OUT}/Table1_baseline.md", "w", encoding="utf-8").write("\n".join(lines))
print("\n".join(lines))
