# -*- coding: utf-8 -*-
"""亚组×交互分析（信号版）：MEHHP 与 log HOMA-IR 的关联在性别/肥胖/年龄/糖尿病前期亚组中的差异。
输出: blockA_results/Subgroup_MEHHP_signal.csv + figs/FigS1_subgroup_forest.png"""
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path("nhanes_matrix_out")
RES = OUT / "blockA_results"
FIGS = OUT / "figs"

df = pd.read_csv(OUT / "BlockA_analytic_dataset_v2.csv")
df = df[df["analysis_core_blockA"] == True].copy()
df["log_MEHHP"] = np.log(pd.to_numeric(df["URXMHH"], errors="coerce"))
df["log_URXUCR"] = np.log(pd.to_numeric(df["URXUCR"], errors="coerce"))
WT = "wt_exposure_blockA_8yr_placeholder"

# 亚组变量
df["obese"] = (pd.to_numeric(df["BMXBMI"], errors="coerce") >= 30).map({True: "Obese (BMI≥30)", False: "Non-obese"})
df["sex"] = df["RIAGENDR"].map({1.0: "Male", 2.0: "Female"})
df["age60"] = (pd.to_numeric(df["RIDAGEYR"], errors="coerce") >= 60).map({True: "Age ≥60", False: "Age 20–59"})
df["pdm"] = df["prediabetes"].map({True: "Prediabetes", False: "Normoglycemia"})

BASE_COV = "RIDAGEYR + C(RIAGENDR) + C(RIDRETH1) + INDFMPIR + C(DMDEDUC2) + BMXBMI + log_URXUCR + C(cycle)"
# Sex 分层/交互时 sex 与 C(RIAGENDR) 完全共线，必须去掉性别协变量
COV_NO_SEX = "RIDAGEYR + C(RIDRETH1) + INDFMPIR + C(DMDEDUC2) + BMXBMI + log_URXUCR + C(cycle)"

def fit_beta(d, covs=BASE_COV):
    need = ["log_MEHHP", "log_HOMA_IR", WT, "RIDAGEYR", "RIAGENDR", "RIDRETH1",
            "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]
    dd = d[need].dropna().copy()
    w = dd[WT].astype(float); w = w / w.mean()
    fit = smf.wls(f"log_HOMA_IR ~ log_MEHHP + {covs}", data=dd, weights=w).fit(cov_type="HC1")
    b = fit.params["log_MEHHP"]; se = fit.bse["log_MEHHP"]
    return len(dd), b, b - 1.96 * se, b + 1.96 * se, fit.pvalues["log_MEHHP"]

def interaction_p(subvar, covs=BASE_COV):
    need = ["log_MEHHP", "log_HOMA_IR", WT, subvar, "RIDAGEYR", "RIAGENDR", "RIDRETH1",
            "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]
    dd = df[need].dropna().copy()
    w = dd[WT].astype(float); w = w / w.mean()
    fit = smf.wls(f"log_HOMA_IR ~ log_MEHHP * C({subvar}) + {covs}",
                  data=dd, weights=w).fit(cov_type="HC1")
    terms = [t for t in fit.params.index if t.startswith("log_MEHHP:C(")]
    if not terms:
        return np.nan
    R = np.zeros((len(terms), len(fit.params)))
    for i, t in enumerate(terms):
        R[i, list(fit.params.index).index(t)] = 1.0
    return float(fit.wald_test(R, scalar=True).pvalue)

rows = []
for label, subvar, covs in [("Sex", "sex", COV_NO_SEX), ("Obesity", "obese", BASE_COV),
                            ("Age", "age60", BASE_COV), ("Glycemic status", "pdm", BASE_COV)]:
    p_int = interaction_p(subvar, covs)
    for lev in df[subvar].dropna().unique():
        sub = df[df[subvar] == lev]
        n, b, lo, hi, p = fit_beta(sub, covs)
        rows.append({"subgroup": label, "level": lev, "n": n, "beta": b,
                     "ci_low": lo, "ci_high": hi, "p": p, "p_interaction": p_int})

res = pd.DataFrame(rows)
res.to_csv(RES / "Subgroup_MEHHP_signal.csv", index=False, encoding="utf-8-sig")
print(res.to_string(index=False))

# ---------- Fig S1 ----------
fig, ax = plt.subplots(figsize=(7.5, 4.6))
ypos, ylabels = [], []
y = 0
for label in ["Sex", "Obesity", "Age", "Glycemic status"]:
    sub = res[res.subgroup == label]
    y += 1
    ylabels.append((y + (len(sub) - 1) / 2, label))
    for _, r in sub.iterrows():
        ax.plot([r.ci_low, r.ci_high], [y, y], color="#31547a", lw=1.4, solid_capstyle="round")
        ax.scatter([r.beta], [y], s=30, color="#b2182b", edgecolor="white", zorder=3)
        ax.text(0.145, y, f"n={r.n:,}  β={r.beta:+.3f} ({r.ci_low:+.3f}, {r.ci_high:+.3f})",
                va="center", fontsize=7.5, color="#333333")
        ypos.append(y)
        y += 1
    p_int = sub.p_interaction.iloc[0]
    ax.text(0.145, y - 0.55, f"P_interaction = {p_int:.3g}", va="center", fontsize=7.2,
            style="italic", color="#7a1f1f")
    y += 0.6
ax.axvline(0, color="black", lw=0.8, ls="--")
ax.set_ylim(-0.5, y + 0.3)
ax.set_yticks(ypos)
ax.set_yticklabels([r.level for _, r in res.iterrows()], fontsize=8)
for yy, lab in ylabels:
    ax.text(-0.142, yy - 0.4, lab, fontsize=9, fontweight="bold", va="bottom")
ax.set_xlim(-0.15, 0.30)
ax.set_xlabel("β of log MEHHP per log-unit (95% CI)")
ax.set_title("Subgroup associations of MEHHP with log HOMA-IR (signal version, WLS + HC1)",
             fontsize=10, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.tight_layout()
fig.savefig(FIGS / "FigS1_subgroup_forest.png", dpi=300, bbox_inches="tight")
print("wrote", FIGS / "FigS1_subgroup_forest.png")
