# -*- coding: utf-8 -*-
"""用 R/survey 最终版输出重制 Table 1/2/3（投稿正式版）。
输入: R复核包/nhanes_matrix_out/blockA_results_final/
输出: 投稿包/tables/Table1_baseline.md, Table2_detection_single_exposure.{md,csv}, Table3_优先级汇总.md"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(".")
RES = ROOT / "R复核包" / "nhanes_matrix_out" / "blockA_results_final"
TAB = ROOT / "投稿包" / "tables"

# ---------------- Table 1 ----------------
cont = pd.read_csv(RES / "Table1_continuous_full.csv")
cat = pd.read_csv(RES / "Table1_categorical_full.csv")

name_c = {"RIDAGEYR": "Age, years", "INDFMPIR": "Poverty–income ratio", "BMXBMI": "BMI, kg/m²",
          "BMXWAIST": "Waist circumference, cm", "URXUCR": "Urinary creatinine, mg/dL",
          "fasting_glucose_mgdl": "Fasting glucose, mg/dL", "fasting_insulin_uuml": "Fasting insulin, μU/mL",
          "HOMA_IR": "HOMA-IR", "sedentary_min": "Sedentary time, min/day",
          "drinks_per_day": "Alcoholic drinks/day"}
name_v = {"RIAGENDR": "Sex", "RIDRETH3": "Race/ethnicity", "DMDEDUC2": "Education",
          "smoking_status": "Smoking status", "current_drinker": "Current alcohol use",
          "pa_active": "Physically active"}
lev = {"1": "Male", "2": "Female", "never": "Never", "former": "Former", "current": "Current",
       "0": "No", "1.0": "Yes"}
race = {"1": "Mexican American", "2": "Other Hispanic", "3": "Non-Hispanic White",
        "4": "Non-Hispanic Black", "6": "Non-Hispanic Asian", "7": "Other/multiracial"}
edu = {"1": "<9th grade", "2": "9–11th grade", "3": "High school/GED",
       "4": "Some college/AA", "5": "College graduate+"}

def fp(p):
    if pd.isna(p): return "—"
    return "<0.001" if p < 0.001 else f"{p:.3f}"

lines = ["# Table 1. Survey-weighted baseline characteristics by HOMA-IR status (NHANES 2011–2018, non-diabetic adults, n=2,254)",
         "",
         "| Characteristic | Overall (n=2,254) | HOMA-IR ≤2.6 (n=1,366) | HOMA-IR >2.6 (n=888) | P |",
         "|---|---|---|---|---|"]
for _, r in cont.iterrows():
    nm = name_c.get(r.variable, r.variable)
    lines.append(f"| {nm}, mean (SD) | {r.overall_mean:.1f} ({r.overall_sd:.1f}) | "
                 f"{r.group0_mean:.1f} ({r.group0_sd:.1f}) | {r.group1_mean:.1f} ({r.group1_sd:.1f}) | {fp(r.p_value)} |")
for v in ["RIAGENDR", "RIDRETH3", "DMDEDUC2", "smoking_status", "current_drinker", "pa_active"]:
    d = cat[cat.variable == v]
    pv = d.p_value.iloc[0]
    lines.append(f"| **{name_v[v]}, %** | | | | {fp(pv)} |")
    for _, r in d.iterrows():
        raw = r.value.split(".")[-1].replace(v, "")
        lab = (race.get(raw) if v == "RIDRETH3" else edu.get(raw) if v == "DMDEDUC2"
               else lev.get(raw, raw))
        lines.append(f"| &nbsp;&nbsp;{lab} | {r.overall_prop*100:.1f} | {r.group0_prop*100:.1f} | {r.group1_prop*100:.1f} | |")
lines += ["",
          "P values: Wald tests (continuous) and Rao–Scott χ² (categorical) from survey-weighted models.",
          "HOMA-IR = fasting glucose (mg/dL) × fasting insulin (μU/mL)/405."]
(TAB / "Table1_baseline.md").write_text("\n".join(lines), encoding="utf-8")
print("Table 1 rows:", len(lines))

# ---------------- Table 2 ----------------
s = pd.read_csv(RES / "single_log_HOMA_IR.csv")
old = pd.read_csv(TAB / "Table2_detection_single_exposure.csv")
m = old[["group", "abbr", "code", "parent", "matrix", "det", "det_n", "n"]].merge(
    s[["exposure", "estimate", "se", "p_value", "q_value"]], left_on="code", right_on="exposure", how="left")
m["beta"] = m["estimate"].round(4)
m["ci_lo"] = (m["estimate"] - 1.96 * m["se"]).round(4)
m["ci_hi"] = (m["estimate"] + 1.96 * m["se"]).round(4)
m["p"] = m["p_value"].round(4)
m["q"] = m["q_value"].round(4)
out = m[["group", "abbr", "code", "parent", "matrix", "det", "det_n", "n", "beta", "ci_lo", "ci_hi", "p", "q"]]
out = out.rename(columns={"ci_lo": "lo", "ci_hi": "hi"})
out.to_csv(TAB / "Table2_detection_single_exposure.csv", index=False, encoding="utf-8-sig")

md = ["# Table 2. Detection rates and single-exposure associations with log HOMA-IR (survey-weighted, final)",
      "",
      "| Class | Analyte | Detection % | β (95% CI) | p | FDR q |",
      "|---|---|---|---|---|---|"]
for g in ["PHTHALATE", "PHENOL_PARABEN", "PFAS"]:
    d = out[out.group == g]
    for _, r in d.iterrows():
        md.append(f"| {g} | {r.abbr} | {r.det:.1f} | {r.beta:+.3f} ({r.lo:+.3f}, {r.hi:+.3f}) | {fp(r.p)} | {fp(r.q)} |")
md += ["", "FDR q within chemical class (Benjamini–Hochberg). Survey-weighted linear regression,",
       "covariates: age, sex, race/ethnicity, PIR, education, BMI, log urinary creatinine, cycle."]
(TAB / "Table2_detection_single_exposure.md").write_text("\n".join(md), encoding="utf-8")
print("Table 2 rows:", len(out))

# ---------------- Table 3 ----------------
rcs = pd.read_csv(RES / "Fig3_RCS_pvalues_final.csv").set_index("exposure")
w = pd.read_csv(RES / "qgcomp_DEHP_subset_weights.csv").set_index("exposure")
b = s.set_index("exposure")
def bq(v):
    r = b.loc[v]
    return f"{r.estimate:+.3f} ({r.estimate-1.96*r.se:+.3f}, {r.estimate+1.96*r.se:+.3f})", fp(r.q_value)
rows = []
spec = [("URXMHH", "MEHHP（DEHP 氧化代谢物）", "99.0%", "171 靶点；顶层 ESR1/AR/PPARG", "1（主驱动）"),
        ("URXECP", "MECPP（DEHP 氧化代谢物）", "99.7%", "207 靶点", "2（支持性）"),
        ("URXMOH", "MEOHP（DEHP 氧化代谢物）", "99.2%", "经 DEHP/相似化合物覆盖", "3（仅敏感性）"),
        ("URXMHP", "MEHP（DEHP 母酯）", "59.0% ⚠️", "210 靶点", "4（仅敏感性）")]
for v, nm, det, tox, pri in spec:
    bt, qt = bq(v)
    r = rcs.loc[v]
    dose = f"P_overall={r.p_overall:.3g}，P_nonlinear={r.p_nonlinear:.3g}"
    pw, nw = w.loc[v, "pos_weight"], w.loc[v, "neg_weight"]
    wt = f"正向 {pw:.3f}" if pd.notna(pw) else f"负向 {nw:.3f}"
    rows.append(f"| {v} | {nm} | {bt} | {qt} | {dose} | {wt} | {det} | {tox} | {pri} |")
epb = b.loc["URXEPB"]
rows.append(f"| URXEPB | 对羟基苯甲酸乙酯（对照暴露） | {epb.estimate:+.3f} ({epb.estimate-1.96*epb.se:+.3f}, {epb.estimate+1.96*epb.se:+.3f}) | {fp(epb.q_value)} | — | — | 51.5% ⚠️ | — | 5（反向对照，不作保护性解读） |")
t3 = "\n".join([
    "# Table 3. DEHP 家族暴露优先级汇总表（survey 正式版，2026-11-30）",
    "",
    "> 全部数字为 R/survey 加权复核正式版（qgcomp B=1000）。",
    "",
    "| NHANES 变量 | 代谢物 | 单暴露 β (95% CI) | FDR q | RCS 剂量反应 | qgcomp 方向权重（DEHP 子集） | 检出率 | 实验靶点谱 | 优先级 |",
    "|---|---|---|---|---|---|---|---|---|"] + rows)
(TAB / "Table3_优先级汇总.md").write_text(t3, encoding="utf-8")
print("Table 3 done")
