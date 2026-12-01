# -*- coding: utf-8 -*-
"""用 R/survey 复核输出重画正式版 Fig 2/3/4/S1。
输入: R复核包/nhanes_matrix_out/blockA_results_final/
输出: nhanes_matrix_out/figs/ (覆盖信号版同名图)"""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(".")
RES = ROOT / "R复核包" / "nhanes_matrix_out" / "blockA_results_final"
FIGS = ROOT / "nhanes_matrix_out" / "figs"
FIGS.mkdir(parents=True, exist_ok=True)

C_POS = "#b2182b"; C_MAIN = "#31547a"

# ---------------- Fig 2: 单暴露森林图 ----------------
s = pd.read_csv(RES / "single_log_HOMA_IR.csv")
abbr = pd.read_csv(ROOT / "投稿包" / "tables" / "Table2_detection_single_exposure.csv")[["code", "abbr", "det"]]
s = s.merge(abbr, left_on="exposure", right_on="code", how="left")
s["lo"] = s["estimate"] - 1.96 * s["se"]; s["hi"] = s["estimate"] + 1.96 * s["se"]
dehp = {"URXMHH", "URXECP", "URXMOH", "URXMHP"}
grp_order = ["PHTHALATE", "PHENOL_PARABEN", "PFAS"]
grp_name = {"PHTHALATE": "Phthalate metabolites", "PHENOL_PARABEN": "Phenols / parabens", "PFAS": "PFAS"}

fig, axes = plt.subplots(1, 3, figsize=(13.5, 6.2), sharex=True,
                         gridspec_kw={"width_ratios": [13, 7, 5]})
for ax, g in zip(axes, grp_order):
    d = s[s.group == g].sort_values("estimate").reset_index(drop=True)
    y = np.arange(len(d))
    sig = d["q_value"] < 0.05
    ax.axvline(0, color="black", lw=0.8, ls="--")
    for i, r in d.iterrows():
        c = C_POS if sig.iloc[i] else C_MAIN
        ax.plot([r.lo, r.hi], [i, i], color=c, lw=1.5, solid_capstyle="round")
        ax.scatter([r.estimate], [i], s=34, color=c, edgecolor="white", zorder=3)
    labels = []
    for _, r in d.iterrows():
        lab = r.abbr if pd.notna(r.abbr) else r.exposure
        if r.exposure in dehp: lab += " *"
        if r.low_detect: lab += " †"
        labels.append(lab)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8)
    ax.set_title(grp_name[g], fontsize=10, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_xlim(-0.16, 0.16)
for ax in axes: ax.set_xlim(-0.16, 0.16)
axes[1].set_xlabel("β per log-unit exposure on log HOMA-IR (95% CI)", fontsize=9)
fig.suptitle("Fig 2. Single-exposure associations with log HOMA-IR (survey-weighted; red: FDR q<0.05)",
             fontsize=11, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(FIGS / "Fig2_forest.png", dpi=300, bbox_inches="tight")
print("wrote Fig2_forest.png")

# ---------------- Fig 3: RCS 曲线 ----------------
rcs = pd.read_csv(ROOT / "nhanes_matrix_out" / "blockA_sensitivity" / "S10_Fig3_RCS_SEfixed.csv")
rcs["se"] = rcs["se_fixed"]  # 修正版 SE：含参考点方差
pv = pd.read_csv(RES / "Fig3_RCS_pvalues_final.csv").set_index("exposure")
df = pd.read_csv(ROOT / "nhanes_matrix_out" / "BlockA_analytic_dataset_v3.csv")
df = df[df["analysis_core_blockA"] == True]
meta = {"URXMHH": "MEHHP", "URXECP": "MECPP", "URXMOH": "MEOHP", "URXMHP": "MEHP"}
fig, axes = plt.subplots(2, 2, figsize=(10.5, 8))
for ax, v in zip(axes.flat, ["URXMHH", "URXECP", "URXMOH", "URXMHP"]):
    d = rcs[rcs.exposure == v]
    ax.fill_between(d.x, d.y - 1.96 * d.se, d.y + 1.96 * d.se, color=C_MAIN, alpha=0.18, lw=0)
    ax.plot(d.x, d.y, color=C_POS, lw=2)
    ax.axhline(0, color="black", lw=0.7, ls="--")
    lv = np.log(pd.to_numeric(df[v], errors="coerce")).dropna()
    ax2 = ax.twinx()
    ax2.hist(lv, bins=40, color="#999999", alpha=0.25, density=True)
    ax2.set_yticks([]); ax2.spines[["top", "right"]].set_visible(False)
    r = pv.loc[v]
    ax.set_title(f"{meta[v]}  (P_overall={r.p_overall:.3g}, P_nonlinear={r.p_nonlinear:.3g})", fontsize=9.5)
    ax.set_xlabel("log urinary concentration", fontsize=8.5)
    ax.set_ylabel("Δ log HOMA-IR (ref = weighted median)", fontsize=8.5)
    ax.spines[["top"]].set_visible(False)
fig.suptitle("Fig 3. Restricted cubic spline dose–response of DEHP metabolites (survey-weighted, 3 knots)",
             fontsize=11, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(FIGS / "Fig3_RCS.png", dpi=300, bbox_inches="tight")
print("wrote Fig3_RCS.png")

# ---------------- Fig 4: qgcomp ----------------
def read_psi(txt):
    t = (RES / txt).read_text()
    m = re.search(r"psi1\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", t)
    return float(m.group(1)), float(m.group(3)), float(m.group(4))
mix = [("DEHP subset", "qgcomp_DEHP_subset.txt"),
       ("All 13 phthalate-family", "qgcomp_PHTHALATE_all13.txt"),
       ("PFAS", "qgcomp_PFAS.txt"),
       ("Phenols / parabens", "qgcomp_PHENOL_PARABEN.txt")]
psi = pd.DataFrame([(n, *read_psi(f)) for n, f in mix], columns=["mix", "psi", "lo", "hi"])
w = pd.read_csv(RES / "qgcomp_DEHP_subset_weights.csv")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1, 1.1]})
y = np.arange(len(psi))
a1.axvline(0, color="black", lw=0.8, ls="--")
for i, r in psi.iterrows():
    c = C_POS if r["psi"] > 0 else C_MAIN
    a1.plot([r.lo, r.hi], [i, i], color=c, lw=1.8, solid_capstyle="round")
    a1.scatter([r["psi"]], [i], s=42, color=c, edgecolor="white", zorder=3)
    a1.text(0.062, i, f"ψ={r['psi']:+.3f} ({r.lo:+.3f}, {r.hi:+.3f})", fontsize=7.5, va="center")
a1.set_yticks(y); a1.set_yticklabels(psi["mix"], fontsize=9)
a1.invert_yaxis()
a1.set_xlim(-0.22, 0.09)
a1.set_xlabel("Mixture joint effect ψ (95% CI)", fontsize=9)
a1.set_title("A  Joint mixture effects (qgcomp)", fontsize=10, fontweight="bold", loc="left")
a1.spines[["top", "right"]].set_visible(False)

order = pd.concat([w.dropna(subset=["pos_weight"]).sort_values("pos_weight", ascending=False),
                   w.dropna(subset=["neg_weight"]).sort_values("neg_weight", ascending=False)])
labels, vals, colors = [], [], []
for _, r in order.iterrows():
    labels.append(r.exposure)
    if pd.notna(r.pos_weight):
        vals.append(r.pos_weight); colors.append(C_POS)
    else:
        vals.append(-r.neg_weight); colors.append(C_MAIN)
yy = np.arange(len(vals))
a2.barh(yy, vals, color=colors, alpha=0.85, height=0.7)
a2.axvline(0, color="black", lw=0.8)
name_map = {"URXMHH": "MEHHP", "URXECP": "MECPP", "URXMOH": "MEOHP", "URXMHP": "MEHP"}
a2.set_yticks(yy); a2.set_yticklabels([name_map.get(l, l) for l in labels], fontsize=8.5)
a2.invert_yaxis()
a2.set_xlabel("Directional weight (red = positive, blue = negative)", fontsize=9)
a2.set_title("B  DEHP-subset directional weights", fontsize=10, fontweight="bold", loc="left")
a2.spines[["top", "right"]].set_visible(False)
fig.suptitle("Fig 4. Mixture analysis: directional cancellation and MEHHP prioritization", fontsize=11, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(FIGS / "Fig4_qgcomp.png", dpi=300, bbox_inches="tight")
print("wrote Fig4_qgcomp.png")

# ---------------- Fig S1: 亚组森林图 ----------------
sub = pd.read_csv(RES / "Subgroup_MEHHP_final.csv")
sub["lo"] = sub["beta"] - 1.96 * sub["se"]; sub["hi"] = sub["beta"] + 1.96 * sub["se"]
fig, ax = plt.subplots(figsize=(7.5, 4.8))
y = 0; ypos, ylab = [], []
for label in ["Sex", "Obesity", "Age", "Glycemic status"]:
    d = sub[sub.subgroup == label]
    y += 1
    for _, r in d.iterrows():
        ax.plot([r.lo, r.hi], [y, y], color=C_MAIN, lw=1.4, solid_capstyle="round")
        ax.scatter([r.beta], [y], s=30, color=C_POS, edgecolor="white", zorder=3)
        ax.text(0.145, y, f"n={int(r.n):,}  β={r.beta:+.3f} ({r.lo:+.3f}, {r.hi:+.3f})",
                va="center", fontsize=7.5, color="#333333")
        ypos.append(y); ylab.append(r.level)
        y += 1
    ax.text(0.145, y - 0.55, f"P_interaction = {d.p_interaction.iloc[0]:.3g}",
            va="center", fontsize=7.2, style="italic", color="#7a1f1f")
    y += 0.6
ax.axvline(0, color="black", lw=0.8, ls="--")
ax.set_ylim(-0.5, y + 0.3)
ax.set_yticks(ypos); ax.set_yticklabels(ylab, fontsize=8)
ax.set_xlim(-0.15, 0.30)
ax.set_xlabel("β of log MEHHP per log-unit (95% CI)", fontsize=9)
ax.set_title("Fig S1. Subgroup associations of MEHHP with log HOMA-IR (survey-weighted)",
             fontsize=10, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.tight_layout()
fig.savefig(FIGS / "FigS1_subgroup_forest.png", dpi=300, bbox_inches="tight")
print("wrote FigS1_subgroup_forest.png")
