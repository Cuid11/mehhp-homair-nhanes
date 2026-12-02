# -*- coding: utf-8 -*-
"""Graphical Abstract: 五层证据链一页图（EI 投稿用，2026-12-02 更新）
输出: nhanes_matrix_out/figs/Graphical_Abstract.png"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(16.6, 6.50)  # 2.5:1 = Elsevier GA ratio)
ax.set_xlim(0, 16.6); ax.set_ylim(0, 6.50); ax.axis("off")

C = {"pop": "#dce9f5", "exp": "#e8f0dc", "mix": "#fdf0d5", "tri": "#fde2e2",
     "mech": "#f0e8f5", "out": "#f8d7da", "edge": "#6c7a89", "txt": "#1a1a1a",
     "accent": "#b2182b"}

def box(x, y, w, h, fc, title, lines, title_fs=10.5, fs=8.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.09",
                                fc=fc, ec=C["edge"], lw=1.2))
    ax.text(x + w/2, y + h - 0.34, title, ha="center", va="center",
            fontsize=title_fs, fontweight="bold", color=C["txt"])
    ax.text(x + w/2, y + (h - 0.55)/2, "\n".join(lines), ha="center", va="center",
            fontsize=fs, color=C["txt"], linespacing=1.5)

def arrow(x1, x2, y):
    ax.add_patch(FancyArrowPatch((x1, y), (x2, y), arrowstyle="-|>",
                                 mutation_scale=16, lw=1.6, color=C["edge"]))

ax.text(8.3, 6.24, "MEHHP, an oxidative DEHP metabolite, is the leading phthalate candidate for early insulin resistance",
        ha="center", fontsize=11.5, fontweight="bold", color=C["txt"])

yb, hb = 0.88, 5.08
box(0.25, yb, 2.85, hb, C["pop"], "POPULATION",
    ["NHANES 2011–2018", "2,254 non-diabetic adults", "fasting glucose & insulin",
     "log-HOMA-IR outcome", "survey-weighted", "",
     "replicated in NHANES", "2005–2010 (n=1,651):", "β=0.064, pooled 0.060,",
     "I²=0%"])
box(3.55, yb, 2.75, hb, C["exp"], "EXPOSURES",
    ["27 EDCs, 3 classes:", "7 PFAS · 7 phenols/", "parabens · 13 phthalate",
     "metabolites", "", "FDR-controlled", "single-exposure screen", "",
     "E-value 1.36 (CI 1.22)"])
box(6.75, yb, 3.0, hb, C["mix"], "MIXTURE ANALYSIS",
    ["Quantile g-computation:", "all-phthalate ψ=−0.049", "(directional cancellation)",
     "DEHP subset: MEHHP =", "90% of positive weight", "",
     "effect concentrated in", "non-obese adults",
     "P for interaction = 0.007"])
box(10.2, yb, 3.0, hb, C["tri"], "TRIANGULATION",
    ["4 independent methods rank", "MEHHP 1st in DEHP family:",
     "regression · qgcomp ·", "TreeSHAP · BKMR", "",
     "yet no clinical prediction", "gain: ΔAUC −0.005,", "excludes ≥0.01 —",
     "population-level effect"])
box(13.65, yb, 2.7, hb, C["mech"], "MECHANISM",
    ["929 experimental", "BioAssays → 70 core", "targets: nuclear",
     "receptors", "",
     "liver organoids:", "29/55 DE (OR=3.70)", "",
     "cis-MR: T2D + MAGIC", "fasting insulin (NR3C2)"])
for x1, x2 in [(3.10, 3.55), (6.30, 6.75), (9.75, 10.2), (13.2, 13.65)]:
    arrow(x1, x2, yb + hb/2)

ax.add_patch(FancyBboxPatch((0.25, 0.06), 16.1, 0.52, boxstyle="round,pad=0.06",
                            fc=C["out"], ec=C["accent"], lw=1.4))
ax.text(8.3, 0.32, "Within-class directional heterogeneity may explain null findings of total-phthalate mixture indices — a transferable, self-graded prioritization framework",
        ha="center", va="center", fontsize=9.4, fontweight="bold", color=C["accent"])

fig.savefig("nhanes_matrix_out/figs/Graphical_Abstract.png", dpi=300, bbox_inches="tight")
print("saved nhanes_matrix_out/figs/Graphical_Abstract.png")
