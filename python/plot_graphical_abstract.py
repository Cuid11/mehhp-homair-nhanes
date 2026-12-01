# -*- coding: utf-8 -*-
"""Graphical Abstract: 四层证据链一页图（EI 投稿用）
输出: nhanes_matrix_out/figs/Graphical_Abstract.png"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(13.4, 5.2))
ax.set_xlim(0, 13.4); ax.set_ylim(0, 5.2); ax.axis("off")

C = {"pop": "#dce9f5", "exp": "#e8f0dc", "mix": "#fdf0d5", "mech": "#f0e8f5",
     "out": "#f8d7da", "edge": "#6c7a89", "txt": "#1a1a1a", "accent": "#b2182b"}

def box(x, y, w, h, fc, title, lines, title_fs=10.5, fs=8.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.09",
                                fc=fc, ec=C["edge"], lw=1.2))
    ax.text(x + w/2, y + h - 0.34, title, ha="center", va="center",
            fontsize=title_fs, fontweight="bold", color=C["txt"])
    ax.text(x + w/2, y + (h - 0.55)/2, "\n".join(lines), ha="center", va="center",
            fontsize=fs, color=C["txt"], linespacing=1.55)

def arrow(x1, x2, y):
    ax.add_patch(FancyArrowPatch((x1, y), (x2, y), arrowstyle="-|>",
                                 mutation_scale=16, lw=1.6, color=C["edge"]))

# 顶部标题
ax.text(6.7, 4.95, "MEHHP, an oxidative DEHP metabolite, is the leading phthalate candidate for early insulin resistance",
        ha="center", fontsize=11.5, fontweight="bold", color=C["txt"])

yb, hb = 0.75, 3.55
box(0.25, yb, 2.6, hb, C["pop"], "POPULATION",
    ["NHANES 2011–2018", "2,254 non-diabetic adults", "fasting glucose & insulin",
     "log-HOMA-IR outcome", "survey-weighted"])
box(3.35, yb, 2.6, hb, C["exp"], "EXPOSURES",
    ["27 EDCs, 3 classes:", "7 PFAS · 7 phenols/", "parabens · 13 phthalate",
     "metabolites", "", "FDR-controlled", "single-exposure screen"])
box(6.45, yb, 3.0, hb, C["mix"], "MIXTURE ANALYSIS",
    ["Quantile g-computation:", "all-phthalate ψ≈0", "(directional cancellation)",
     "DEHP subset: MEHHP =", "90% of positive weight", "",
     "effect concentrated in", "non-obese adults", "P for interaction = 0.007"])
box(9.95, yb, 3.2, hb, C["mech"], "MECHANISM",
    ["929 experimental BioAssays", "(Tox21/ToxCast)", "→ 70 core targets:",
     "nuclear receptors", "(ESR1/AR/PPARG/ESR2)", "",
     "liver organoids (GSE293605):", "29/55 core targets DE", "(OR=3.70, p=2×10⁻⁶);",
     "INSR↑ IRS1↓ IRS2↓"])
for x1, x2 in [(2.85, 3.35), (5.95, 6.45), (9.45, 9.95)]:
    arrow(x1, x2, yb + hb/2)

# 底部结论条
ax.add_patch(FancyBboxPatch((0.25, 0.06), 12.9, 0.5, boxstyle="round,pad=0.06",
                            fc=C["out"], ec=C["accent"], lw=1.4))
ax.text(6.7, 0.31, "Within-class directional heterogeneity may explain null findings of total-phthalate mixture indices — a transferable four-tier prioritization framework",
        ha="center", va="center", fontsize=9.2, fontweight="bold", color=C["accent"])

fig.savefig("nhanes_matrix_out/figs/Graphical_Abstract.png", dpi=300, bbox_inches="tight")
print("saved nhanes_matrix_out/figs/Graphical_Abstract.png")
