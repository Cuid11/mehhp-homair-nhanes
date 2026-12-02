# -*- coding: utf-8 -*-
"""Fig 6 (conceptual): why within-class directional heterogeneity nullifies
pooled phthalate mixture indices — three-lane schematic driven by real estimates.
输出: nhanes_matrix_out/figs/Fig6_directional_cancellation_concept.png"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

C_POS = "#b2182b"; C_NEG = "#31547a"; C_BOX = "#f7f7f7"; C_EDGE = "#6c7a89"

fig, ax = plt.subplots(figsize=(11.8, 7.3))
ax.set_xlim(0, 11.8); ax.set_ylim(0, 7.3); ax.axis("off")

YOFF = 1.7  # raise the original three lanes to make room for lane 4

def lane(y, h, title, fc=C_BOX):
    ax.add_patch(FancyBboxPatch((0.25, y), 11.3, h, boxstyle="round,pad=0.06",
                                fc=fc, ec=C_EDGE, lw=1.0))
    ax.text(0.55, y + h - 0.30, title, fontsize=10, fontweight="bold", va="center")

def bar(x, y0, val, vmax, color, label, sub=""):
    h = 0.62 * abs(val) / vmax
    yb = y0 if val >= 0 else y0 - h
    ax.add_patch(plt.Rectangle((x, yb), 0.52, h, fc=color, ec="none", alpha=0.88))
    ax.text(x + 0.26, y0 + (h + 0.10 if val >= 0 else -(h + 0.24)), label,
            ha="center", fontsize=7.6, fontweight="bold", color=color)
    if sub:
        ax.text(x + 0.26, y0 - (0.30 if val >= 0 else -0.02) - (h if val >= 0 else h),
                "", fontsize=6)

# ---------- Lane 1: single-exposure screen ----------
lane(3.85 + YOFF, 1.55, "1  Single-exposure signals (survey-weighted β, real estimates)")
y0 = 4.12 + YOFF
ax.axhline(y0, xmin=0.045, xmax=0.96, color="#999999", lw=0.8)
sigs = [("MEHHP", 0.055, C_POS, "q=0.012"), ("MEOHP", 0.041, C_POS, "q=0.064"),
        ("MECPP", 0.039, C_POS, "q=0.064"), ("MCNP", -0.042, C_NEG, ""),
        ("MEP", -0.031, C_NEG, "q=0.023")]
vmax = 0.075
for i, (lab, v, c, q) in enumerate(sigs):
    x = 1.0 + i * 1.15
    bar(x, y0, v, vmax, c, lab)
    if q:
        ax.text(x + 0.26, y0 + 0.62 * abs(v) / vmax + 0.30, q, ha="center", fontsize=6.8, color=c)
ax.text(8.1, y0 + 0.30, "opposite directions\nwithin one chemical class", fontsize=8.2,
        style="italic", color="#333333", va="center")

# ---------- Lane 2: pooled index ----------
lane(1.95 + YOFF, 1.55, "2  Pooled index (all 13 phthalate-family metabolites)")
# see-saw balance
cx, cy = 3.4, 2.62 + YOFF
ax.plot([cx - 1.5, cx + 1.5], [cy, cy], lw=5, color="#8c564b", solid_capstyle="round")
ax.plot([cx, cx], [cy - 0.28, cy], lw=3, color="#8c564b")
ax.text(cx - 1.5, cy + 0.16, "+ weights", ha="center", fontsize=8, color=C_POS, fontweight="bold")
ax.text(cx + 1.5, cy + 0.16, "− weights", ha="center", fontsize=8, color=C_NEG, fontweight="bold")
ax.text(cx, cy - 0.52, "cancellation", ha="center", fontsize=8, style="italic", color="#555555")
ax.add_patch(FancyArrowPatch((5.6, cy), (7.1, cy), arrowstyle="-|>", mutation_scale=14, lw=1.5, color=C_EDGE))
ax.text(8.9, cy + 0.12, "ψ = −0.049 (−0.129, +0.031)", fontsize=10.5, fontweight="bold", color="#333333")
ax.text(8.9, cy - 0.30, "null-to-inverse: signal lost", fontsize=9, color=C_NEG, style="italic")

# ---------- Lane 3: family-resolved ----------
lane(0.15 + YOFF, 1.55, "3  Family-resolved index (DEHP metabolites only)")
ax.add_patch(FancyArrowPatch((3.0, 0.90 + YOFF), (4.6, 0.90 + YOFF), arrowstyle="-|>", mutation_scale=14, lw=1.5, color=C_EDGE))
ax.text(1.1, 0.90 + YOFF, "same data,\nresolved by family", fontsize=8.5, ha="center", va="center", color="#333333")
ax.text(6.2, 1.05 + YOFF, "ψ = +0.019 (−0.012, +0.049)", fontsize=10.5, fontweight="bold", color=C_POS)
ax.text(6.2, 0.72 + YOFF, "directionally positive; MEHHP carries 90% of the positive weight", fontsize=9, color="#333333")
ax.text(6.2, 0.42 + YOFF, "Δψ vs pooled = +0.067 (two-sided p=0.056): suggestive, MEHHP prioritized", fontsize=8.5, style="italic", color="#555555")

# ---------- Lane 4: independent triangulation ----------
lane(0.15, 1.35, "4  Independent triangulation (machine learning, nested cross-validation)")
ax.text(1.1, 0.72, "same metabolite,\nthird method", fontsize=8.5, ha="center", va="center", color="#333333")
ax.add_patch(FancyArrowPatch((3.0, 0.72), (4.6, 0.72), arrowstyle="-|>", mutation_scale=14, lw=1.5, color=C_EDGE))
ax.text(6.2, 0.90, "TreeSHAP: MEHHP ranked 1st within the DEHP family", fontsize=10.5, fontweight="bold", color=C_POS)
ax.text(6.2, 0.58, "yet ΔAUC = −0.005 (excludes ≥0.01): no individual-level prediction gain", fontsize=9, color="#333333")
ax.text(6.2, 0.30, "obesity interaction reproduced (+32% attribution in non-obese)", fontsize=8.5, style="italic", color="#555555")

fig.suptitle("Index construction determines whether a within-class signal is detectable",
             fontsize=12, fontweight="bold", y=0.985)
fig.savefig("nhanes_matrix_out/figs/Fig6_directional_cancellation_concept.png", dpi=300, bbox_inches="tight")
print("saved Fig6")
