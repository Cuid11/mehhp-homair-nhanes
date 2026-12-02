# -*- coding: utf-8 -*-
"""Fig 1 (draft): participant selection flow + four-tier analytic framework."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({"font.family": "DejaVu Sans"})

fig = plt.figure(figsize=(11.5, 6.8))
axL = fig.add_axes([0.02, 0.03, 0.46, 0.90])
axR = fig.add_axes([0.52, 0.03, 0.46, 0.90])
for ax in (axL, axR):
    ax.set_xlim(0, 1); ax.set_ylim(-0.02, 1.04); ax.axis("off")

def box(ax, x, y, w, h, text, fc="#f2f5f9", ec="#31547a", fs=8.0, bold=False, tc="black"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012",
                                fc=fc, ec=ec, lw=1.0))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", color=tc, linespacing=1.35)

def arrow(ax, x, y0, y1, color="#31547a"):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>",
                                 mutation_scale=11, color=color, lw=1.2))

def side_note(ax, y, text):
    ax.add_patch(FancyBboxPatch((0.66, y - 0.032), 0.33, 0.064, boxstyle="round,pad=0.01",
                                fc="#fdf3f3", ec="#b2182b", lw=0.9))
    ax.text(0.825, y, text, ha="center", va="center", fontsize=7.2, color="#7a1f1f")
    ax.add_patch(FancyArrowPatch((0.55, y), (0.66, y), arrowstyle="-|>",
                                 mutation_scale=9, color="#b2182b", lw=1.0))

# ---------- Left: selection flow ----------
axL.text(0.02, 0.995, "A", fontsize=13, fontweight="bold", va="top")
xs, w = 0.06, 0.50
steps = [
    ("NHANES 2011–2018 participants\n(four 2-year cycles)\nn = 39,156", 0.885),
    ("Adults aged ≥20 years\nn = 22,617", 0.745),
    ("Fasting subsample with glucose & insulin\n(HOMA-IR computable)\nn = 11,709", 0.585),
    ("27-analyte exposure panel available\n(PFAS, phenols/parabens, phthalates)\nn = 8,819", 0.425),
    ("Complete covariates & survey weights\nnon-pregnant\nn = 2,844", 0.265),
    ("Analytic sample: non-diabetic adults\nn = 2,254", 0.095),
]
h = 0.105
for i, (t, y) in enumerate(steps):
    fc = "#dce9f5" if i < len(steps)-1 else "#cfe3cf"
    box(axL, xs, y, w, h, t, fc=fc, bold=(i == len(steps)-1))
    if i:
        arrow(axL, xs + w/2, steps[i-1][1], y + h)
side_note(axL, (0.265 + 0.425)/2 + 0.05, "Excluded:\npregnancy, missing covariates/\nweights (n = 5,975)")
side_note(axL, (0.095 + 0.265)/2 + 0.05, "Diabetes excluded (n = 590):\nself-report / insulin / OHA /\nFPG ≥126 mg/dL / HbA1c ≥6.5%")

# ---------- Right: four-tier framework ----------
axR.text(0.02, 0.995, "B", fontsize=13, fontweight="bold", va="top")
tiers = [
    ("Tier 1  Single-exposure screening", "27 EDCs → survey-weighted linear models\nBH-FDR within chemical class\n→ MEHHP positive (q=0.012); MECPP/MEOHP q=0.064", "#dce9f5"),
    ("Tier 2  Dose–response", "Restricted cubic splines (3 knots)\n→ MEHHP near-monotonic positive", "#dce9f5"),
    ("Tier 3  Mixture analysis", "Quantile g-computation (4 classes)\n→ all-phthalate ψ=−0.049 (null-to-inverse; cancellation)\n→ MEHHP carries 90% positive weight", "#dce9f5"),
    ("Tier 4  Mechanistic prioritization", "PubChem BioAssays (929 assays, 830 pairs)\n→ 70 core targets; NR / lipid / inflammatory pathways\n→ GSE293605 liver-organoid validation", "#f0e8f5"),
]
y = 0.845
for i, (t1, t2, fc) in enumerate(tiers):
    box(axR, 0.06, y, 0.60, 0.155, f"{t1}\n{t2}", fc=fc, fs=7.6)
    axR.text(0.06, y + 0.155 + 0.006, "", fontsize=6)
    if i:
        arrow(axR, 0.36, y + 0.155 + 0.026, y + 0.155)
    y -= 0.212
# side annotations: key outputs
outs = ["Fig. 2, Table 2", "Fig. 2", "Fig. 3", "Fig. 4"]
yy = 0.845
for o in outs:
    axR.text(0.70, yy + 0.075, o, fontsize=8, color="#7a1f1f", ha="left", va="center",
             fontweight="bold")
    axR.add_patch(FancyArrowPatch((0.665, yy + 0.075), (0.695, yy + 0.075),
                                  arrowstyle="-|>", mutation_scale=9, color="#b2182b", lw=1.0))
    yy -= 0.212

fig.suptitle("Study design and four-tier analytic framework", fontsize=11.5, fontweight="bold", y=0.975)
fig.savefig("nhanes_matrix_out/figs/Fig1_flowchart.png", dpi=300, bbox_inches="tight")
print("wrote nhanes_matrix_out/figs/Fig1_flowchart.png")
