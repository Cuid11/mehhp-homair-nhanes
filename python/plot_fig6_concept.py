# -*- coding: utf-8 -*-
"""Fig 5 (conceptual, 原 Fig6): why within-class directional heterogeneity nullifies
pooled phthalate mixture indices — four-lane schematic driven by real estimates.
重排版：所有文字保证落在框内（渲染后自动校验文本边界）。
输出: nhanes_matrix_out/figs/Fig6_directional_cancellation_concept.png"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

C_POS = "#b2182b"; C_NEG = "#31547a"; C_BOX = "#f7f7f7"; C_EDGE = "#6c7a89"

FW, FH = 12.6, 8.8
fig, ax = plt.subplots(figsize=(FW, FH))
ax.set_xlim(0, FW); ax.set_ylim(0, FH); ax.axis("off")

BOX_L, BOX_R = 0.25, FW - 0.25          # 框内有效右边界再留 0.35 余量
TEXT_R = BOX_R - 0.45

def lane(y, h, title):
    ax.add_patch(FancyBboxPatch((BOX_L, y), BOX_R - BOX_L, h,
                                boxstyle="round,pad=0.06", fc=C_BOX, ec=C_EDGE, lw=1.0))
    ax.text(BOX_L + 0.3, y + h - 0.32, title, fontsize=10, fontweight="bold", va="center")

def bar(x, y0, val, vmax, color, label, alpha=0.88):
    h = 0.52 * abs(val) / vmax
    yb = y0 if val >= 0 else y0 - h
    ax.add_patch(plt.Rectangle((x, yb), 0.52, h, fc=color, ec="none", alpha=alpha))
    ax.text(x + 0.26, y0 + (h + 0.10 if val >= 0 else -(h + 0.16)), label,
            ha="center", fontsize=7.6, fontweight="bold", color=color)

# ---------- Lane 1: single-exposure screen ----------
lane(6.75, 1.75, "1  Single-exposure signals (survey-weighted β, real estimates)")
y0 = 7.28
ax.axhline(y0, xmin=0.045, xmax=0.60, color="#999999", lw=0.8)
# last column flags significance: non-significant bars are faded and labeled n.s.
sigs = [("MEHHP", 0.055, C_POS, "q=0.012", True), ("MEOHP", 0.041, C_POS, "q=0.064", True),
        ("MECPP", 0.039, C_POS, "q=0.064", True), ("MCNP", -0.042, C_NEG, "q=0.106 (n.s.)", False),
        ("MEP", -0.031, C_NEG, "q=0.023", True)]
vmax = 0.075
for i, (lab, v, c, q, sigf) in enumerate(sigs):
    x = 1.0 + i * 1.15
    bar(x, y0, v, vmax, c, lab, alpha=0.88 if sigf else 0.40)
    if v >= 0:
        ax.text(x + 0.26, y0 + 0.52 * abs(v) / vmax + 0.24, q,
                ha="center", fontsize=6.8, color=c)
    else:
        # negative bars: label just above the axis, centred on the bar
        ax.text(x + 0.26, y0 + 0.14, q, ha="center", fontsize=6.8,
                color=c if sigf else "#8a8a8a")
ax.text(7.6, y0 + 0.32, "opposite directions\nwithin one chemical class",
        fontsize=8.5, style="italic", color="#333333", va="center", ha="left")

# ---------- Lane 2: pooled index ----------
lane(4.70, 1.75, "2  Pooled index (all 13 phthalate-family metabolites)")
cx, cy = 3.2, 5.42
ax.plot([cx - 1.5, cx + 1.5], [cy, cy], lw=5, color="#8c564b", solid_capstyle="round")
ax.plot([cx, cx], [cy - 0.28, cy], lw=3, color="#8c564b")
ax.text(cx - 1.5, cy + 0.16, "+ weights", ha="center", fontsize=8, color=C_POS, fontweight="bold")
ax.text(cx + 1.5, cy + 0.16, "− weights", ha="center", fontsize=8, color=C_NEG, fontweight="bold")
ax.text(cx, cy - 0.55, "cancellation", ha="center", fontsize=8, style="italic", color="#555555")
ax.add_patch(FancyArrowPatch((5.3, cy), (6.7, cy), arrowstyle="-|>",
                             mutation_scale=14, lw=1.5, color=C_EDGE))
ax.text(7.2, cy + 0.18, "ψ = −0.049 (−0.129, +0.031)",
        fontsize=10, fontweight="bold", color="#333333", va="center")
ax.text(7.2, cy - 0.22, "null-to-inverse: signal lost",
        fontsize=8.5, color=C_NEG, style="italic", va="center")

# ---------- Lane 3: family-resolved ----------
lane(2.65, 1.75, "3  Family-resolved index (DEHP metabolites only)")
ax.text(1.35, 3.45, "same data,\nresolved by family", fontsize=8.5,
        ha="center", va="center", color="#333333")
ax.add_patch(FancyArrowPatch((2.7, 3.45), (4.2, 3.45), arrowstyle="-|>",
                             mutation_scale=14, lw=1.5, color=C_EDGE))
ax.text(4.8, 3.68, "ψ = +0.019 (−0.012, +0.049)",
        fontsize=10, fontweight="bold", color=C_POS, va="center")
ax.text(4.8, 3.26, "directionally positive; MEHHP carries\n90% of the positive weight",
        fontsize=8.5, color="#333333", va="center", linespacing=1.25)
ax.text(4.8, 2.86, "Δψ vs pooled = +0.067 (two-sided p=0.056):\nsuggestive, MEHHP prioritized",
        fontsize=8, style="italic", color="#555555", va="center", linespacing=1.25)

# ---------- Lane 4: independent triangulation ----------
lane(0.55, 1.80, "4  Independent triangulation (machine learning, nested cross-validation)")
ax.text(1.35, 1.40, "independent method\nfamilies (TreeSHAP + BKMR)", fontsize=8.5,
        ha="center", va="center", color="#333333")
ax.add_patch(FancyArrowPatch((2.7, 1.40), (4.2, 1.40), arrowstyle="-|>",
                             mutation_scale=14, lw=1.5, color=C_EDGE))
ax.text(4.8, 1.62, "TreeSHAP: MEHHP ranked 1st\nwithin the DEHP family",
        fontsize=10, fontweight="bold", color=C_POS, va="center", linespacing=1.25)
ax.text(4.8, 1.16, "yet ΔAUC = −0.005 (excludes ≥0.01):\nno individual-level prediction gain",
        fontsize=8.5, color="#333333", va="center", linespacing=1.25)
ax.text(4.8, 0.78, "obesity interaction reproduced\n(+32% attribution in non-obese)",
        fontsize=8, style="italic", color="#555555", va="center", linespacing=1.25)

fig.suptitle("Index construction determines whether a within-class signal is detectable",
             fontsize=12, fontweight="bold", y=0.985)

# ---------- 出图前校验：所有文本必须落在框内且互不重叠 ----------
fig.canvas.draw()
ren = fig.canvas.get_renderer()
inv = ax.transData.inverted()
boxes = []
overflow = []
for t in ax.texts:
    bb = t.get_window_extent(renderer=ren)
    (x0, y0_), (x1, y1_) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
    boxes.append((t.get_text()[:30], x0, y0_, x1, y1_))
    if x1 > BOX_R + 0.02 or x0 < BOX_L - 0.35:
        overflow.append(("OUT-OF-BOX", t.get_text()[:40], round(x0, 2), round(x1, 2)))
for i in range(len(boxes)):
    for j in range(i + 1, len(boxes)):
        a, b = boxes[i], boxes[j]
        if a[1] < b[3] - 0.03 and b[1] < a[3] - 0.03 and a[2] < b[4] - 0.03 and b[2] < a[4] - 0.03:
            overflow.append(("OVERLAP", a[0], "<->", b[0]))
if overflow:
    print("!! 问题:", overflow)
else:
    print("OK: 所有文本均在框内且互不重叠")

fig.savefig("nhanes_matrix_out/figs/Fig6_directional_cancellation_concept.png",
            dpi=300, bbox_inches="tight")
print("saved Fig6 (as Figure_5 source)")
