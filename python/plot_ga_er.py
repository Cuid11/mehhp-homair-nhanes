# -*- coding: utf-8 -*-
"""Graphical Abstract for ER A-rebuild: 1328 x 531 px, three-panel + bottom bar."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

W, H = 13.28, 5.31  # inches @100dpi = 1328x531
fig = plt.figure(figsize=(W, H), dpi=100)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1328); ax.set_ylim(0, 531); ax.axis("off")

C_POOL = "#c0392b"; C_FAM = "#1f6f8b"; C_TRI = "#276221"; C_TXT = "#1a1a1a"; C_BAR = "#eef3f7"

def box(x, y, w, h, fc, ec, lw=1.4, r=12):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                fc=fc, ec=ec, lw=lw))

def arrow(x1, y1, x2, y2, color=C_TXT, lw=2.2, style="-|>"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style,
                                 mutation_scale=16, color=color, lw=lw))

def title(x, y, t, c):
    ax.text(x, y, t, fontsize=13.5, fontweight="bold", color=c, ha="center", va="center")

# panel boundaries
P1, P2, P3 = (20, 445), (462, 887), (905, 1308)
for (x0, x1), c in zip((P1, P2, P3), (C_POOL, C_FAM, C_TRI)):
    box(x0, 96, x1 - x0, 400, "white", c, lw=1.6)

# ---- Panel 1: POOLING KILLS ----
cx = (P1[0] + P1[1]) / 2
title(cx, 466, "POOLING KILLS", C_POOL)
# 13 metabolite dots
import math
for k in range(13):
    a = math.pi * (k / 12.0)
    x = cx - 150 + 300 * (k / 12.0)
    y = 415 + (18 if k % 2 else -6)
    col = C_FAM if k % 3 else C_POOL
    ax.add_patch(plt.Circle((x, y), 7, fc=col, ec="none"))
box(cx - 90, 280, 180, 74, "#fdecea", C_POOL)
ax.text(cx, 317, "all-13 pooled index", fontsize=10.5, ha="center", va="center", color=C_TXT)
for xx in (cx - 100, cx + 100):
    arrow(xx, 400, cx + (8 if xx < cx else -8), 356, C_POOL, 1.6)
# opposing arrows cancel
arrow(cx - 78, 262, cx + 78, 262, C_FAM, 2.4)
arrow(cx + 78, 240, cx - 78, 240, C_POOL, 2.4)
ax.text(cx, 196, "\u03c8 = \u22120.049 (n.s., unweighted)", fontsize=15, fontweight="bold",
        ha="center", color=C_POOL)
ax.text(cx, 160, "opposite directions cancel", fontsize=10, ha="center", color="#555")

# ---- Panel 2: FAMILY RESOLVES ----
cx = (P2[0] + P2[1]) / 2
title(cx, 466, "FAMILY RESOLVES", C_FAM)
# three family boxes
fam = [("DEHP", C_FAM, "#e8f4f8", 150), ("DiNP/\nother", "#999", "#f2f2f2", 110), ("DEP/\nDBP", "#999", "#f2f2f2", 110)]
xw = 118
xs = cx - 1.5 * xw - 20
for i, (nm, ec, fc, hh) in enumerate(fam):
    x = xs + i * (xw + 20)
    box(x, 300, xw, 108, fc, ec, lw=2.0 if i == 0 else 1.2)
    ty = 392 if i == 0 else 354  # 灰框无 ψ 行，文字垂直居中
    ax.text(x + xw / 2, ty, nm, fontsize=10.5, ha="center", va="center",
            color=C_FAM if i == 0 else "#666", fontweight="bold" if i == 0 else "normal")
ax.text(xs + xw / 2, 340, "\u03c8 = +0.019", fontsize=10.5, ha="center", color=C_TXT)
# MEHHP weight bar
bx0, bw = cx - 150, 300
ax.add_patch(plt.Rectangle((bx0, 210), bw * 0.90, 30, fc=C_FAM, ec="none"))
ax.add_patch(plt.Rectangle((bx0 + bw * 0.90, 210), bw * 0.10, 30, fc="#bcd8e2", ec="none"))
ax.text(bx0 + bw * 0.45, 225, "MEHHP 90% of positive weight", fontsize=10, ha="center",
        va="center", color="white", fontweight="bold")
ax.text(cx, 160, "signal recovered within family", fontsize=10, ha="center", color="#555")

# ---- Panel 3: TRIANGULATION CONFIRMS ----
cx = (P3[0] + P3[1]) / 2
title(cx, 466, "TRIANGULATION CONFIRMS", C_TRI)
badges = ["design-based\nregression", "directional\nqgcomp", "out-of-fold\nTreeSHAP", "BKMR\nPIP"]
bw2, bh2 = 88, 56
gap = 16
bx = P3[0] + ((P3[1] - P3[0]) - (4 * bw2 + 3 * gap)) / 2  # 总宽 400 <= 栏宽 403，居中不出框
for i, b in enumerate(badges):
    x = bx + i * (bw2 + gap)
    box(x, 330, bw2, bh2, "#eef7ee", C_TRI, lw=1.3, r=8)
    ax.text(x + bw2 / 2, 358, b, fontsize=8.4, ha="center", va="center", color=C_TXT)
ax.text(cx, 296, "same within-family ranking", fontsize=10, ha="center", color="#555")
box(cx - 182, 220, 364, 52, "#eef7ee", C_TRI, lw=1.3)
ax.text(cx, 246, "2005\u20132010 replication: pooled \u03b2 = 0.060, I\u00b2 = 0%",
        fontsize=9.4, ha="center", va="center", color=C_TXT)
box(cx - 182, 152, 364, 52, "#eef7ee", C_TRI, lw=1.3)
ax.text(cx, 178, "MEHP-exposed human liver organoids:\n29/55 core targets DE (enrichment OR = 3.70)",
        fontsize=9.2, ha="center", va="center", color=C_TXT)

# big arrows between panels
arrow(P1[1] + 6, 296, P2[0] - 6, 296, "#444", 2.6)
arrow(P2[1] + 6, 296, P3[0] - 6, 296, "#444", 2.6)

# ---- bottom bar ----
box(20, 18, 1288, 58, C_BAR, "#b9c8d4", lw=1.0, r=10)
ax.text(664, 47, "2,254 non-diabetic US adults  \u00b7  most recent national biomonitoring record  \u00b7  survey-weighted MEHHP \u03b2=0.055 (FDR q=0.012)  \u00b7  obscured by pooled indices",
        fontsize=10.5, ha="center", va="center", color=C_TXT)

out = r"D:\投稿\网络毒理学\网络毒理学\_A重构_ER\Graphical_Abstract_new.png"
fig.savefig(out, dpi=100)
print("saved", out)
