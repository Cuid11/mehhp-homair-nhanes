# -*- coding: utf-8 -*-
"""Fig 5(A) 化合物-靶点网络 + Fig 5(B) 通路富集条形图（数据已就位，不依赖 GEO）。"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NT = os.path.join("nhanes_matrix_out", "network_tox")
OUT = os.path.join("nhanes_matrix_out", "figs")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans",
                     "axes.spines.top": False, "axes.spines.right": False})

# ---------------- Fig 5A: 化合物-靶点双层网络 ----------------
spec = pd.read_csv(os.path.join(NT, "DEHP_full_target_spectrum.csv"))
core = pd.read_csv(os.path.join(NT, "sensitivity", "core_targets_cleaned.csv"), index_col=0)

NR = {"ESR1","ESR2","AR","PGR","PPARG","PPARA","PPARD","NR1I2","NR1I3","NR1H2",
      "NR1H3","NR1H4","NR3C1","THRA","THRB","RXRA","RXRB","RARA","VDR","ESRRA"}
COMPOUNDS = ["DEHP", "MEHP", "MEHHP", "MECPP"]
CMAP = {"DEHP": "#7b3294", "MEHP": "#c2a5cf", "MEHHP": "#d73027", "MECPP": "#fc8d59"}

top_genes = core.sort_values("total_support", ascending=False).head(24).index.tolist()
sub = spec[spec["gene_symbol"].isin(top_genes) & spec["compound"].isin(COMPOUNDS)]

fig, ax = plt.subplots(figsize=(9.2, 7.2))
# 布局：化合物在中间一列，靶点分左右两列
half = len(top_genes) // 2
cy = np.linspace(0.5, half - 1.5, 4)
comp_pos = {c: (0.5, y) for c, y in zip(COMPOUNDS, cy)}
tgt_pos = {}
for i, g in enumerate(top_genes[:half]):
    tgt_pos[g] = (0.08, len(top_genes[:half]) - 1 - i)
for i, g in enumerate(top_genes[half:]):
    tgt_pos[g] = (0.92, len(top_genes[half:]) - 1 - i)

for _, r in sub.iterrows():
    g, c = r["gene_symbol"], r["compound"]
    if g not in tgt_pos:
        continue
    x0, y0 = comp_pos[c]
    x1, y1 = tgt_pos[g]
    w = max(0.4, r["n_active_aids"] / 8)
    ax.plot([x0, x1], [y0, y1], color=CMAP[c], alpha=0.35, lw=w, zorder=1)

for c, (x, y) in comp_pos.items():
    ax.scatter(x, y, s=900, color=CMAP[c], edgecolor="black", zorder=3)
    txt_color = "black" if c in ("MEHP", "MECPP") else "white"
    ax.text(x, y, c, ha="center", va="center", fontsize=9,
            fontweight="bold", color=txt_color, zorder=4)
for g, (x, y) in tgt_pos.items():
    is_nr = g in NR
    ax.scatter(x, y, s=260,
               color="#b2182b" if is_nr else "#2166ac" if False else ("#b2182b" if is_nr else "#67a9cf"),
               edgecolor="black", lw=0.6, zorder=3)
    ax.text(x + (-0.035 if x > 0.5 else 0.035), y, g,
            ha="right" if x > 0.5 else "left", va="center",
            fontsize=8, fontweight="bold" if is_nr else "normal", zorder=4)

ax.set_xlim(-0.25, 1.25); ax.set_ylim(-1.2, half + 0.2)
ax.axis("off")
ax.set_title("Compound–target network (edge width ∝ active BioAssays; red = nuclear receptors)",
             fontsize=11, loc="center", pad=8)
fig.savefig(os.path.join(OUT, "Fig5A_compound_target_network.png"),
            dpi=300, bbox_inches="tight")
plt.close(fig)
print("Fig5A saved")

# ---------------- Fig 5B: 通路富集条形图（背景校正版，2026-11-30） ----------------
enr = pd.read_csv(os.path.join(NT, "sensitivity", "enrichment_core70_bg278.csv"))
enr = enr[enr["qvalue_BH"] < 0.05].copy()
top = (enr.sort_values("qvalue_BH").groupby("library").head(3)
       .drop_duplicates("term").head(12))
top["neglog"] = -np.log10(top["qvalue_BH"])
top = top.sort_values("neglog")
lib_colors = {"KEGG_2021_Human": "#2166ac", "WikiPathways_2024_Human": "#b2182b",
              "MSigDB_Hallmark_2020": "#7b3294"}
lib_short = {"KEGG_2021_Human": "KEGG", "WikiPathways_2024_Human": "WikiPathways",
             "MSigDB_Hallmark_2020": "Hallmark"}

fig, ax = plt.subplots(figsize=(9.5, 5.8))
import textwrap
labels = [textwrap.fill(t, 42) for t in top["term"]]
ax.barh(range(len(top)), top["neglog"],
        color=[lib_colors.get(l, "#888") for l in top["library"]],
        edgecolor="black", lw=0.4)
ax.set_yticks(range(len(top)))
ax.set_yticklabels(labels, fontsize=8)
for i, (_, r) in enumerate(top.iterrows()):
    ax.text(r["neglog"] + 0.3, i, f"n={int(r["overlap"])}", va="center", fontsize=7.5)
ax.set_xlim(0, top["neglog"].max() + 1.2)
ax.set_xlabel("-log10(adjusted P)")
handles = [plt.Rectangle((0, 0), 1, 1, color=v) for v in lib_colors.values()]
ax.legend(handles, [lib_short[k] for k in lib_colors], frameon=False,
          loc="lower right", fontsize=8)
ax.set_title("Pathway enrichment of 70 core targets (background-corrected hypergeometric)",
             fontsize=10, loc="left")
fig.savefig(os.path.join(OUT, "Fig5B_enrichment_barplot.png"),
            dpi=300, bbox_inches="tight")
plt.close(fig)
print("Fig5B saved, terms plotted:", len(top))
