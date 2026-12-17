# -*- coding: utf-8 -*-
"""Fig 5D: GSE293605 MEHP vs DMSO 人肝类器官 — 核心靶点差异表达条形图。
输入: nhanes_matrix_out/network_tox/GSE293605_MEHP_core_target_validation.csv
输出: nhanes_matrix_out/figs/Fig5D_GEO_validation.png"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

v = pd.read_csv("nhanes_matrix_out/network_tox/GSE293605_MEHP_core_target_validation.csv")
# 核心集合计数（去重前，按 core75 行统计，与正文 29/55 口径一致）
core = v[v["set"] == "core75"].drop_duplicates("gene_upper")
core_m = core[core["padj"].notna()]
n_core_match, n_core_sig = len(core_m), (core_m["padj"] < 0.05).sum()
# 同一基因可能同时属 core75 与 seed：按基因去重，保留 seed 标记优先（文献 seed 更重要）
v["is_seed"] = v["set"] == "seed"
v = v.sort_values(["is_seed"], ascending=False).drop_duplicates("gene_upper")

sig = v[v["padj"] < 0.05].copy()
ns_sig, n_match = len(sig), len(v)
print(f"core75 matched: {n_core_match}, core75 significant: {n_core_sig}")
print(f"unique genes matched (core+seed): {n_match}, significant: {ns_sig}")

# 胰岛素信号轴标注
insulin_axis = {"INSR", "IRS1", "IRS2", "PIK3CA", "PRKCA", "AKT2"}

sig = sig.sort_values("log2FoldChange")
fig, ax = plt.subplots(figsize=(7.2, 8.0))
colors = ["#b2182b" if s else "#31547a" for s in sig["is_seed"]]
y = np.arange(len(sig))
ax.barh(y, sig["log2FoldChange"], color=colors, alpha=0.85, height=0.72)
labels = [f"*{g}" if g in insulin_axis else g for g in sig["gene_upper"]]
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7.5)
for yi, (fc, p) in enumerate(zip(sig["log2FoldChange"], sig["padj"])):
    xt = fc + 0.12 if fc >= 0 else fc - 0.12
    ax.text(xt, yi, f"{fc:+.2f}", va="center",
            ha="left" if fc >= 0 else "right", fontsize=6.5, color="#444444")
ax.axvline(0, color="black", lw=0.8)
ax.set_xlim(sig["log2FoldChange"].min() - 1.2, sig["log2FoldChange"].max() + 0.9)
ax.set_xlabel("log2 fold-change (MEHP vs DMSO, human liver organoids)", fontsize=9)
ax.set_title(f"Organoid validation (GSE293605): "
             f"{n_core_sig}/{n_core_match} core-set targets differentially expressed at padj<0.05\n"
             f"({ns_sig}/{n_match} incl. literature-seed set; red = seed; * = insulin signaling axis)",
             fontsize=9.5, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig("nhanes_matrix_out/figs/Fig5D_GEO_validation.png", dpi=300, bbox_inches="tight")
print("wrote nhanes_matrix_out/figs/Fig5D_GEO_validation.png")
