# -*- coding: utf-8 -*-
"""
GSE293605 MEHP vs DMSO（人肝类器官）核心靶点验证
输入：geo_cache/GSE293605_MEHPvsDMSO_deg.xls.gz（GEO 官方处理好的 DEG 表）
输出：network_tox/GSE293605_MEHP_core_target_validation.csv
      network_tox/GSE293605_MEHP_validation_summary.md
"""
import os, gzip
import pandas as pd

NT = os.path.join("nhanes_matrix_out", "network_tox")
DEG_FP = os.path.join("geo_cache", "GSE293605_MEHPvsDMSO_deg.xls.gz")

# 完整性检查
with gzip.open(DEG_FP, "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
print("columns:", header)
deg = pd.read_csv(DEG_FP, sep="\t", compression="gzip")
print("DEG rows:", len(deg))

core = pd.read_csv(os.path.join(NT, "DEHP_core_targets_for_fig5.csv"),
                   index_col=0)
core_genes = set(core.index)

seed = pd.read_csv(os.path.join(NT, "DEHP_seed_targets_starter.csv"))
seed_genes = set(seed[seed.columns[0]].astype(str).str.upper())

deg["gene_upper"] = deg["gene_name"].astype(str).str.upper()
in_core = deg[deg["gene_upper"].isin(core_genes)].copy()
in_seed = deg[deg["gene_upper"].isin(seed_genes)].copy()

for d in (in_core, in_seed):
    d["direction"] = d["log2FoldChange"].apply(lambda x: "up" if x > 0 else "down")

in_core = in_core.sort_values("padj")
in_core["set"] = "core75"
in_seed = in_seed.assign(set="seed").sort_values("padj")
out = pd.concat([in_core, in_seed])
out.to_csv(os.path.join(NT, "GSE293605_MEHP_core_target_validation.csv"),
           index=False)

sig = in_core[in_core["padj"] < 0.05]
n_up = int((sig["direction"] == "up").sum())
n_dn = int((sig["direction"] == "down").sum())

with open(os.path.join(NT, "GSE293605_MEHP_validation_summary.md"), "w",
          encoding="utf-8") as f:
    f.write("# GSE293605 MEHP 暴露核心靶点验证摘要\n\n生成日期：2026-11-29\n\n")
    f.write("数据：人肝类器官，MEHP vs DMSO（n=3 vs 3），GEO 官方 DEG 表"
            "（DESeq2 log2FC/padj）。\n\n")
    f.write(f"- 全表基因数：{len(deg)}\n")
    f.write(f"- 核心靶点（75）在表中检出：{len(in_core)}\n")
    f.write(f"- 其中 padj<0.05：**{len(sig)}**（上调 {n_up} / 下调 {n_dn}）\n")
    f.write(f"- seed 靶点检出：{len(in_seed)}，"
            f"显著 {int((in_seed['padj'] < 0.05).sum())}\n\n")
    f.write("## 显著核心靶点（padj<0.05，按 padj 排序）\n\n")
    f.write("| 基因 | log2FC | padj | 方向 | Tox21 支持度 |\n|---|---|---|---|---|\n")
    for _, r in sig.iterrows():
        g = r["gene_upper"]
        sup = int(core.loc[g, "total_support"]) if g in core.index else ""
        f.write(f"| {g} | {r['log2FoldChange']:.2f} | {r['padj']:.2e} | "
                f"{r['direction']} | {sup} |\n")
print("core hit:", len(in_core), "| sig:", len(sig),
      f"(up {n_up}/down {n_dn})")
print(sig[["gene_upper", "log2FoldChange", "padj"]].head(20).to_string(index=False))
