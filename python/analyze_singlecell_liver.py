# -*- coding: utf-8 -*-
"""P3: liver cell-type enrichment of the 70 core targets (HPA single-cell RNA, tissue-level)."""
import zipfile
import pandas as pd
import numpy as np
from scipy import stats

Z = "nhanes_cache/hpa_sct.zip"
core = pd.read_csv("nhanes_matrix_out/network_tox/DEHP_core_targets_for_fig5.csv")
core_genes = set(core.gene_symbol)

z = zipfile.ZipFile(Z)
name = z.namelist()[0]
df = pd.read_csv(z.open(name), sep="\t")
print("cols:", df.columns.tolist())
print(df.head(3))

liver = df[df["Tissue"].str.lower() == "liver"].copy()
print("liver rows:", len(liver), "cell types:", liver["Cell type"].unique())

exp_col = [c for c in df.columns if "tpm" in c.lower() or "cpm" in c.lower() or c.lower() == "level"]
print("expression column candidates:", exp_col)
VAL = exp_col[0]

# background: all genes measured in liver single-cell data
bg = liver[["Gene name", "Cell type", VAL]].copy()
core_liver = bg[bg["Gene name"].isin(core_genes)].copy()
print("core genes found in liver sc data:", core_liver["Gene name"].nunique(), "/", len(core_genes))

# per cell type: median expression of core vs non-core; Mann-Whitney
res = []
for ct, g in bg.groupby("Cell type"):
    core_vals = g[g["Gene name"].isin(core_genes)][VAL].astype(float)
    rest_vals = g[~g["Gene name"].isin(core_genes)][VAL].astype(float)
    if len(core_vals) < 5:
        continue
    u, p = stats.mannwhitneyu(core_vals, rest_vals, alternative="greater")
    res.append({"cell_type": ct, "n_core_genes": len(core_vals),
                "median_core": core_vals.median(), "median_background": rest_vals.median(),
                "mean_core": core_vals.mean(), "mean_background": rest_vals.mean(),
                "MWU_p": p})
res = pd.DataFrame(res).sort_values("MWU_p")
from statsmodels.stats.multitest import multipletests
res["fdr"] = multipletests(res["MWU_p"], method="fdr_bh")[1]
res.to_csv("nhanes_matrix_out/sensitivity/liver_celltype_enrichment.csv", index=False)
print(res.to_string(index=False))

# per-gene expression matrix for supplement
mat = core_liver.pivot_table(index="Gene name", columns="Cell type", values=VAL, aggfunc="mean")
mat.to_csv("nhanes_matrix_out/sensitivity/liver_core_gene_celltype_matrix.csv")
print("\ncore gene x cell type matrix:", mat.shape)
print(mat.round(1).to_string())
