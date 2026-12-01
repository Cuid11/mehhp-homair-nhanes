# -*- coding: utf-8 -*-
"""P2: second independent transcriptome validation.
GSE160826 HepG2 +/- MEHP (3v3, FPKM) — sign concordance with GSE293605-validated
core-target directions and with the 70-gene core set."""
import gzip
import pandas as pd
import numpy as np
from scipy import stats

FPKM = "nhanes_cache/GSE160826_norm_counts_FPKM.tsv.gz"

# GEO rnaseq_counts FPKM format: first lines may be comments starting with '!'; header row: GeneID then samples
df = pd.read_csv(FPKM, sep="\t", comment="!", index_col=0)
print("shape:", df.shape)
print("cols:", df.columns.tolist()[:15])

CT = ["GSM4880084", "GSM4880085", "GSM4880086"]
MEHP = ["GSM4880087", "GSM4880088", "GSM4880089"]

# columns may be named differently (e.g. GSMxxx or sample titles); map
colmap = {}
for c in df.columns:
    for g in CT + MEHP:
        if g in str(c):
            colmap[c] = g
print("mapped:", colmap)
sub = df[list(colmap.keys())].rename(columns=colmap)

sub["mean_CT"] = sub[CT].mean(axis=1)
sub["mean_MEHP"] = sub[MEHP].mean(axis=1)
sub["log2FC"] = np.log2((sub["mean_MEHP"] + 0.1) / (sub["mean_CT"] + 0.1))
# Welch t-test on log2(FPKM+1)
l = np.log2(sub[CT + MEHP] + 1)
tstat, pval = stats.ttest_ind(l[MEHP].values, l[CT].values, axis=1, equal_var=False)
sub["pvalue"] = pval

# gene symbol column? GEO FPKM tsv index is GeneID (ENTREZ); check
print(sub.head(3))

# load entrez->symbol map via mygene (cached if exists)
import json, os, urllib.request, urllib.parse
MAP = "nhanes_cache/entrez_symbol_map.json"
need = [str(x) for x in sub.index.tolist()]
if os.path.exists(MAP):
    m = json.load(open(MAP))
else:
    m = {}
todo = [g for g in need if g not in m]
print("entrez to map:", len(todo))
for i in range(0, len(todo), 900):
    batch = todo[i:i+900]
    data = urllib.parse.urlencode({"q": ",".join(batch), "scopes": "entrezgene",
                                   "fields": "symbol", "species": "human"}).encode()
    req = urllib.request.Request("https://mygene.info/v3/query", data=data)
    res = json.load(urllib.request.urlopen(req, timeout=120))
    for hit in res:
        if not hit.get("notfound"):
            m[hit["query"]] = hit.get("symbol")
    print("mapped", len(m))
json.dump(m, open(MAP, "w"))
sub["symbol"] = [m.get(str(i)) for i in sub.index]

# ---- concordance with GSE293605-validated 29 DE genes ----
v = pd.read_csv("nhanes_matrix_out/network_tox/GSE293605_MEHP_core_target_validation.csv")
core75 = v[v["set"] == "core75"].copy()
de29 = core75[core75["padj"] < 0.05]
print("GSE293605 DE genes (padj<0.05):", len(de29))

j = de29.merge(sub.reset_index()[["symbol", "log2FC", "pvalue"]], left_on="gene_upper", right_on="symbol", how="inner")
print("matched in GSE160826:", len(j))
j["concordant"] = np.sign(j["log2FoldChange"]) == np.sign(j["log2FC"])
k, n = int(j["concordant"].sum()), len(j)
p_sign = stats.binomtest(k, n, 0.5, alternative="greater").pvalue
print(f"sign concordance (DE29): {k}/{n} = {k/n:.2%}, binomial p = {p_sign:.4g}")
print(j[["gene_upper", "log2FoldChange", "log2FC", "concordant"]].to_string(index=False))

# ---- all 70 core targets ----
core = pd.read_csv("nhanes_matrix_out/network_tox/DEHP_core_targets_for_fig5.csv")
core_genes = set(core.gene_symbol)
j2 = sub[sub["symbol"].isin(core_genes)]
print("\ncore genes detected in GSE160826:", j2["symbol"].nunique())
j2.to_csv("nhanes_matrix_out/network_tox/GSE160826_MEHP_core_targets.csv", index=False)

# concordance vs GSE293605 directions for ALL core75 (not just DE29)
j3 = core75.merge(sub.reset_index()[["symbol", "log2FC"]], left_on="gene_upper", right_on="symbol", how="inner")
j3["concordant"] = np.sign(j3["log2FoldChange"]) == np.sign(j3["log2FC"])
k3, n3 = int(j3["concordant"].sum()), len(j3)
p3 = stats.binomtest(k3, n3, 0.5, alternative="greater").pvalue
print(f"sign concordance (all core75 tested in GSE293605): {k3}/{n3} = {k3/n3:.2%}, p = {p3:.4g}")

# summary file
with open("nhanes_matrix_out/network_tox/GSE160826_validation_summary.md", "w") as f:
    f.write(f"""# GSE160826 second independent validation (HepG2 +/- MEHP, 3 vs 3, NCBI-computed FPKM)

- Dataset: GSE160826 (HepG2; MEHP 10 uM; human; n=3 per group; EHP 2022, PMID 35019730)
- Comparison: HepG2+MEHP (GSM4880087-089) vs HepG2+DMSO (GSM4880084-086)
- Sign concordance vs GSE293605-validated core-target DE genes (n={n}): {k}/{n} ({k/n:.1%}), binomial p = {p_sign:.4g}
- Sign concordance vs all GSE293605-tested core75 genes (n={n3}): {k3}/{n3} ({k3/n3:.1%}), binomial p = {p3:.4g}
""")
print("summary written")
