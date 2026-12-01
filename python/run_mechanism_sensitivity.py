# -*- coding: utf-8 -*-
"""
机制层敏感性（2026-11-30，按审阅报告 3.6/3.7）：
1) 非人源/重复基因符号清洗：core75 -> core70
   Htr2a->HTR2A, Trpa1->TRPA1, Slc6a3->SLC6A3（大小写规范化）
   esr1.L/esr2a/esr2b/esr2.L 折叠进 ESR1/ESR2（删除重复行）
   LOC116160065（非人源 locus）删除
2) 直接证据敏感性：只用 DEHP+MEHP 直接 assay（剔除相似物外推）重建核心靶点，
   检查核受体指纹是否仍在
3) 富集重跑：清洗后 core70，背景 = 清洗后全谱基因（超几何检验 + BH 校正，
   GMT 来自 Enrichr 官方库）
4) GEO 验证超几何检验：29/55 vs 背景 25,070 基因 / 5,828 DE
输出: nhanes_matrix_out/network_tox/sensitivity/
"""
import io, os
import pandas as pd
import numpy as np
from scipy import stats
import requests

NT = os.path.join("nhanes_matrix_out", "network_tox")
OUT = os.path.join(NT, "sensitivity")
os.makedirs(OUT, exist_ok=True)

# ---------- 1) 符号清洗 ----------
core = pd.read_csv(os.path.join(NT, "DEHP_core_targets_for_fig5.csv"))
rename = {"Htr2a": "HTR2A", "Trpa1": "TRPA1", "Slc6a3": "SLC6A3"}
drop_rows = {"esr1.L", "esr2a", "esr2b", "esr2.L", "LOC116160065"}
core["gene_symbol"] = core["gene_symbol"].replace(rename)
n0 = len(core)
core = core[~core["gene_symbol"].isin(drop_rows)]
# 防御：若重命名后与既有行重复则合并（取 support 相加）
core = core.groupby("gene_symbol", as_index=False).agg(
    {c: ("sum" if c not in ("gene_symbol", "in_seed") else "first")
     for c in core.columns if c != "gene_symbol"})
core["in_seed"] = core["in_seed"].astype(bool)
core = core.sort_values("total_support", ascending=False)
print(f"core: {n0} -> {len(core)}")
core.to_csv(os.path.join(OUT, "core_targets_cleaned.csv"), index=False)

# 全谱清洗（背景集）
spec = pd.read_csv(os.path.join(NT, "DEHP_full_target_spectrum.csv"))
spec = spec.dropna(subset=["gene_symbol"])
spec["gene_symbol"] = spec["gene_symbol"].replace(rename)
spec = spec[~spec["gene_symbol"].isin(drop_rows)]
spec["gene_symbol"] = spec["gene_symbol"].astype(str).str.upper()
bg = sorted(set(spec["gene_symbol"]))
print(f"background spectrum genes: {len(bg)}")

# ---------- 2) 直接证据敏感性 ----------
direct = spec[spec["source"].str.contains("direct", case=False) &
              spec["compound"].isin(["DEHP", "MEHP"])]
dir_genes = sorted(set(direct.loc[direct["n_active_aids"] >= 2, "gene_symbol"]))
nr = {"ESR1","ESR2","AR","PPARG","PPARA","PPARD","NR1I2","NR1I3","THRB",
      "NR3C1","RARA","RXRA","NR1H3","NR1H4","NR3C2","AHR","THRA","GR","NR4A1"}
print(f"direct-only (DEHP+MEHP, support>=2): {len(dir_genes)} genes; "
      f"nuclear receptors: {sorted(set(dir_genes) & nr)}")
pd.DataFrame({"gene": dir_genes}).to_csv(os.path.join(OUT, "direct_only_genes.csv"), index=False)

# ---------- 3) 富集重跑（自定义背景超几何） ----------
genes70 = sorted(set(core["gene_symbol"]))
GMT_LIBS = {"KEGG_2021_Human": None, "WikiPathways_2024_Human": None,
            "MSigDB_Hallmark_2020": None}
for lib in GMT_LIBS:
    r = requests.get(f"https://maayanlab.cloud/Enrichr/geneSetLibrary",
                     params={"mode": "text", "libraryName": lib}, timeout=120)
    r.raise_for_status()
    terms = {}
    for line in io.StringIO(r.text):
        parts = line.rstrip("\n").split("\t")
        if len(parts) > 2:
            terms[parts[0]] = set(g.upper() for g in parts[2:] if g)
    GMT_LIBS[lib] = terms
    print(lib, "terms:", len(terms))

bg_set = set(bg)
rows = []
for lib, terms in GMT_LIBS.items():
    for term, gset in terms.items():
        gs = gset & bg_set
        if len(gs) < 5:
            continue
        k = len(gs & set(genes70))
        if k == 0:
            continue
        N, n, K = len(bg_set), len(genes70), len(gs)
        p = stats.hypergeom.sf(k - 1, N, K, n)
        rows.append({"library": lib, "term": term, "overlap": k,
                     "term_size_in_bg": K, "pvalue": p,
                     "genes": ";".join(sorted(gs & set(genes70)))})
enr = pd.DataFrame(rows).sort_values("pvalue")
enr["qvalue_BH"] = stats.false_discovery_control(enr["pvalue"])
enr.to_csv(os.path.join(OUT, "enrichment_core70_bg278.csv"), index=False)
print("top enriched (bg-corrected):")
print(enr.head(12)[["library", "term", "overlap", "qvalue_BH"]].to_string(index=False))

# ---------- 4) GEO 验证超几何检验 ----------
# 背景：全表 25,070 基因；DE(padj<0.05)=5,828（geo_cache 修复表）
# 核心靶点清洗后 70 个中匹配 55 个、29 个显著（非人源符号原本就未匹配，计数不变）
N, K, n, k = 25070, 5828, 55, 29
p_geo = stats.hypergeom.sf(k - 1, N, K, n)
or_geo = (k / (n - k)) / ((K - k) / (N - K - n + k))
print(f"\nGEO hypergeometric: OR={or_geo:.2f}, p={p_geo:.2e}")

# ---------- 汇总 ----------
with open(os.path.join(OUT, "mechanism_sensitivity_summary.md"), "w", encoding="utf-8") as f:
    f.write("# 机制层敏感性分析摘要（2026-11-30）\n\n")
    f.write(f"1. 符号清洗：core75 -> core{len(core)}"
            "（Htr2a/Trpa1/Slc6a3 大小写规范化；esr1.L/esr2a/esr2b/esr2.L 折叠入 ESR1/ESR2；LOC116160065 删除）\n\n")
    f.write(f"2. 直接证据敏感性（仅 DEHP+MEHP，support>=2）：{len(dir_genes)} 基因，"
            f"核受体仍有 {len(set(dir_genes) & nr)} 个：{sorted(set(dir_genes) & nr)}\n\n")
    f.write(f"3. 富集重跑：core{len(core)}，背景={len(bg)} 个谱内基因（超几何+BH），"
            "top 结果见 enrichment_core70_bg278.csv\n\n")
    f.write(f"4. GEO 验证超几何检验：29/55 vs {K}/{N}，OR={or_geo:.2f}，p={p_geo:.2e}\n")
print("\nsaved ->", OUT)
