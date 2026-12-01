# -*- coding: utf-8 -*-
"""
DEHP 靶点谱通路富集（Enrichr API）
输入：network_tox/DEHP_full_target_spectrum.csv（若不存在则退回 seed 靶点表）
输出：network_tox/enrichment/Enrichr_<library>_<geneset>.csv
      network_tox/DEHP_enrichment_summary.md
用法：python run_enrichment.py
"""
import os, time, requests
import pandas as pd

NT = os.path.join("nhanes_matrix_out", "network_tox")
ENR = "https://maayanlab.cloud/Enrichr"
LIBRARIES = ["KEGG_2021_Human", "GO_Biological_Process_2023",
             "MSigDB_Hallmark_2020", "WikiPathways_2024_Human"]

spec_fp = os.path.join(NT, "DEHP_full_target_spectrum.csv")
seed_fp = os.path.join(NT, "DEHP_seed_targets_starter.csv")

if os.path.exists(spec_fp) and os.path.getsize(spec_fp) > 300:
    spec = pd.read_csv(spec_fp)
    genes_main = sorted(set(spec.loc[spec["n_active_aids"] >= 2,
                                     "gene_symbol"].dropna().str.upper()))
    genes_all = sorted(set(spec["gene_symbol"].dropna().str.upper()))
    gene_sets = {"spectrum_support2": genes_main, "spectrum_all": genes_all}
    print(f"靶点谱：support>=2 共 {len(genes_main)} 基因；全部 {len(genes_all)} 基因")
else:
    seed = pd.read_csv(seed_fp)
    seed_genes = sorted(set(seed[seed.columns[0]].astype(str).str.upper()))
    gene_sets = {"seed_core": [g for g in seed_genes if g not in
                               {"INS", "INSR", "IRS1", "IRS2", "PIK3CA", "AKT1",
                                "AKT2", "SLC2A4", "PPARG", "PPARA", "ADIPOQ",
                                "LEP", "IL6", "NFKB1"}]}
    print("靶点谱不可用，退回 seed 核心靶点：", gene_sets["seed_core"])

os.makedirs(os.path.join(NT, "enrichment"), exist_ok=True)
summary = []
for gs_name, genes in gene_sets.items():
    if len(genes) < 3:
        continue
    r = requests.post(f"{ENR}/addList",
                      files={"list": (None, "\n".join(genes)),
                             "description": (None, gs_name)}, timeout=60)
    if r.status_code != 200:
        print("addList FAIL", gs_name, r.status_code)
        continue
    uid = r.json()["userListId"]
    for lib in LIBRARIES:
        rr = requests.get(f"{ENR}/enrich",
                          params={"userListId": uid, "backgroundType": lib},
                          timeout=60)
        if rr.status_code != 200:
            print("enrich FAIL", lib, rr.status_code)
            continue
        rows = rr.json().get(lib, [])
        if not rows:
            continue
        df = pd.DataFrame(rows, columns=["rank", "term", "pvalue", "zscore",
                                         "combined_score", "overlapping_genes",
                                         "adjusted_pvalue", "old_p", "old_adj"])
        df["n_overlap"] = df["overlapping_genes"].apply(len)
        out = os.path.join(NT, "enrichment", f"Enrichr_{lib}_{gs_name}.csv")
        df.to_csv(out, index=False)
        top = df[df["adjusted_pvalue"] < 0.05].head(10)
        for _, t in top.iterrows():
            summary.append({"gene_set": gs_name, "library": lib,
                            "term": t["term"], "adj_p": t["adjusted_pvalue"],
                            "n_overlap": t["n_overlap"],
                            "genes": "/".join(t["overlapping_genes"])})
        time.sleep(1)
    time.sleep(1)

sm = pd.DataFrame(summary)
sm_fp = os.path.join(NT, "DEHP_enrichment_summary.csv")
sm.to_csv(sm_fp, index=False)
with open(os.path.join(NT, "DEHP_enrichment_summary.md"), "w",
          encoding="utf-8") as f:
    f.write("# DEHP 靶点通路富集摘要（Enrichr）\n\n生成日期：2026-11-29\n\n")
    for gs, g in sm.groupby("gene_set"):
        f.write(f"## 基因集 {gs}\n\n")
        for _, r in g.sort_values("adj_p").head(15).iterrows():
            f.write(f"- [{r['library']}] {r['term']}（adjP={r['adj_p']:.2e}，"
                    f"{r['n_overlap']} 基因：{r['genes']}）\n")
        f.write("\n")
print("done. enriched terms (adjP<0.05):", len(sm))
