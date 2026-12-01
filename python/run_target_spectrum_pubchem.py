# -*- coding: utf-8 -*-
"""
DEHP 代谢物靶点谱（PubChem BioAssay/Tox21 路线）
- MEHP/DEHP：直接活性 AID（aids_type=active）
- MEHHP/MECPP：fastsimilarity_2d(>=85) 扩展活性 AID
- 逐 AID 拉 /targets -> 基因符号，聚合成 化合物-靶点 表
输出：network_tox/DEHP_full_target_spectrum.csv
      network_tox/DEHP_target_spectrum_summary.md
"""
import os, time, requests
import pandas as pd

NT = os.path.join("nhanes_matrix_out", "network_tox")
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
S = requests.Session()

COMPOUNDS = {
    "MEHHP": (170295, "CCC(CCC(C)O)COC(=O)C1=CC=CC=C1C(=O)O", "similarity85"),
    "MECPP": (148386, "CCC(CCCC(=O)O)COC(=O)C1=CC=CC=C1C(=O)O", "similarity85"),
    "MEHP":  (20393,  "CCCCC(CC)COC(=O)C1=CC=CC=C1C(=O)O", "direct+similarity85"),
    "DEHP":  (8343,   "CCCCC(CC)COC(=O)C1=CC=CC=C1C(=O)OCC(CC)CCCC", "direct+similarity85"),
}


def get_json(url, params=None, tries=3):
    for i in range(tries):
        try:
            r = requests.get(url, params=params, timeout=60)
            if r.status_code == 200:
                return r.json()
            if r.status_code == 404:
                return None
            if r.status_code in (503, 429, 500):
                time.sleep(5 + 5 * i)
                continue
        except Exception as e:
            print("  retry", i + 1, type(e).__name__, str(e)[:60])
            time.sleep(3 + 3 * i)
    return None


def active_aids(cid, smiles, mode):
    aids, tags = set(), set()
    if "direct" in mode:
        js = get_json(f"{PUG}/compound/cid/{cid}/aids/JSON",
                      params={"aids_type": "active"})
        if js:
            for info in js.get("InformationList", {}).get("Information", []):
                aids.update(info.get("AID", []))
            tags.add("direct")
    if "similarity85" in mode:
        url = (f"{PUG}/compound/fastsimilarity_2d/smiles/"
               f"{requests.utils.quote(smiles, safe='')}/aids/JSON")
        js = get_json(url, params={"aids_type": "active", "Threshold": 85})
        if js:
            for info in js.get("InformationList", {}).get("Information", []):
                aids.update(info.get("AID", []))
            tags.add("similarity85")
    return sorted(aids), "+".join(tags) or "none"


def aid_targets(aid):
    js = get_json(f"{PUG}/assay/aid/{aid}/targets/genesymbol/JSON")
    out = []
    if not js:
        return out
    for info in js.get("InformationList", {}).get("Information", []):
        for gs in info.get("GeneSymbol", []) or []:
            if gs:
                out.append({"gene_symbol": gs, "target_name": None,
                            "accession": None, "taxname": ""})
    return out


# 1) 收集各化合物的活性 AID
comp_aids = {}
all_aids = set()
for abbr, (cid, smiles, mode) in COMPOUNDS.items():
    aids, tag = active_aids(cid, smiles, mode)
    comp_aids[abbr] = (aids, tag)
    all_aids.update(aids)
    print(f"{abbr}: {len(aids)} active AIDs ({tag})")
    time.sleep(0.5)
print("unique AIDs to resolve:", len(all_aids))

# 2) 逐 AID 解析靶点（并发 5 线程 + 磁盘缓存，可断点续跑）
import json
from concurrent.futures import ThreadPoolExecutor, as_completed

CACHE_FN = os.path.join(NT, "aid_target_cache.json")
aid_map = {}
if os.path.exists(CACHE_FN):
    aid_map = {int(k): v for k, v in json.load(open(CACHE_FN)).items()}
    print("loaded cache:", len(aid_map))

todo = [a for a in sorted(all_aids) if a not in aid_map]
print(f"resolving {len(todo)} AIDs ({len(aid_map)} cached)")
done = 0
with ThreadPoolExecutor(max_workers=5) as ex:
    futs = {ex.submit(aid_targets, a): a for a in todo}
    for fut in as_completed(futs):
        a = futs[fut]
        try:
            tg = fut.result()
        except Exception:
            tg = []
        human = [t for t in tg if (not t["taxname"]) or "human" in t["taxname"]]
        aid_map[a] = human or tg
        done += 1
        if done % 50 == 0:
            print(f"  resolved {done}/{len(todo)}")
            json.dump(aid_map, open(CACHE_FN, "w"))
json.dump(aid_map, open(CACHE_FN, "w"))

# 3) 聚合
rows = []
for abbr, (aids, tag) in comp_aids.items():
    per_gene = {}
    for aid in aids:
        for t in aid_map.get(aid, []):
            gs = (t["gene_symbol"] or "").strip()
            key = gs.upper() if gs else (t["target_name"] or "").strip()
            if not key:
                continue
            rec = per_gene.setdefault(key, {"gene_symbol": gs or None,
                                            "target_name": t["target_name"],
                                            "n_active_aids": 0, "aids": []})
            rec["n_active_aids"] += 1
            rec["aids"].append(aid)
    for key, rec in per_gene.items():
        rows.append({"compound": abbr, "cid": COMPOUNDS[abbr][0],
                     "source": f"PubChem_BioAssay_{tag}",
                     "gene_symbol": rec["gene_symbol"],
                     "target_name": rec["target_name"],
                     "n_active_aids": rec["n_active_aids"],
                     "example_aids": ";".join(map(str, rec["aids"][:5]))})

spec = pd.DataFrame(rows).sort_values(["compound", "n_active_aids"],
                                      ascending=[True, False])
spec.to_csv(os.path.join(NT, "DEHP_full_target_spectrum.csv"), index=False)

seed = pd.read_csv(os.path.join(NT, "DEHP_seed_targets_starter.csv"))
seed_col = seed.columns[0]
seed_genes = set(seed[seed_col].astype(str).str.upper())
pred_genes = set(spec["gene_symbol"].dropna().str.upper())
overlap = sorted(seed_genes & pred_genes)

with open(os.path.join(NT, "DEHP_target_spectrum_summary.md"), "w",
          encoding="utf-8") as f:
    f.write("# DEHP 代谢物靶点谱摘要\n\n生成日期：2026-11-29\n\n")
    f.write("来源：PubChem BioAssay 活性记录（Tox21/ToxCast 等），"
            "MEHP/DEHP 为直接活性 AID，MEHHP/MECPP 为 fastsimilarity_2d>=85 扩展活性 AID。\n\n")
    for abbr, g in spec.groupby("compound"):
        f.write(f"- **{abbr}**：活性 AID {comp_aids[abbr][0].__len__()} 个，"
                f"解析到靶点 {len(g)} 个\n")
    f.write(f"\n去重基因合计 {len(pred_genes)} 个；与 seed 靶点交集 {len(overlap)} 个："
            f"{', '.join(overlap) if overlap else '无'}\n")
print("done. rows:", len(spec), "| genes:", len(pred_genes), "| overlap:", overlap)
