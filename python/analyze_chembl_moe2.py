# -*- coding: utf-8 -*-
"""P4 v2: ChEMBL potency (standard_value) vs human exposure for core targets."""
import json, time, urllib.request, os
import pandas as pd
import numpy as np

CACHE = "nhanes_cache"
OUT = "nhanes_matrix_out/sensitivity"
os.makedirs(OUT, exist_ok=True)

core = pd.read_csv("nhanes_matrix_out/network_tox/DEHP_core_targets_for_fig5.csv")
core_genes = set(core.gene_symbol)

acts = []
for n in ["DEHP", "MEHP"]:
    d = json.load(open(f"{CACHE}/chembl_{n}_activities_full.json", encoding="utf-8"))
    for a in d["activities"]:
        a["_compound"] = n
        acts.append(a)
df = pd.DataFrame(acts)

pot = df[df["standard_type"].isin(["IC50", "Ki", "EC50", "AC50", "Kd", "Potency"])].copy()
pot = pot[pot["standard_value"].notna()].copy()
pot["val"] = pot["standard_value"].astype(float)

# convert to uM
MW = 278.34  # DEHP 390.56! MEHP 278.34
def to_uM(row):
    v, u = row["val"], row["standard_units"]
    if u == "nM":
        return v / 1000.0
    if u == "uM":
        return v
    if u == "ug.mL-1":  # ~ mg/L
        mw = 390.56 if row["_compound"] == "DEHP" else 278.34
        return v * 1000.0 / mw  # ug/mL -> uM
    return np.nan
pot["ac50_uM"] = pot.apply(to_uM, axis=1)
pot = pot[pot["ac50_uM"].notna()]
print("quantitative potency records:", pot.shape)

# resolve targets
tids = sorted(pot["target_chembl_id"].dropna().unique())
tmap_path = f"{CACHE}/chembl_target_map2.json"
if os.path.exists(tmap_path):
    name_map = json.load(open(tmap_path))
else:
    name_map = {}
    for tid in tids:
        try:
            with urllib.request.urlopen(
                    f"https://www.ebi.ac.uk/chembl/api/data/target/{tid}.json", timeout=30) as r:
                t = json.load(r)
            gene = None
            for c in t.get("target_components", []):
                for s in c.get("component_synonyms", []):
                    if s.get("syn_type") == "GENE_SYMBOL":
                        gene = s["component_synonym"]; break
                if gene: break
            name_map[tid] = {"pref_name": t.get("pref_name"), "gene": gene,
                             "organism": t.get("organism"), "type": t.get("target_type")}
        except Exception as e:
            name_map[tid] = {"error": str(e)}
        time.sleep(0.15)
    json.dump(name_map, open(tmap_path, "w"), indent=1)
missing = [t for t in tids if t not in name_map]
print("targets to resolve:", len(tids), "cached:", len(name_map))

pot["target_gene"] = pot["target_chembl_id"].map(lambda x: (name_map.get(x) or {}).get("gene"))
pot["target_name"] = pot["target_chembl_id"].map(lambda x: (name_map.get(x) or {}).get("pref_name"))
pot["organism"] = pot["target_chembl_id"].map(lambda x: (name_map.get(x) or {}).get("organism"))

print("\nall quantitative potency target hits:")
print(pot[["_compound", "target_gene", "target_name", "organism", "standard_type", "ac50_uM"]]
      .sort_values(["_compound", "ac50_uM"]).to_string(index=False))

hit = pot[pot["target_gene"].isin(core_genes)].copy()
print("\ncore-target hits:", hit.shape[0])

# human exposure anchor: urinary MEHHP P75 = 10.8 ng/mL, MW 278.34
p75_nM = 10.8 / 278.34 * 1000
p75_uM = p75_nM / 1000
p25_uM = (2.70 / 278.34 * 1000) / 1000
print(f"\nurinary MEHHP P25={p25_uM*1000:.1f} nM, P75={p75_uM*1000:.1f} nM")

best = (hit.groupby(["_compound", "target_gene", "target_name"], dropna=False)
        .agg(min_ac50_uM=("ac50_uM", "min"),
             median_ac50_uM=("ac50_uM", "median"),
             n_records=("ac50_uM", "size"),
             endpoints=("standard_type", lambda s: "/".join(sorted(set(s)))),
             assay_example=("assay_description", lambda s: s.iloc[0][:120]))
        .reset_index().sort_values("min_ac50_uM"))
best["MoE_vs_P75"] = (best["min_ac50_uM"] / p75_uM).round(1)
best.to_csv(f"{OUT}/TableS16_chembl_potency_vs_exposure.csv", index=False)
print("\n=== Table S16 ===")
print(best[["_compound", "target_gene", "min_ac50_uM", "median_ac50_uM",
            "n_records", "endpoints", "MoE_vs_P75"]].to_string(index=False))
