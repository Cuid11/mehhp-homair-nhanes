# -*- coding: utf-8 -*-
"""3.9 Cross-cycle replication: build NHANES 2005-2010 analytic dataset (non-diabetic adults,
same protocol as the 2011-2018 primary analysis)."""
import io, os
import numpy as np
import pandas as pd
import requests

CACHE = "nhanes_cache/replication_2005_2010"
os.makedirs(CACHE, exist_ok=True)

CYCLES = {2005: "D", 2007: "E", 2009: "F"}
BASE = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{key}.xpt"

def get(year, key):
    fn = os.path.join(CACHE, f"{key}.xpt")
    if not os.path.exists(fn):
        url = BASE.format(year=year, key=key)
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        open(fn, "wb").write(r.content)
        print("downloaded", key, len(r.content))
    return pd.read_sas(fn, format="xport")

frames = []
for year, suf in CYCLES.items():
    demo = get(year, f"DEMO_{suf}")[["SEQN", "SDDSRVYR", "RIAGENDR", "RIDAGEYR", "RIDRETH1",
                                      "INDFMPIR", "DMDEDUC2", "SDMVSTRA", "SDMVPSU", "WTINT2YR", "WTMEC2YR"]]
    bmx = get(year, f"BMX_{suf}")[["SEQN", "BMXBMI"]]
    glu = get(year, f"GLU_{suf}")[["SEQN", "LBXGLU", "LBXIN", "WTSAF2YR", "PHAFSTHR"]]
    diq_raw = get(year, f"DIQ_{suf}")
    pill_col = "DIQ070" if "DIQ070" in diq_raw.columns else "DID070"
    diq = diq_raw[["SEQN", "DIQ010", "DIQ050", pill_col]].rename(columns={pill_col: "DIQ070"})
    ghb_raw = get(year, f"GHB_{suf}")
    gh_col = "LBXGHB" if "LBXGHB" in ghb_raw.columns else "LBXGH"
    ghb = ghb_raw[["SEQN", gh_col]].rename(columns={gh_col: "LBXGHB"})
    ph = get(year, f"PHTHTE_{suf}")
    ph = ph[["SEQN", "URXMHH", "URDMHHLC", "URXMHP", "URDMHPLC", "URXMOH", "URDMOHLC",
             "URXMCP", "URDMCPLC", "URXMEP", "URXMNP", "URXUCR"]]
    df = demo.merge(bmx, on="SEQN", how="left").merge(glu, on="SEQN", how="left") \
             .merge(diq, on="SEQN", how="left").merge(ghb, on="SEQN", how="left") \
             .merge(ph, on="SEQN", how="left")
    df["cycle"] = f"{year}-{year+1}"
    frames.append(df)
    print(year, df.shape)

d = pd.concat(frames, ignore_index=True)
print("pooled:", d.shape)

# --- same protocol as primary analysis ---
d = d[d["RIDAGEYR"] >= 20]
d = d[d["LBXGLU"].notna() & d["LBXIN"].notna()]          # fasting subsample with both
d = d[d["PHAFSTHR"] >= 8]
# five-criterion diabetes exclusion (borderline kept, as in primary)
d = d[d["DIQ010"] != 1]
d = d[d["DIQ050"] != 1]
d = d[d["DIQ070"] != 1]
d = d[d["LBXGLU"] < 126]
d = d[(d["LBXGHB"].isna()) | (d["LBXGHB"] < 6.5)]
print("after exclusions:", d.shape)

d["homa_ir"] = d["LBXGLU"] * d["LBXIN"] / 405.0
d["log_homa_ir"] = np.log(d["homa_ir"])
d["log_MEHHP"] = np.log(d["URXMHH"])
d["log_MEHP"] = np.log(d["URXMHP"])
d["log_MEOHP"] = np.log(d["URXMOH"])
d["log_MECPP"] = np.log(d["URXMCP"])
d["log_MEP"] = np.log(d["URXMEP"])
d["log_MCNP"] = np.log(d["URXMNP"])
d["log_ucr"] = np.log(d["URXUCR"])
# 6-year fasting weight
d["WTSAF6YR"] = d["WTSAF2YR"] / 3.0
# covariate dummies like primary
d["sex"] = d["RIAGENDR"].map({1: "Male", 2: "Female"})
d["race"] = d["RIDRETH1"].map({1: "MexAm", 2: "OthHisp", 3: "NHWhite", 4: "NHBlack", 5: "Other"})
d["edu"] = d["DMDEDUC2"].map({1: "<HS", 2: "<HS", 3: "HS", 4: "SomeCol", 5: "Col+", 7: None, 9: None})

ana = d[d["URXMHH"].notna() & d["log_homa_ir"].notna() & d["WTSAF6YR"].notna()
        & d["BMXBMI"].notna() & d["INDFMPIR"].notna() & d["edu"].notna() & d["log_ucr"].notna()].copy()
print("analytic sample:", ana.shape)
print(ana["cycle"].value_counts())
ana.to_csv("nhanes_matrix_out/replication_2005_2010_dataset.csv", index=False)
print("saved nhanes_matrix_out/replication_2005_2010_dataset.csv")
print(ana[["URXMHH", "homa_ir", "log_homa_ir", "RIDAGEYR", "BMXBMI", "URXUCR"]].describe().round(2))
