# -*- coding: utf-8 -*-
"""构建 PFOA/PFOS 总量（异构体加和），生成 BlockA_analytic_dataset_v3.csv。
- 2011-2012 (PFC_G): 直接用 LBXPFOA / LBXPFOS 总量
- 2013-2014 (SSPFAS_H): SSNPFOA+SSBPFOA, SSNPFOS+SSMPFOS（CDC 推荐做法，与总量可比）
- 2015-2016 / 2017-2018 (PFAS_I/J): LBXNFOA+LBXBFOA, LBXNFOS+LBXMFOS
检出判定：总量中任一异构体高于 LOD 即视为检出（NHANES LBX 值已按 LOD/√2 插补，可直接加和）。
"""
import pandas as pd
import numpy as np

V2 = "nhanes_matrix_out/BlockA_analytic_dataset_v2.csv"
V3 = "nhanes_matrix_out/BlockA_analytic_dataset_v3.csv"

df = pd.read_csv(V2, low_memory=False)
df["SEQN"] = df["SEQN"].astype(int)
print("v2:", df.shape, "cycles:", sorted(df["cycle"].unique()))

# ---- 各周期 PFOA/PFOS 总量 ----
frames = []

# 2011-2012: PFC_G 直接有总量
g = pd.read_sas("nhanes_cache/PFC_G.xpt")
g = g[["SEQN", "LBXPFOA", "LBDPFOAL", "LBXPFOS", "LBDPFOSL"]].copy()
g["SEQN"] = g["SEQN"].astype(int)
g["PFOA_total"] = g["LBXPFOA"]
g["PFOS_total"] = g["LBXPFOS"]
g["det_PFOA"] = (g["LBDPFOAL"] < 0.5).astype(float).where(g["LBDPFOAL"].notna())
g["det_PFOS"] = (g["LBDPFOSL"] < 0.5).astype(float).where(g["LBDPFOSL"].notna())
g["cycle"] = "2011-2012"
frames.append(g[["SEQN", "cycle", "PFOA_total", "PFOS_total", "det_PFOA", "det_PFOS"]])

# 2013-2014: SSPFAS_H 异构体加和
h = pd.read_sas("nhanes_cache/SSPFAS_H.XPT")
h["SEQN"] = h["SEQN"].astype(int)
h["PFOA_total"] = h["SSNPFOA"] + h["SSBPFOA"]
h["PFOS_total"] = h["SSNPFOS"] + h["SSMPFOS"]
h["det_PFOA"] = ((h["SDNPFOAL"] < 0.5) | (h["SDBPFOAL"] < 0.5)).astype(float).where(h["SDNPFOAL"].notna())
h["det_PFOS"] = ((h["SDNPFOSL"] < 0.5) | (h["SDMPFOSL"] < 0.5)).astype(float).where(h["SDNPFOSL"].notna())
h["cycle"] = "2013-2014"
frames.append(h[["SEQN", "cycle", "PFOA_total", "PFOS_total", "det_PFOA", "det_PFOS"]])

# 2015-2016 / 2017-2018: PFAS_I / PFAS_J 异构体加和
for cyc, f in [("2015-2016", "PFAS_I"), ("2017-2018", "PFAS_J")]:
    d = pd.read_sas(f"nhanes_cache/{f}.xpt")
    d["SEQN"] = d["SEQN"].astype(int)
    d["PFOA_total"] = d["LBXNFOA"] + d["LBXBFOA"]
    d["PFOS_total"] = d["LBXNFOA"] * 0 + d["LBXNFOS"] + d["LBXMFOS"]
    d["det_PFOA"] = ((d["LBDNFOAL"] < 0.5) | (d["LBDBFOAL"] < 0.5)).astype(float).where(d["LBDNFOAL"].notna())
    d["det_PFOS"] = ((d["LBDNFOSL"] < 0.5) | (d["LBDMFOSL"] < 0.5)).astype(float).where(d["LBDNFOSL"].notna())
    d["cycle"] = cyc
    frames.append(d[["SEQN", "cycle", "PFOA_total", "PFOS_total", "det_PFOA", "det_PFOS"]])

tot = pd.concat(frames, ignore_index=True)
print("totals built:", tot.shape)

# 合并（按 SEQN + cycle 对齐，防止跨周期 SEQN 冲突）
out = df.merge(tot, on=["SEQN", "cycle"], how="left")

# 检出率（分析样本内）
sub = out.dropna(subset=["PFOA_total"])
print(f"\n分析样本中有 PFOA/PFOS 数据: {len(sub)} / {len(out)}")
print(f"PFOA 检出率: {sub['det_PFOA'].mean()*100:.1f}%   PFOS 检出率: {sub['det_PFOS'].mean()*100:.1f}%")
for c in sorted(out["cycle"].unique()):
    s = out[out["cycle"] == c]
    n = s["PFOA_total"].notna().sum()
    print(f"  {c}: n={n}, PFOA det={s['det_PFOA'].mean()*100:.1f}%, PFOS det={s['det_PFOS'].mean()*100:.1f}%")

# 与面板内现有 PFAS 的相关性（log 浓度，供 Methods 排除理由/共线性核查）
for tgt in ["PFOA_total", "PFOS_total"]:
    s = out.dropna(subset=[tgt])
    for v in ["LBXPFHS", "LBXMPAH", "LBXPFDE", "LBXPFNA", "LBXPFUA"]:
        r = np.corrcoef(np.log(s[tgt].clip(lower=1e-6)), np.log(s[v].clip(lower=1e-6)))[0, 1]
        print(f"  cor(log {tgt}, log {v}) = {r:.2f}")

# 命名对齐下游风格：直接叫 LBXPFOA / LBXPFOS（v2 中无此列）
out["LBXPFOA"] = out["PFOA_total"]
out["LBXPFOS"] = out["PFOS_total"]
out = out.drop(columns=["PFOA_total", "PFOS_total"])

out.to_csv(V3, index=False)
print(f"\nwrote {V3}  shape={out.shape}")
