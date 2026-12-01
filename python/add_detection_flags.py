# -*- coding: utf-8 -*-
"""把 25 个暴露的检出指示变量（det_*：1=检出/≥LOD，0=低于LOD）并入 BlockA_analytic_dataset_v2.csv。
运行：python add_detection_flags.py（幂等，可重复执行）。"""
import pandas as pd

CACHE = "nhanes_cache"
CYCLES = {"G": "2011-2012", "H": "2013-2014", "I": "2015-2016", "J": "2017-2018"}
FILES = {"PFAS": {"G": "PFC_G", "H": "PFAS_H", "I": "PFAS_I", "J": "PFAS_J"},
         "PHEN": {"G": "EPH_G", "H": "EPHPP_H", "I": "EPHPP_I", "J": "EPHPP_J"},
         "PHTH": {"G": "PHTHTE_G", "H": "PHTHTE_H", "I": "PHTHTE_I", "J": "PHTHTE_J"}}
MAP = {"PFAS": {"LBXPFHS": "LBDPFHSL", "LBXMPAH": "LBDMPAHL", "LBXPFDE": "LBDPFDEL",
                "LBXPFNA": "LBDPFNAL", "LBXPFUA": "LBDPFUAL"},
       "PHEN": {"URXBP3": "URDBP3LC", "URXBPH": "URDBPHLC", "URXBUP": "URDBUPLC",
                "URXEPB": "URDEPBLC", "URXMPB": "URDMPBLC", "URXPPB": "URDPPBLC",
                "URXTRS": "URDTRSLC"},
       "PHTH": {"URXCNP": "URDCNPLC", "URXCOP": "URDCOPLC", "URXECP": "URDECPLC",
                "URXMBP": "URDMBPLC", "URXMC1": "URDMC1LC", "URXMEP": "URDMEPLC",
                "URXMHH": "URDMHHLC", "URXMHP": "URDMHPLC", "URXMIB": "URDMIBLC",
                "URXMNP": "URDMNPLC", "URXMOH": "URDMOHLC", "URXMZP": "URDMZPLC"}}

from functools import reduce
frames = []  # 每组一个 DataFrame（组内四周期纵向合并）
for grp, cycs in FILES.items():
    sub_frames = []
    for s, fn in cycs.items():
        raw = pd.read_sas(f"{CACHE}/{fn}.xpt", format="xport")
        keep, ren = ["SEQN"], {}
        for var, lc in MAP[grp].items():
            if lc in raw.columns:
                keep.append(lc)
                ren[lc] = f"det_{var}"
        sub = raw[keep].rename(columns=ren)
        sub["cycle"] = CYCLES[s]
        sub_frames.append(sub)
    frames.append(pd.concat(sub_frames, ignore_index=True))
det = reduce(lambda l, r: l.merge(r, on=["SEQN", "cycle"], how="outer"), frames)
for c in det.columns:
    if c.startswith("det_"):
        det[c] = det[c].map(lambda x: 1 if pd.notna(x) and x < 1.0
                            else (0 if x == 1.0 else None))

fp = "nhanes_matrix_out/BlockA_analytic_dataset_v2.csv"
df = pd.read_csv(fp)
df = df[[c for c in df.columns if not c.startswith("det_")]]
n0 = len(df)
df = df.merge(det, on=["SEQN", "cycle"], how="left", validate="one_to_one")
assert len(df) == n0, "merge changed row count!"

# URXMHNC (MHNCH): NHANES 未提供 comment code，用插补峰规则判定（LLOD=0.4，插补值 0.4/sqrt(2)≈0.28）
xm = pd.to_numeric(df["URXMHNC"], errors="coerce")
df["det_URXMHNC"] = xm.map(lambda x: None if pd.isna(x) else (1 if x > 0.28 else 0))

df.to_csv(fp, index=False)

ana = df[df.analysis_core_blockA == True]
detcols = [c for c in df.columns if c.startswith("det_")]
print("added", len(detcols), "detection cols; lowest analysis-set detection rates:")
print(ana[detcols].mean().sort_values().head(8).round(3).to_string())
