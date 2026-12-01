import io
import time
from pathlib import Path
from urllib.parse import urljoin

import pandas as pd
import requests
from bs4 import BeautifulSoup

BASE = "https://wwwn.cdc.gov"
OUTDIR = Path("nhanes_matrix_out")
CACHEDIR = Path("nhanes_cache")
OUTDIR.mkdir(exist_ok=True)
CACHEDIR.mkdir(exist_ok=True)

CYCLES = {
    "2005-2006": ("D", "2005"),
    "2007-2008": ("E", "2007"),
    "2009-2010": ("F", "2009"),
    "2011-2012": ("G", "2011"),
    "2013-2014": ("H", "2013"),
    "2015-2016": ("I", "2015"),
    "2017-2018": ("J", "2017"),
}

GROUP_CANDIDATES = {
    "DEMO": ["DEMO"],
    "BMX": ["BMX"],
    "GLU": ["GLU"],
    "INS": ["INS"],
    "DIQ": ["DIQ"],
    "GHB": ["GHB"],
    "RHQ": ["RHQ"],
    "PFAS": ["PFAS", "PFC"],
    "PHENOL_PARABEN": ["EPHPP", "EPH"],
    "PHTHALATE": ["PHTHTE"],
    "PAH": ["PAH"],
    "VOC_URINE": ["UVOC"],
}
EXPOSURE_GROUPS = ["PFAS", "PHENOL_PARABEN", "PHTHALATE", "PAH", "VOC_URINE"]


def get_file_map(cycle: str) -> dict:
    url = f"{BASE}/nchs/nhanes/Search/DataPage.aspx?Component=Laboratory&Cycle={cycle}"
    html = requests.get(url, timeout=60).text
    soup = BeautifulSoup(html, "html.parser")
    fmap = {}
    for a in soup.find_all("a", href=True):
        href = a["href"]
        if "/DataFiles/" in href and href.lower().endswith(".xpt"):
            name = href.rsplit("/", 1)[-1].upper().replace(".XPT", "")
            fmap[name] = urljoin(BASE, href)
    return fmap


def download(url: str) -> bytes:
    fn = CACHEDIR / url.rsplit("/", 1)[-1]
    if fn.exists() and fn.stat().st_size > 0:
        return fn.read_bytes()
    last = None
    for i in range(4):
        try:
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            fn.write_bytes(r.content)
            return r.content
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 * (i + 1))
    raise last


def read_xpt(url: str) -> pd.DataFrame:
    b = download(url)
    df = pd.read_sas(io.BytesIO(b), format="xport")
    if "SEQN" not in df.columns:
        raise ValueError(f"SEQN not found in {url}")
    df["SEQN"] = pd.to_numeric(df["SEQN"], errors="coerce").astype("Int64")
    return df


def num(s):
    return pd.to_numeric(s, errors="coerce")


def seqn_set(df: pd.DataFrame) -> set:
    return set(df["SEQN"].dropna().astype(int))


def pick_file(fmap: dict, group: str, suffix: str | None = None, year: str | None = None):
    for cand in GROUP_CANDIDATES[group]:
        # exact cycle-independent prefix match, e.g. DEMO_H key is DEMO_H in map
        matches = [k for k in fmap if k.startswith(cand + "_") or k == cand]
        if matches:
            # prefer shortest filename to avoid special/surplus files when possible
            matches = sorted(matches, key=len)
            return matches[0], fmap[matches[0]]
        # Demographics/Examination/Questionnaire files are not listed under Laboratory;
        # use the standard public DataFiles path as a fallback.
        if suffix and year and group in {"DEMO", "BMX", "DIQ", "RHQ"}:
            key = f"{cand}_{suffix}"
            url = f"{BASE}/Nchs/Data/Nhanes/Public/{year}/DataFiles/{key}.xpt"
            try:
                h = requests.head(url, timeout=20, allow_redirects=True)
                if h.status_code == 200:
                    return key, url
            except Exception:
                pass
    return None, None


def main():
    rows = []
    participant_frames = []

    for cycle, (suffix, year) in CYCLES.items():
        print(f"\n=== {cycle} ===")
        fmap = get_file_map(cycle)
        print("files parsed:", len(fmap))
        chosen = {}
        for g in ["DEMO", "BMX", "GLU", "INS", "DIQ", "GHB", "RHQ"] + EXPOSURE_GROUPS:
            key, url = pick_file(fmap, g, suffix=suffix, year=year)
            chosen[g] = (key, url)
            if key:
                print(g, "->", key)
            else:
                print(g, "-> MISSING")

        if not chosen["DEMO"][0]:
            continue
        demo = read_xpt(chosen["DEMO"][1])
        bmx = read_xpt(chosen["BMX"][1]) if chosen["BMX"][0] else pd.DataFrame({"SEQN": demo["SEQN"]})
        glu = read_xpt(chosen["GLU"][1]) if chosen["GLU"][0] else pd.DataFrame({"SEQN": demo["SEQN"]})
        ins = read_xpt(chosen["INS"][1]) if chosen["INS"][0] else pd.DataFrame({"SEQN": demo["SEQN"]})
        diq = read_xpt(chosen["DIQ"][1]) if chosen["DIQ"][0] else pd.DataFrame({"SEQN": demo["SEQN"]})
        ghb = read_xpt(chosen["GHB"][1]) if chosen["GHB"][0] else pd.DataFrame({"SEQN": demo["SEQN"]})

        cols = ["SEQN"]
        for c in ["RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "SDDSRVYR"]:
            if c in demo.columns:
                cols.append(c)
        df = demo[cols].copy()
        df = df.merge(bmx[["SEQN"] + ([c for c in ["BMXBMI"] if c in bmx.columns])], on="SEQN", how="left")
        glu_cols = ["SEQN"] + [c for c in ["LBXGLU", "LBXIN", "WTSAF2YR", "PHAFSTHR"] if c in glu.columns]
        df = df.merge(glu[glu_cols], on="SEQN", how="left")
        # From 2013-2014 onward insulin is released in a separate INS file.
        if "LBXIN" not in df.columns and "LBXIN" in ins.columns:
            ins_cols = ["SEQN"] + [c for c in ["LBXIN", "WTSAF2YR", "PHAFSTHR"] if c in ins.columns and c not in df.columns]
            df = df.merge(ins[ins_cols], on="SEQN", how="left")
        diq_cols = ["SEQN"] + [c for c in ["DIQ010", "DIQ050", "DIQ070"] if c in diq.columns]
        df = df.merge(diq[diq_cols], on="SEQN", how="left")
        if "LBXGHB" in ghb.columns:
            df = df.merge(ghb[["SEQN", "LBXGHB"]], on="SEQN", how="left")

        for c in ["RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "LBXGLU", "LBXIN", "DIQ010", "DIQ050", "DIQ070", "LBXGHB"]:
            if c in df.columns:
                df[c] = num(df[c])

        exposure_sets = {}
        exposure_counts_core = {}
        for g in EXPOSURE_GROUPS:
            key, url = chosen[g]
            if key:
                edf = read_xpt(url)
                exposure_sets[g] = seqn_set(edf)
                print(g, "rows", len(edf))
            else:
                exposure_sets[g] = set()

        adult = df["RIDAGEYR"] >= 20
        homa_ok = df["LBXGLU"].notna() & df["LBXIN"].notna()
        if "WTSAF2YR" in df.columns:
            # fasting subsample weight >0 when available; keep if column absent in a cycle
            homa_ok = homa_ok & (num(df["WTSAF2YR"]).fillna(1) > 0)
        dm = pd.Series(False, index=df.index)
        if "DIQ010" in df.columns:
            dm |= df["DIQ010"].eq(1)
        if "DIQ050" in df.columns:
            dm |= df["DIQ050"].eq(1)
        if "DIQ070" in df.columns:
            dm |= df["DIQ070"].eq(1)
        dm |= df["LBXGLU"] >= 126
        if "LBXGHB" in df.columns:
            dm |= df["LBXGHB"] >= 6.5
        cov_ok = (
            df["RIDAGEYR"].notna()
            & df["RIAGENDR"].notna()
            & df["RIDRETH1"].notna()
            & df["INDFMPIR"].notna()
            & df["DMDEDUC2"].notna()
            & df["BMXBMI"].notna()
        )
        core = adult & homa_ok & (~dm) & cov_ok
        df["core_nondm_homa_cov"] = core
        homa_ir = df["LBXIN"] * df["LBXGLU"] / 405.0
        df["HOMA_IR"] = homa_ir
        high_homa = core & (homa_ir > 2.6)

        for g, s in exposure_sets.items():
            flag = df["SEQN"].isin(s).fillna(False).astype(bool)
            df[f"exp_{g}"] = flag
            exposure_counts_core[g] = int((core & flag).sum())

        available_exps = [g for g in EXPOSURE_GROUPS if chosen[g][0]]
        all_available = core.copy()
        for g in available_exps:
            all_available &= df[f"exp_{g}"]
        all5 = core.copy()
        for g in EXPOSURE_GROUPS:
            all5 &= df[f"exp_{g}"]

        block_sets = {
            "blockA_PFAS_PHENOL_PHTH": [g for g in ["PFAS", "PHENOL_PARABEN", "PHTHALATE"] if chosen[g][0]],
            "blockB_PAH_VOC": [g for g in ["PAH", "VOC_URINE"] if chosen[g][0]],
        }
        block_counts = {}
        for bname, bexps in block_sets.items():
            bflag = core.copy()
            for g in bexps:
                bflag &= df[f"exp_{g}"]
            block_counts[bname] = (int(bflag.sum()), int((bflag & (homa_ir > 2.6)).sum()), len(bexps))

        row = {
            "cycle": cycle,
            "files_present": ";".join(f"{g}:{chosen[g][0]}" for g in ["DEMO", "GLU"] + EXPOSURE_GROUPS if chosen[g][0]),
            "missing_groups": ";".join(g for g in ["DEMO", "BMX", "GLU", "DIQ", "GHB"] + EXPOSURE_GROUPS if not chosen[g][0]),
            "n_demo_total": int(len(demo)),
            "n_adult20": int(adult.sum()),
            "n_homa_ok": int((adult & homa_ok).sum()),
            "n_core_nondm_homa_cov": int(core.sum()),
            "n_high_homa_gt_2_6_in_core": int(high_homa.sum()),
            "n_all_available_exposures_in_core": int(all_available.sum()),
            "n_all5_exposures_in_core_if_all_present": int(all5.sum()) if len(available_exps) == len(EXPOSURE_GROUPS) else pd.NA,
            "n_high_homa_in_all5_if_all_present": int((all5 & (homa_ir > 2.6)).sum()) if len(available_exps) == len(EXPOSURE_GROUPS) else pd.NA,
            "n_blockA_PFAS_PHENOL_PHTH_in_core": block_counts["blockA_PFAS_PHENOL_PHTH"][0] if block_counts["blockA_PFAS_PHENOL_PHTH"][2] == 3 else pd.NA,
            "n_blockA_high_homa": block_counts["blockA_PFAS_PHENOL_PHTH"][1] if block_counts["blockA_PFAS_PHENOL_PHTH"][2] == 3 else pd.NA,
            "n_blockB_PAH_VOC_in_core": block_counts["blockB_PAH_VOC"][0] if block_counts["blockB_PAH_VOC"][2] == 2 else pd.NA,
            "n_blockB_high_homa": block_counts["blockB_PAH_VOC"][1] if block_counts["blockB_PAH_VOC"][2] == 2 else pd.NA,
        }
        for g in EXPOSURE_GROUPS:
            row[f"n_core_with_{g}"] = exposure_counts_core[g]
        rows.append(row)

        part = df[["SEQN", "core_nondm_homa_cov", "HOMA_IR"] + [f"exp_{g}" for g in EXPOSURE_GROUPS]].copy()
        part["cycle"] = cycle
        participant_frames.append(part)

    mat = pd.DataFrame(rows)
    mat.to_csv(OUTDIR / "NHANES_cycle_sample_matrix.csv", index=False, encoding="utf-8-sig")

    pooled = pd.concat(participant_frames, ignore_index=True) if participant_frames else pd.DataFrame()
    if pooled.empty:
        raise RuntimeError("No participant-level data were assembled; check file selection.")
    # pooled all-five only across cycles where all exposure files exist
    all5_cycles = []
    for r in rows:
        if pd.notna(r["n_all5_exposures_in_core_if_all_present"]):
            all5_cycles.append(r["cycle"])
    pooled_all5 = pooled[pooled["cycle"].isin(all5_cycles)].copy()
    for g in EXPOSURE_GROUPS:
        pooled_all5[f"exp_{g}"] = pooled_all5[f"exp_{g}"].fillna(False)
    pooled_all5["all5"] = pooled_all5["core_nondm_homa_cov"].fillna(False)
    for g in EXPOSURE_GROUPS:
        pooled_all5["all5"] &= pooled_all5[f"exp_{g}"]
    pooled_all5["high_homa"] = pooled_all5["all5"] & (pooled_all5["HOMA_IR"] > 2.6)

    blockA_cycles = [r["cycle"] for r in rows if pd.notna(r.get("n_blockA_PFAS_PHENOL_PHTH_in_core")) and int(r.get("n_blockA_PFAS_PHENOL_PHTH_in_core") or 0) > 0]
    blockB_cycles = [r["cycle"] for r in rows if pd.notna(r.get("n_blockB_PAH_VOC_in_core")) and int(r.get("n_blockB_PAH_VOC_in_core") or 0) > 0]

    def pooled_block(cycles, exps):
        sub = pooled[pooled["cycle"].isin(cycles)].copy()
        if sub.empty:
            return pd.Series({"cycles": "", "core": 0, "block": 0, "high_homa": 0})
        flag = sub["core_nondm_homa_cov"].fillna(False)
        for g in exps:
            flag &= sub[f"exp_{g}"].fillna(False)
        return pd.Series({
            "cycles": ";".join(cycles),
            "core": int(sub["core_nondm_homa_cov"].sum()),
            "block": int(flag.sum()),
            "high_homa": int((flag & (sub["HOMA_IR"] > 2.6)).sum()),
        })

    blockA_sum = pooled_block(blockA_cycles, ["PFAS", "PHENOL_PARABEN", "PHTHALATE"])
    blockB_sum = pooled_block(blockB_cycles, ["PAH", "VOC_URINE"])

    summary = {
        "cycles_with_all5_exposure_files": ";".join(all5_cycles),
        "pooled_core_nondm_homa_cov_all5_cycles": int(pooled_all5["core_nondm_homa_cov"].sum()),
        "pooled_all5_exposures_in_core": int(pooled_all5["all5"].sum()),
        "pooled_high_homa_gt_2_6_in_all5": int(pooled_all5["high_homa"].sum()),
        "blockA_cycles": blockA_sum["cycles"],
        "blockA_pooled_core": blockA_sum["core"],
        "blockA_pooled_PFAS_PHENOL_PHTH": blockA_sum["block"],
        "blockA_pooled_high_homa": blockA_sum["high_homa"],
        "blockB_cycles": blockB_sum["cycles"],
        "blockB_pooled_core": blockB_sum["core"],
        "blockB_pooled_PAH_VOC": blockB_sum["block"],
        "blockB_pooled_high_homa": blockB_sum["high_homa"],
    }
    pd.DataFrame([summary]).to_csv(OUTDIR / "NHANES_pooled_all5_summary.csv", index=False, encoding="utf-8-sig")

    with open(OUTDIR / "NHANES_sample_matrix_summary.md", "w", encoding="utf-8") as f:
        f.write("# NHANES 周期—变量—样本量矩阵（规划版）\n\n")
        f.write("定义：core = 年龄≥20、空腹血糖和空腹胰岛素可计算 HOMA-IR、按空腹血糖/HbA1c/自报糖尿病或用药剔除糖尿病、核心协变量（年龄、性别、种族、PIR、教育、BMI）非缺失。暴露组按对应实验室文件是否存在且 SEQN 可匹配计。\n\n")
        f.write("注意：这是用于选题可行性判断的规划矩阵；正式分析需按 NHANES 权重、亚组权重、尿肌酐校正、LOD 处理和完整糖尿病排除规则复核。另一个关键发现是：2013-2018 年环境化学物并非都在同一亚样本中测定，PFAS/EPHPP/PHTHTE 与 PAH/UVOC 在本矩阵中呈块间不重叠，因此“40 种 MDA 全暴露面板”不能按常规 2011-2018 合并直接做。\n\n")
        f.write(mat.to_markdown(index=False))
        f.write("\n\n## pooled all-five exposure summary\n\n")
        f.write(pd.DataFrame([summary]).to_markdown(index=False))
        f.write("\n")

    print("\nWrote:")
    print(OUTDIR / "NHANES_cycle_sample_matrix.csv")
    print(OUTDIR / "NHANES_pooled_all5_summary.csv")
    print(OUTDIR / "NHANES_sample_matrix_summary.md")
    print("\n", mat.to_string(index=False))
    print("\nPooled:", summary)


if __name__ == "__main__":
    main()
