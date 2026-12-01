from pathlib import Path
import numpy as np
import pandas as pd
import requests

CACHE = Path("nhanes_cache")
OUT = Path("nhanes_matrix_out")
OUT.mkdir(exist_ok=True)

CYCLES = {
    "2011-2012": "G",
    "2013-2014": "H",
    "2015-2016": "I",
    "2017-2018": "J",
}
YEARS = {"2011-2012": "2011", "2013-2014": "2013", "2015-2016": "2015", "2017-2018": "2017"}


def ensure_cached(fn, year):
    p = CACHE / fn
    if p.exists() and p.stat().st_size > 0:
        return p
    url = f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{fn}"
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    p.write_bytes(r.content)
    return p
FILES = {
    "DEMO": lambda s: f"DEMO_{s}.xpt",
    "BMX": lambda s: f"BMX_{s}.xpt",
    "GLU": lambda s: f"GLU_{s}.xpt",
    "INS": lambda s: f"INS_{s}.xpt",
    "DIQ": lambda s: f"DIQ_{s}.xpt",
    "GHB": lambda s: f"GHB_{s}.xpt",
    "PFAS": lambda s: {"G": "PFC_G.xpt"}.get(s, f"PFAS_{s}.xpt"),
    "PHENOL": lambda s: {"G": "EPH_G.xpt"}.get(s, f"EPHPP_{s}.xpt"),
    "PHTH": lambda s: f"PHTHTE_{s}.xpt",
    "ALB_CR": lambda s: f"ALB_CR_{s}.xpt",
}

PFAS_VARS = ["LBXPFHS", "LBXMPAH", "LBXPFDE", "LBXPFNA", "LBXPFUA"]
PHENOL_VARS = ["URXBP3", "URXBPH", "URXBUP", "URXEPB", "URXMPB", "URXPPB", "URXTRS"]
PHTH_VARS = ["URXCNP", "URXCOP", "URXECP", "URXMBP", "URXMC1", "URXMEP", "URXMHH", "URXMHNC", "URXMHP", "URXMIB", "URXMNP", "URXMOH", "URXMZP"]
BLOCKA_EXPOSURES = PFAS_VARS + PHENOL_VARS + PHTH_VARS


def read(fn):
    p = CACHE / fn
    if not p.exists():
        raise FileNotFoundError(f"missing cached file: {p}. Run build_nhanes_matrix.py first.")
    df = pd.read_sas(p, format="xport")
    df["SEQN"] = pd.to_numeric(df["SEQN"], errors="coerce").astype("Int64")
    return df


def num(s):
    return pd.to_numeric(s, errors="coerce")


def coalesce(df, cols):
    out = pd.Series(np.nan, index=df.index, dtype="float64")
    for c in cols:
        if c in df.columns:
            out = out.fillna(num(df[c]))
    return out


def find_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None


frames = []
for cycle, s in CYCLES.items():
    demo = read(FILES["DEMO"](s))
    bmx = read(FILES["BMX"](s))
    glu = read(FILES["GLU"](s))
    diq = read(FILES["DIQ"](s))
    ghb = read(FILES["GHB"](s))
    pfas = read(FILES["PFAS"](s))
    phen = read(FILES["PHENOL"](s))
    phth = read(FILES["PHTH"](s))
    alb_cr_fn = FILES["ALB_CR"](s)
    ensure_cached(alb_cr_fn, YEARS[cycle])
    alb_cr = read(alb_cr_fn)
    ins = read(FILES["INS"](s)) if (CACHE / FILES["INS"](s)).exists() else None

    demo_cols = [c for c in ["SEQN", "SDDSRVYR", "RIAGENDR", "RIDAGEYR", "RIDRETH1", "RIDRETH3", "INDFMPIR", "DMDEDUC2", "SDMVSTRA", "SDMVPSU", "WTINT2YR", "WTMEC2YR", "RIDEXPRAG"] if c in demo.columns]
    df = demo[demo_cols].copy()
    df = df.merge(bmx[[c for c in ["SEQN", "BMXBMI", "BMXWAIST"] if c in bmx.columns]], on="SEQN", how="left")
    df = df.merge(glu[[c for c in ["SEQN", "LBXGLU", "LBXIN", "WTSAF2YR", "PHAFSTHR", "PHAFSTMN"] if c in glu.columns]], on="SEQN", how="left")
    if ins is not None and "LBXIN" in ins.columns:
        add = [c for c in ["SEQN", "LBXIN", "WTSAF2YR", "PHAFSTHR", "PHAFSTMN"] if c in ins.columns]
        df = df.merge(ins[add], on="SEQN", how="left", suffixes=("", "_INS"))
        if "LBXIN_INS" in df.columns:
            df["LBXIN"] = coalesce(df, ["LBXIN", "LBXIN_INS"])
            df = df.drop(columns=["LBXIN_INS"])
    df = df.merge(diq[[c for c in ["SEQN", "DIQ010", "DIQ050", "DIQ070"] if c in diq.columns]], on="SEQN", how="left")

    hba1c_col = find_col(ghb, ["LBXGHB", "LBXGH", "LBXHBA1C"])
    if hba1c_col:
        df = df.merge(ghb[["SEQN", hba1c_col]].rename(columns={hba1c_col: "HBA1C"}), on="SEQN", how="left")
    else:
        df["HBA1C"] = np.nan
    if "URXUCR" in alb_cr.columns:
        df = df.merge(alb_cr[["SEQN", "URXUCR"]].rename(columns={"URXUCR": "URXUCR_ALBCR"}), on="SEQN", how="left")

    # exposure files: keep SEQN, all consistent analytes, urinary creatinine, and subsample weights
    def exp_cols(edf, analytes):
        keep = ["SEQN"]
        keep += [c for c in analytes if c in edf.columns]
        keep += [c for c in edf.columns if c == "URXUCR" or c.startswith("WTS") or c.startswith("WTSC") or c.startswith("WTSA") or c.startswith("WTSB")]
        return list(dict.fromkeys(keep))

    pf = pfas[exp_cols(pfas, PFAS_VARS)].copy()
    ph = phen[exp_cols(phen, PHENOL_VARS)].copy()
    pt = phth[exp_cols(phth, PHTH_VARS)].copy()
    df = df.merge(pf, on="SEQN", how="left", suffixes=("", "_PFAS"))
    df = df.merge(ph, on="SEQN", how="left", suffixes=("", "_PHEN"))
    df = df.merge(pt, on="SEQN", how="left", suffixes=("", "_PHTH"))

    # flags for presence in exposure files
    df["in_pfas_file"] = df["SEQN"].isin(set(pfas["SEQN"].dropna().astype(int))).fillna(False).astype(bool)
    df["in_phenol_file"] = df["SEQN"].isin(set(phen["SEQN"].dropna().astype(int))).fillna(False).astype(bool)
    df["in_phth_file"] = df["SEQN"].isin(set(phth["SEQN"].dropna().astype(int))).fillna(False).astype(bool)
    df["blockA_file_complete"] = df[["in_pfas_file", "in_phenol_file", "in_phth_file"]].all(axis=1)

    # coalesce urinary creatinine from any urinary exposure file
    ucr_cols = [c for c in df.columns if c == "URXUCR" or c.startswith("URXUCR_")]
    df["URXUCR"] = coalesce(df, ucr_cols)

    for c in df.columns:
        if c != "SEQN":
            df[c] = num(df[c]) if df[c].dtype != bool else df[c]

    df["cycle"] = cycle
    df["fasting_glucose_mgdl"] = df["LBXGLU"]
    df["fasting_insulin_uuml"] = df["LBXIN"]
    df["HOMA_IR"] = df["fasting_insulin_uuml"] * df["fasting_glucose_mgdl"] / 405.0
    df["HOMA_BETA"] = np.where(df["fasting_glucose_mgdl"] > 63, 360.0 * df["fasting_insulin_uuml"] / (df["fasting_glucose_mgdl"] - 63.0), np.nan)
    df["log_HOMA_IR"] = np.log(df["HOMA_IR"])

    diabetes = pd.Series(False, index=df.index)
    for c in ["DIQ010", "DIQ050", "DIQ070"]:
        if c in df.columns:
            diabetes |= df[c].eq(1)
    diabetes |= df["fasting_glucose_mgdl"] >= 126
    diabetes |= df["HBA1C"] >= 6.5
    df["exclude_diabetes"] = diabetes.fillna(False)

    df["homa_ok"] = df["fasting_glucose_mgdl"].notna() & df["fasting_insulin_uuml"].notna()
    if "WTSAF2YR" in df.columns:
        df["fasting_weight_positive"] = df["WTSAF2YR"].fillna(1) > 0
    else:
        df["fasting_weight_positive"] = True
    df["adult20"] = df["RIDAGEYR"] >= 20
    df["pregnant"] = df["RIDEXPRAG"].eq(1) if "RIDEXPRAG" in df.columns else False
    cov_cols = ["RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "URXUCR"]
    df["core_cov_ok"] = df[cov_cols].notna().all(axis=1)
    df["exposure_nonmissing_any"] = df[[c for c in BLOCKA_EXPOSURES if c in df.columns]].notna().any(axis=1)
    df["analysis_core_blockA"] = (
        df["adult20"]
        & df["homa_ok"]
        & df["fasting_weight_positive"]
        & (~df["exclude_diabetes"])
        & (~df["pregnant"])
        & df["core_cov_ok"]
        & df["blockA_file_complete"]
        & df["exposure_nonmissing_any"]
    )
    df["high_HOMA_IR_2_6"] = df["analysis_core_blockA"] & (df["HOMA_IR"] > 2.6)
    df["prediabetes"] = df["analysis_core_blockA"] & (((df["fasting_glucose_mgdl"] >= 100) & (df["fasting_glucose_mgdl"] <= 125)) | ((df["HBA1C"] >= 5.7) & (df["HBA1C"] < 6.5)))

    # placeholder weights only; final weight must be chosen after weight-compatibility audit
    if "WTMEC2YR" in df.columns:
        df["wt_mec_8yr_placeholder"] = df["WTMEC2YR"] / 4.0
    if "WTINT2YR" in df.columns:
        df["wt_int_8yr_placeholder"] = df["WTINT2YR"] / 4.0
    if "WTSAF2YR" in df.columns:
        df["wt_fasting_8yr_placeholder"] = df["WTSAF2YR"] / 4.0
    # Cycle-specific environmental subsample weight placeholder: 2011 uses WTSA2YR, 2013-2018 uses WTSB2YR in this Block A extract.
    df["wt_exposure_blockA_8yr_placeholder"] = coalesce(df, ["WTSA2YR", "WTSB2YR"]) / 4.0

    frames.append(df)

all_df = pd.concat(frames, ignore_index=True)
all_df.to_csv(OUT / "BlockA_analytic_dataset.csv", index=False, encoding="utf-8-sig")

summary = (
    all_df.groupby("cycle")
    .agg(
        n_rows=("SEQN", "size"),
        n_adult20=("adult20", "sum"),
        n_homa_ok=("homa_ok", "sum"),
        n_blockA_file_complete=("blockA_file_complete", "sum"),
        n_analysis_core_blockA=("analysis_core_blockA", "sum"),
        n_high_HOMA_IR_2_6=("high_HOMA_IR_2_6", "sum"),
        n_prediabetes=("prediabetes", "sum"),
    )
    .reset_index()
)
summary.loc[len(summary)] = ["TOTAL"] + [summary[c].sum() for c in summary.columns if c != "cycle"]
summary.to_csv(OUT / "BlockA_analysis_set_summary.csv", index=False, encoding="utf-8-sig")

# weight-compatibility audit: list weight columns and nonzero overlap in analysis set
weight_cols = [c for c in all_df.columns if c.upper().startswith(("WT", "WTS")) or "WT" in c.upper()]
audit = []
core = all_df[all_df["analysis_core_blockA"]]
for c in sorted(set(weight_cols)):
    audit.append({"weight_column": c, "n_nonmissing_in_core": int(core[c].notna().sum()), "n_positive_in_core": int((core[c] > 0).sum())})
pd.DataFrame(audit).to_csv(OUT / "BlockA_weight_compatibility_audit.csv", index=False, encoding="utf-8-sig")

print("wrote", OUT / "BlockA_analytic_dataset.csv")
print("wrote", OUT / "BlockA_analysis_set_summary.csv")
print("wrote", OUT / "BlockA_weight_compatibility_audit.csv")
print(summary.to_string(index=False))
print(pd.DataFrame(audit).to_string(index=False))
