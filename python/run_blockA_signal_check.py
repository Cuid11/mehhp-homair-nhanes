from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt

OUT = Path("nhanes_matrix_out")
RES = OUT / "blockA_results"
RES.mkdir(exist_ok=True)

df = pd.read_csv(OUT / "BlockA_analytic_dataset.csv")
df = df[df["analysis_core_blockA"] == True].copy()

groups = {
    "PFAS": ["LBXPFHS", "LBXMPAH", "LBXPFDE", "LBXPFNA", "LBXPFUA"],
    "PHENOL_PARABEN": ["URXBP3", "URXBPH", "URXBUP", "URXEPB", "URXMPB", "URXPPB", "URXTRS"],
    "PHTHALATE": ["URXCNP", "URXCOP", "URXECP", "URXMBP", "URXMC1", "URXMEP", "URXMHH", "URXMHNC", "URXMHP", "URXMIB", "URXMNP", "URXMOH", "URXMZP"],
}
exposures = sum(groups.values(), [])

for v in exposures + ["URXUCR"]:
    df[f"log_{v}"] = np.log(pd.to_numeric(df[v], errors="coerce"))

def design(data, v):
    cov = data[[f"log_{v}", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]].copy()
    cat = pd.get_dummies(cov[["RIAGENDR", "RIDRETH1", "DMDEDUC2", "cycle"]], drop_first=True, dtype=float)
    X = pd.concat([cov[[f"log_{v}", "RIDAGEYR", "INDFMPIR", "BMXBMI", "log_URXUCR"]], cat], axis=1)
    X = sm.add_constant(X, has_constant="add")
    return X

rows = []
for group, vars_ in groups.items():
    for v in vars_:
        cols = [f"log_{v}", "log_HOMA_IR", "wt_exposure_blockA_8yr_placeholder", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]
        d = df[cols].dropna().copy()
        if len(d) < 200 or d[f"log_{v}"].nunique() < 5:
            rows.append({"group": group, "exposure": v, "n": len(d), "note": "skipped_insufficient_data"})
            continue
        w = d["wt_exposure_blockA_8yr_placeholder"].astype(float)
        w = w / w.mean()
        y = d["log_HOMA_IR"].astype(float)
        X = design(d, v)
        fit = sm.WLS(y, X, weights=w).fit(cov_type="HC1")
        term = f"log_{v}"
        rows.append({
            "group": group,
            "exposure": v,
            "n": len(d),
            "beta_logHOMA_per_log_exposure": fit.params.get(term, np.nan),
            "se": fit.bse.get(term, np.nan),
            "p_value": fit.pvalues.get(term, np.nan),
            "ci_low": fit.conf_int().loc[term, 0] if term in fit.params.index else np.nan,
            "ci_high": fit.conf_int().loc[term, 1] if term in fit.params.index else np.nan,
            "note": "WLS_HC1_signal_check_not_final_survey_variance",
        })

res = pd.DataFrame(rows)
res["q_value_within_group"] = np.nan
for g, idx in res.groupby("group").groups.items():
    p = res.loc[idx, "p_value"]
    ok = p.notna()
    res.loc[idx[ok], "q_value_within_group"] = multipletests(p[ok], method="fdr_bh")[1]
res = res.sort_values(["group", "q_value_within_group", "p_value"])
res.to_csv(RES / "BlockA_single_exposure_signal_check.csv", index=False, encoding="utf-8-sig")

plot_df = res.dropna(subset=["beta_logHOMA_per_log_exposure"]).copy()
plot_df["sig"] = plot_df["q_value_within_group"] < 0.05
plot_df = plot_df.sort_values(["group", "beta_logHOMA_per_log_exposure"])
labels = {"PFAS": "PFAS", "PHENOL_PARABEN": "Phenols/parabens", "PHTHALATE": "Phthalates"}
fig, axes = plt.subplots(1, 3, figsize=(13, 7), sharey=False)
for ax, (g, sub) in zip(axes, plot_df.groupby("group")):
    sub = sub.sort_values("beta_logHOMA_per_log_exposure")
    y = np.arange(len(sub))
    ax.errorbar(sub["beta_logHOMA_per_log_exposure"], y,
                xerr=[sub["beta_logHOMA_per_log_exposure"] - sub["ci_low"], sub["ci_high"] - sub["beta_logHOMA_per_log_exposure"]],
                fmt="none", ecolor="#4d4d4d", elinewidth=1.5, capsize=2)
    ax.scatter(sub.loc[~sub["sig"], "beta_logHOMA_per_log_exposure"], y[~sub["sig"].to_numpy()], c="#4d4d4d", s=28)
    ax.scatter(sub.loc[sub["sig"], "beta_logHOMA_per_log_exposure"], y[sub["sig"].to_numpy()], c="#b2182b", s=34)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(sub["exposure"], fontsize=8)
    ax.set_title(labels.get(g, g), fontsize=11)
    ax.set_xlabel("β in log HOMA-IR per 1-unit log exposure")
fig.suptitle("Block A single-exposure signal check (WLS + HC1; not final survey estimates)", y=1.02, fontsize=12)
fig.tight_layout()
fig.savefig(RES / "BlockA_single_exposure_forest_signal_check.png", dpi=220, bbox_inches="tight")
print("wrote", RES / "BlockA_single_exposure_signal_check.csv")
print("wrote", RES / "BlockA_single_exposure_forest_signal_check.png")
print(res[["group", "exposure", "n", "beta_logHOMA_per_log_exposure", "ci_low", "ci_high", "p_value", "q_value_within_group"]].to_string(index=False))
