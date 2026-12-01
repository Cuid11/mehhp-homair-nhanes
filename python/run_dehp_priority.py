from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt

OUT = Path("nhanes_matrix_out")
RES = OUT / "blockA_results"
RES.mkdir(exist_ok=True)

df = pd.read_csv(OUT / "BlockA_analytic_dataset.csv")
df = df[df["analysis_core_blockA"] == True].copy()

DEHP = ["URXECP", "URXMHH", "URXMHP", "URXMOH"]
PHTH = ["URXCNP", "URXCOP", "URXECP", "URXMBP", "URXMC1", "URXMEP", "URXMHH", "URXMHNC", "URXMHP", "URXMIB", "URXMNP", "URXMOH", "URXMZP"]
for v in sorted(set(DEHP + PHTH + ["URXUCR"])):
    df[f"log_{v}"] = np.log(pd.to_numeric(df[v], errors="coerce"))
for v in DEHP:
    q = pd.qcut(df[f"log_{v}"], 4, labels=False, duplicates="drop")
    df[f"q_{v}"] = q

base_cov = "RIDAGEYR + C(RIAGENDR) + C(RIDRETH1) + INDFMPIR + C(DMDEDUC2) + BMXBMI + log_URXUCR + C(cycle)"

# ---------- RCS for DEHP metabolites ----------
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
rcs_summary = []
for ax, v in zip(axes, DEHP[:3]):
    lv = f"log_{v}"
    d = df[[lv, "log_HOMA_IR", "wt_exposure_blockA_8yr_placeholder", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]].dropna().copy()
    w = d["wt_exposure_blockA_8yr_placeholder"].astype(float)
    w = w / w.mean()
    fit = smf.wls(f"log_HOMA_IR ~ bs({lv}, df=4, include_intercept=False) + {base_cov}", data=d, weights=w).fit(cov_type="HC1")
    grid = np.linspace(d[lv].quantile(0.01), d[lv].quantile(0.99), 120)
    pred = pd.DataFrame({lv: grid})
    for c in ["RIDAGEYR", "INDFMPIR", "BMXBMI", "log_URXUCR"]:
        pred[c] = np.average(d[c], weights=w)
    for c in ["RIAGENDR", "RIDRETH1", "DMDEDUC2", "cycle"]:
        pred[c] = d[c].mode().iloc[0]
    sf = fit.get_prediction(pred).summary_frame(alpha=0.05)
    ax.plot(grid, sf["mean"], color="#b2182b", lw=2)
    ax.fill_between(grid, sf["mean_ci_lower"], sf["mean_ci_upper"], color="#b2182b", alpha=0.18)
    ax.axhline(sf["mean"].iloc[0], color="grey", lw=0.8, ls="--")
    ax.set_title(v)
    ax.set_xlabel("log exposure")
    if ax is axes[0]:
        ax.set_ylabel("predicted log HOMA-IR")
    # linear term p for comparison
    lin = smf.wls(f"log_HOMA_IR ~ {lv} + {base_cov}", data=d, weights=w).fit(cov_type="HC1")
    rcs_summary.append({"exposure": v, "n": len(d), "linear_beta": lin.params[lv], "linear_p": lin.pvalues[lv]})
fig.suptitle("DEHP metabolite RCS signal check (WLS + HC1; covariates held at weighted mean/mode)", y=1.04)
fig.tight_layout()
fig.savefig(RES / "DEHP_RCS_signal_check.png", dpi=220, bbox_inches="tight")
pd.DataFrame(rcs_summary).to_csv(RES / "DEHP_RCS_linear_summary.csv", index=False, encoding="utf-8-sig")

# ---------- qgcomp signal check ----------
def make_X(data, qvars):
    cov = data[qvars + ["RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]].copy()
    cat = pd.get_dummies(cov[["RIAGENDR", "RIDRETH1", "DMDEDUC2", "cycle"]], drop_first=True, dtype=float)
    X = pd.concat([cov[qvars + ["RIDAGEYR", "INDFMPIR", "BMXBMI", "log_URXUCR"]], cat], axis=1)
    return sm.add_constant(X, has_constant="add")

def qgcomp_fit(data, qvars):
    d = data[qvars + ["log_HOMA_IR", "wt_exposure_blockA_8yr_placeholder", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]].dropna().copy()
    w = d["wt_exposure_blockA_8yr_placeholder"].astype(float)
    w = w / w.mean()
    X = make_X(d, qvars)
    y = d["log_HOMA_IR"].astype(float)
    fit = sm.WLS(y, X, weights=w).fit(cov_type="HC1")
    coef = fit.params[qvars]
    psi = coef.sum()
    pos = coef[coef > 0]
    neg = coef[coef < 0]
    weights = []
    for v in qvars:
        c = coef[v]
        if c > 0:
            wt = c / pos.sum() if pos.sum() != 0 else np.nan
            direction = "positive"
        elif c < 0:
            wt = abs(c) / abs(neg.sum()) if neg.sum() != 0 else np.nan
            direction = "negative"
        else:
            wt = np.nan
            direction = "zero"
        weights.append({"exposure": v.replace("q_", ""), "coef": c, "direction": direction, "weight_within_direction": wt})
    return fit, {"n": len(d), "psi_per_quantile": psi, "se": np.nan, "weights": weights}

def qgcomp_bootstrap(data, qvars, B=80, seed=1):
    rng = np.random.default_rng(seed)
    fit0, res0 = qgcomp_fit(data, qvars)
    boots = []
    n = len(data)
    cols = qvars + ["log_HOMA_IR", "wt_exposure_blockA_8yr_placeholder", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle"]
    complete = data[cols].dropna()
    for b in range(B):
        idx = rng.integers(0, len(complete), len(complete))
        bd = complete.iloc[idx].copy()
        try:
            _, r = qgcomp_fit(bd, qvars)
            boots.append(r["psi_per_quantile"])
        except Exception:
            pass
    boots = np.array(boots)
    if len(boots) > 5:
        res0["se"] = boots.std(ddof=1)
        res0["ci_low"], res0["ci_high"] = np.percentile(boots, [2.5, 97.5])
        res0["boot_n"] = len(boots)
    else:
        res0["se"] = np.nan; res0["ci_low"] = np.nan; res0["ci_high"] = np.nan; res0["boot_n"] = len(boots)
    return res0

qg_rows = []
weight_rows = []
for name, vars_, B in [("DEHP_subset", DEHP, 80), ("PHTHALATE_all", PHTH, 80)]:
    qvars = [f"q_{v}" for v in vars_]
    # ensure all qvars exist
    for v in vars_:
        if f"q_{v}" not in df.columns:
            df[f"q_{v}"] = pd.qcut(df[f"log_{v}"], 4, labels=False, duplicates="drop")
    r = qgcomp_bootstrap(df, qvars, B=B, seed=20261129)
    qg_rows.append({"mixture": name, **{k: r[k] for k in ["n", "psi_per_quantile", "se", "ci_low", "ci_high", "boot_n"]}, "note": "quantile g-computation signal check; bootstrap ignores PSU/strata"})
    for wr in r["weights"]:
        weight_rows.append({"mixture": name, **wr})

qg = pd.DataFrame(qg_rows)
wts = pd.DataFrame(weight_rows)
qg.to_csv(RES / "BlockA_qgcomp_signal_check.csv", index=False, encoding="utf-8-sig")
wts.to_csv(RES / "BlockA_qgcomp_weights_signal_check.csv", index=False, encoding="utf-8-sig")

priority = pd.DataFrame([
    {"exposure": "URXMHH", "priority_rank": 1, "why": "DEHP metabolite; positive signal; consistent with DEHP-IR literature", "network_tox_focus": "DEHP/MEHHP targets; insulin resistance, PI3K-Akt, AGE-RAGE, adipocyte/β-cell"},
    {"exposure": "URXECP", "priority_rank": 2, "why": "DEHP metabolite; positive signal; DEHP burden marker", "network_tox_focus": "DEHP/MECPP targets; PPAR, insulin secretion, inflammation"},
    {"exposure": "URXMOH", "priority_rank": 3, "why": "DEHP metabolite; positive signal", "network_tox_focus": "DEHP/MEOHP targets; oxidative stress and glucose homeostasis"},
    {"exposure": "URXMHP", "priority_rank": 4, "why": "DEHP metabolite; positive but weaker in signal check", "network_tox_focus": "sensitivity/confirmation only"},
    {"exposure": "URXEPB", "priority_rank": 5, "why": "strong inverse phenol/paraben signal; useful negative/directional contrast", "network_tox_focus": "do not over-interpret before survey validation"},
])
priority.to_csv(RES / "priority_exposures_for_network_toxicology.csv", index=False, encoding="utf-8-sig")

print("wrote", RES / "DEHP_RCS_signal_check.png")
print("wrote", RES / "DEHP_RCS_linear_summary.csv")
print("wrote", RES / "BlockA_qgcomp_signal_check.csv")
print("wrote", RES / "BlockA_qgcomp_weights_signal_check.csv")
print("wrote", RES / "priority_exposures_for_network_toxicology.csv")
print(qg.to_string(index=False))
print(wts.sort_values(["mixture", "direction", "weight_within_direction"], ascending=[True, True, False]).to_string(index=False))
