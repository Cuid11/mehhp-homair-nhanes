# -*- coding: utf-8 -*-
"""
拔高增补 4/5/6:
  S22  DEHP-only panel ML rerun (directional-cancellation prediction)
  S23  Continuous-outcome ML (log-HOMA-IR regressor, delta R2)
  FigS3 SHAP dependence of MEHHP stratified by obesity
All with the same nested-CV protocol as run_ml_early_ir.py.
"""
import json
import numpy as np
import pandas as pd
import lightgbm as lgb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.model_selection import StratifiedKFold, KFold, RandomizedSearchCV
from sklearn.metrics import roc_auc_score, r2_score

ROOT = Path("nhanes_matrix_out")
SENS = ROOT / "sensitivity"
FIG = Path("figures")
RNG = 20261201

df = pd.read_csv(ROOT / "BlockA_analytic_dataset_v3.csv")
t2 = pd.read_csv(ROOT / "Table2_detection_single_exposure.csv")
t2.columns = [c.lstrip("\ufeff") for c in t2.columns]
codes = t2["code"].tolist() + ["LBXPFOA", "LBXPFOS"]  # 25 + 2 harmonized legacy PFAS = 27
abbr = dict(zip(t2["code"], t2["abbr"]))
abbr.update({"LBXPFOA": "PFOA", "LBXPFOS": "PFOS"})

d = df[df.analysis_core_blockA == 1].copy()
d["y_bin"] = (d["high_HOMA_IR_2_6"] == True).astype(int)
for c in codes:
    d["log_" + c] = np.log(d[c].clip(lower=1e-6))
d["log_ucr"] = np.log(d["URXUCR"].clip(lower=1e-6))
d["sex_m"] = (d["RIAGENDR"] == 1).astype(int)

DEHP = ["URXMHP", "URXMHH", "URXMOH", "URXECP"]  # MEHP, MEHHP, MEOHP, MECPP
dehp_feats = ["log_" + c for c in DEHP]
cov_feats = ["RIDAGEYR", "sex_m", "RIDRETH3", "INDFMPIR", "DMDEDUC2",
             "BMXBMI", "log_ucr", "SDDSRVYR"]
all_feats = cov_feats + ["log_" + c for c in codes]

d = d.dropna(subset=all_feats + ["y_bin", "log_HOMA_IR"]).reset_index(drop=True)
y_bin = d["y_bin"].values
y_con = d["log_HOMA_IR"].values
print(f"n = {len(d)}")

param_dist = {
    "num_leaves": [15, 31, 63],
    "learning_rate": [0.03, 0.05, 0.1],
    "min_child_samples": [20, 50, 100],
    "feature_fraction": [0.7, 0.85, 1.0],
    "lambda_l2": [0.0, 1.0, 5.0],
    "n_estimators": [300, 500, 800],
}


def nested_clf(X, y):
    skf = StratifiedKFold(5, shuffle=True, random_state=RNG)
    oof = np.zeros(len(y))
    for tr, te in skf.split(X, y):
        srch = RandomizedSearchCV(
            lgb.LGBMClassifier(objective="binary", verbosity=-1,
                               random_state=RNG, n_jobs=4),
            param_dist, n_iter=20, cv=3, scoring="roc_auc",
            random_state=RNG, verbose=0)
        srch.fit(X.iloc[tr], y[tr])
        oof[te] = srch.best_estimator_.predict_proba(X.iloc[te])[:, 1]
    return oof


def nested_reg(X, y):
    kf = KFold(5, shuffle=True, random_state=RNG)
    oof = np.zeros(len(y))
    for tr, te in kf.split(X):
        srch = RandomizedSearchCV(
            lgb.LGBMRegressor(objective="regression", verbosity=-1,
                              random_state=RNG, n_jobs=4),
            param_dist, n_iter=20, cv=3, scoring="r2",
            random_state=RNG, verbose=0)
        srch.fit(X.iloc[tr], y[tr])
        oof[te] = srch.best_estimator_.predict(X.iloc[te])
    return oof


def boot_delta(y, oof_a, oof_b, metric, n_boot=2000, strat=True):
    rs = np.random.RandomState(RNG)
    out = []
    for _ in range(n_boot):
        idx = rs.randint(0, len(y), len(y))
        if metric == "auc" and len(np.unique(y[idx])) < 2:
            continue
        out.append((roc_auc_score(y[idx], oof_a[idx]) if metric == "auc"
                    else r2_score(y[idx], oof_a[idx])) -
                   (roc_auc_score(y[idx], oof_b[idx]) if metric == "auc"
                    else r2_score(y[idx], oof_b[idx])))
    return np.percentile(out, [2.5, 97.5])


res = {}

# ---- S22: DEHP-only classifier vs covariates-only ----
print("S22: DEHP-only panel ...")
oof_dehp = nested_clf(d[cov_feats + dehp_feats], y_bin)
oof_base = nested_clf(d[cov_feats], y_bin)
auc_dehp = roc_auc_score(y_bin, oof_dehp)
auc_base = roc_auc_score(y_bin, oof_base)
ci_dehp = boot_delta(y_bin, oof_dehp, oof_base, "auc")
res["S22"] = {"auc_dehp": auc_dehp, "auc_base": auc_base,
              "delta": auc_dehp - auc_base, "delta_ci": ci_dehp.tolist()}
print(f"  DEHP-only AUC = {auc_dehp:.4f}, base = {auc_base:.4f}, "
      f"delta = {auc_dehp-auc_base:+.4f} ({ci_dehp[0]:+.4f} to {ci_dehp[1]:+.4f})")

# full-panel reference from the earlier run (same protocol)
summ = json.load(open(SENS / "ml_early_ir_summary.json"))
res["S22"]["full_panel_delta"] = summ["delta_auc"]
res["S22"]["full_panel_delta_ci"] = summ["delta_auc_ci"]

# ---- S23: continuous outcome regressors ----
print("S23: continuous outcome ...")
oof_full_c = nested_reg(d[all_feats], y_con)
oof_base_c = nested_reg(d[cov_feats], y_con)
r2_full = r2_score(y_con, oof_full_c)
r2_base = r2_score(y_con, oof_base_c)
ci_r2 = boot_delta(y_con, oof_full_c, oof_base_c, "r2", strat=False)
res["S23"] = {"r2_full": r2_full, "r2_base": r2_base,
              "delta_r2": r2_full - r2_base, "delta_r2_ci": ci_r2.tolist()}
print(f"  R2 full = {r2_full:.4f}, base = {r2_base:.4f}, "
      f"delta = {r2_full-r2_base:+.4f} ({ci_r2[0]:+.4f} to {ci_r2[1]:+.4f})")

# also DEHP-only regressor
oof_dehp_c = nested_reg(d[cov_feats + dehp_feats], y_con)
r2_dehp = r2_score(y_con, oof_dehp_c)
ci_r2d = boot_delta(y_con, oof_dehp_c, oof_base_c, "r2", strat=False)
res["S23"]["r2_dehp"] = r2_dehp
res["S23"]["delta_r2_dehp"] = r2_dehp - r2_base
res["S23"]["delta_r2_dehp_ci"] = ci_r2d.tolist()
print(f"  R2 DEHP-only = {r2_dehp:.4f}, delta vs base = {r2_dehp-r2_base:+.4f} "
      f"({ci_r2d[0]:+.4f} to {ci_r2d[1]:+.4f})")

# ---- Fig S3: MEHHP SHAP dependence by obesity (refit on full data) ----
print("FigS3: SHAP dependence by obesity ...")
m = lgb.LGBMClassifier(objective="binary", verbosity=-1, random_state=RNG,
                       n_jobs=4, num_leaves=31, learning_rate=0.05,
                       min_child_samples=50, n_estimators=500)
m.fit(d[all_feats], y_bin)
contrib = m.booster_.predict(d[all_feats], pred_contrib=True)
ix = all_feats.index("log_URXMHH")
shap_mehhp = contrib[:, ix]
obese = (d["BMXBMI"] >= 30).values

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
ax = axes[0]
ax.scatter(d.loc[~obese, "log_URXMHH"], shap_mehhp[~obese],
           s=6, alpha=0.35, color="#2980b9", label="Non-obese (BMI < 30)")
ax.scatter(d.loc[obese, "log_URXMHH"], shap_mehhp[obese],
           s=6, alpha=0.35, color="#c0392b", label="Obese (BMI ≥ 30)")
ax.axhline(0, color="k", lw=0.8)
ax.set_xlabel("log urinary MEHHP (ng/mL)")
ax.set_ylabel("SHAP value for MEHHP")
ax.set_title("A. MEHHP SHAP dependence", fontsize=11)
ax.legend(fontsize=9, markerscale=2)

ax = axes[1]
stats = []
for lbl, msk in [("Non-obese", ~obese), ("Obese", obese)]:
    stats.append((lbl, np.abs(shap_mehhp[msk]).mean(),
                  shap_mehhp[msk].mean(), msk.sum()))
bars = ax.bar([s[0] for s in stats], [s[1] for s in stats],
              color=["#2980b9", "#c0392b"])
ax.set_ylabel("Mean |SHAP| for MEHHP")
ax.set_title("B. MEHHP attribution by obesity stratum", fontsize=11)
for b, s in zip(bars, stats):
    ax.text(b.get_x() + b.get_width() / 2, b.get_height(),
            f"{s[1]:.4f}\n(n={s[3]})", ha="center", va="bottom", fontsize=9)
plt.tight_layout()
fig.savefig(FIG / "FigS3_SHAP_MEHHP_obesity.png", dpi=300)
plt.close(fig)

res["FigS3"] = {"mean_abs_shap_nonobese": stats[0][1],
                "mean_abs_shap_obese": stats[1][1],
                "mean_shap_nonobese": stats[0][2],
                "mean_shap_obese": stats[1][2],
                "n_nonobese": int(stats[0][3]), "n_obese": int(stats[1][3])}
print(f"  mean|SHAP| non-obese = {stats[0][1]:.4f} (n={stats[0][3]}), "
      f"obese = {stats[1][1]:.4f} (n={stats[1][3]})")

json.dump(res, open(SENS / "ml_extensions_summary.json", "w"), indent=2)
print("done ->", SENS / "ml_extensions_summary.json")
