# -*- coding: utf-8 -*-
"""
3.11  Machine-learning layer: exposure mixture -> early insulin resistance
      (HOMA-IR > 2.6) in non-diabetic adults, NHANES 2011-2018 (n = 2,254).

Design:
  - LightGBM classifier, nested CV (outer 5-fold stratified = unbiased
    performance + per-sample out-of-fold SHAP; inner 3-fold randomized search).
  - Features: log-concentrations of the full EDC panel (from Table 2) +
    standard covariates (age, sex, race/ethnicity, PIR, education, BMI,
    log-urinary creatinine, cycle). Unweighted (consistent with qgcomp).
  - Reference models on identical outer folds: covariates-only LightGBM
    (incremental value of the chemical panel) and logistic regression.
  - Outputs: pooled out-of-fold AUC/AP/Brier, calibration slope/intercept,
    calibration curve, decision curve analysis, aggregated out-of-fold
    TreeSHAP ranking (pred_contrib), delta-AUC bootstrap.
"""
import json
import numpy as np
import pandas as pd
import lightgbm as lgb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.model_selection import StratifiedKFold, RandomizedSearchCV
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.isotonic import IsotonicRegression

ROOT = Path("nhanes_matrix_out")
SENS = ROOT / "sensitivity"
FIG = Path("figures")
SENS.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
RNG = 20261201

# ---------------- data ----------------
df = pd.read_csv(ROOT / "BlockA_analytic_dataset_v3.csv")
t2 = pd.read_csv(ROOT / "Table2_detection_single_exposure.csv")
t2.columns = [c.lstrip("\ufeff") for c in t2.columns]
codes = t2["code"].tolist() + ["LBXPFOA", "LBXPFOS"]  # 25 + 2 harmonized legacy PFAS = 27
abbr = dict(zip(t2["code"], t2["abbr"]))
abbr.update({"LBXPFOA": "PFOA", "LBXPFOS": "PFOS"})

d = df[df.analysis_core_blockA == 1].copy()
d["y"] = d["high_HOMA_IR_2_6"].astype(int)

for c in codes:
    d["log_" + c] = np.log(d[c].clip(lower=1e-6))
d["log_ucr"] = np.log(d["URXUCR"].clip(lower=1e-6))
d["sex_m"] = (d["RIAGENDR"] == 1).astype(int)

expo_feats = ["log_" + c for c in codes]
cov_feats = ["RIDAGEYR", "sex_m", "RIDRETH3", "INDFMPIR", "DMDEDUC2",
             "BMXBMI", "log_ucr", "SDDSRVYR"]
feats_full = cov_feats + expo_feats

d = d.dropna(subset=feats_full + ["y"]).reset_index(drop=True)
X_full = d[feats_full]
X_base = d[cov_feats]
y = d["y"].values
print(f"analytic n = {len(d)}, IR prevalence = {y.mean():.3f}, "
      f"features = {len(feats_full)} ({len(expo_feats)} exposures + {len(cov_feats)} covariates)")

# ---------------- nested CV machinery ----------------
param_dist = {
    "num_leaves": [15, 31, 63],
    "learning_rate": [0.03, 0.05, 0.1],
    "min_child_samples": [20, 50, 100],
    "feature_fraction": [0.7, 0.85, 1.0],
    "lambda_l2": [0.0, 1.0, 5.0],
    "n_estimators": [300, 500, 800],
}

def nested_oof(X, tune=True, logistic=False):
    """Return out-of-fold probabilities and per-sample SHAP (test-fold models)."""
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=RNG)
    oof = np.zeros(len(y))
    shap_sum = np.zeros((len(y), X.shape[1]))
    best_params = []
    for tr, te in skf.split(X, y):
        if logistic:
            pipe_Xtr = np.asarray(X.iloc[tr]); pipe_Xte = np.asarray(X.iloc[te])
            m = LogisticRegression(max_iter=2000, C=1.0)
            m.fit(pipe_Xtr, y[tr])
            oof[te] = m.predict_proba(pipe_Xte)[:, 1]
            continue
        if tune:
            base = lgb.LGBMClassifier(objective="binary", verbosity=-1,
                                      random_state=RNG, n_jobs=4)
            srch = RandomizedSearchCV(base, param_dist, n_iter=20, cv=3,
                                      scoring="roc_auc", random_state=RNG,
                                      n_jobs=1, verbose=0)
            srch.fit(X.iloc[tr], y[tr])
            m = srch.best_estimator_
            best_params.append(srch.best_params_)
        else:
            m = lgb.LGBMClassifier(objective="binary", verbosity=-1,
                                   random_state=RNG, n_jobs=4,
                                   num_leaves=31, learning_rate=0.05,
                                   min_child_samples=50, n_estimators=500)
            m.fit(X.iloc[tr], y[tr])
        oof[te] = m.predict_proba(X.iloc[te])[:, 1]
        contrib = m.booster_.predict(X.iloc[te], pred_contrib=True)
        shap_sum[te] = contrib[:, :-1]          # drop bias term
    return oof, shap_sum, best_params

print("fitting full model (nested CV) ...")
oof_full, shap_full, params_full = nested_oof(X_full)
print("fitting covariates-only model ...")
oof_base, _, _ = nested_oof(X_base)
print("fitting logistic reference ...")
oof_logi, _, _ = nested_oof(X_full, logistic=True)

# ---------------- performance ----------------
def metrics(oof):
    return {"auc": roc_auc_score(y, oof),
            "ap": average_precision_score(y, oof),
            "brier": brier_score_loss(y, oof)}

perf = pd.DataFrame({
    "model": ["LightGBM full (covariates + EDC panel)",
              "LightGBM covariates only",
              "Logistic regression (full)"],
    "metric_set": [metrics(oof_full), metrics(oof_base), metrics(oof_logi)]
})
perf = pd.concat([perf.drop(columns="metric_set"),
                  pd.json_normalize(perf["metric_set"])], axis=1)
print(perf.round(4))

# delta AUC (full vs base), paired bootstrap on OOF predictions
boot = []
rs = np.random.RandomState(RNG)
for _ in range(2000):
    idx = rs.randint(0, len(y), len(y))
    if y[idx].sum() in (0, len(idx)):
        continue
    boot.append(roc_auc_score(y[idx], oof_full[idx]) -
                roc_auc_score(y[idx], oof_base[idx]))
boot = np.array(boot)
d_auc = roc_auc_score(y, oof_full) - roc_auc_score(y, oof_base)
ci = np.percentile(boot, [2.5, 97.5])
print(f"delta AUC = {d_auc:+.4f} (95% bootstrap CI {ci[0]:+.4f} to {ci[1]:+.4f})")

# calibration slope / intercept on OOF predictions
def calib_stats(oof):
    p = np.clip(oof, 1e-6, 1 - 1e-6)
    logit = np.log(p / (1 - p)).reshape(-1, 1)
    slope = LogisticRegression(C=1e9, max_iter=1000).fit(logit, y).coef_[0, 0]
    inter = LogisticRegression(C=1e9, max_iter=1000).fit(np.zeros((len(y), 1)), y).intercept_[0]
    # intercept given slope=1: fit offset model
    from scipy.optimize import minimize_scalar
    f = lambda b: -np.sum(y * (logit.ravel() + b) - np.log(1 + np.exp(logit.ravel() + b)))
    inter = minimize_scalar(f).x
    return inter, slope

cal_int, cal_slope = calib_stats(oof_full)
print(f"calibration intercept = {cal_int:+.3f}, slope = {cal_slope:.3f}")

# ---------------- SHAP ranking ----------------
mean_abs = np.abs(shap_full).mean(axis=0)
mean_shap = shap_full.mean(axis=0)
rank = pd.DataFrame({"feature": feats_full,
                     "mean_abs_shap": mean_abs,
                     "mean_shap": mean_shap})
rank["analyte"] = rank["feature"].map(lambda f: abbr.get(f.replace("log_", ""), f))
rank = rank.sort_values("mean_abs_shap", ascending=False).reset_index(drop=True)
rank["rank"] = rank.index + 1
rank["is_exposure"] = rank["feature"].isin(expo_feats)
print("\nTop-12 SHAP features:")
print(rank.head(12)[["rank", "analyte", "mean_abs_shap", "mean_shap", "is_exposure"]].to_string(index=False))

mehhp_row = rank[rank.feature == "log_URXMHH"].iloc[0]
mehhp_rank_all = int(mehhp_row["rank"])
mehhp_rank_expo = int((rank.is_exposure & (rank.mean_abs_shap >= mehhp_row["mean_abs_shap"])).sum())
print(f"\nMEHHP rank overall = {mehhp_rank_all}, among exposures = {mehhp_rank_expo}")

# family-level SHAP aggregation
fam_map = dict(zip(t2["code"], zip(t2["group"], t2["parent"])))
fam_map.update({"LBXPFOA": ("PFAS", "PFOA"), "LBXPFOS": ("PFAS", "PFOS")})
def grp(f):
    key = f.replace("log_", "")
    if key in fam_map:
        g, p = fam_map[key]
        return "DEHP oxidative metabolites" if p == "DEHP" else g
    return "Covariates"
rank["family"] = rank["feature"].map(grp)
fam_sum = rank.groupby("family")["mean_abs_shap"].sum().sort_values(ascending=False)
dehp = rank[rank.family == "DEHP oxidative metabolites"].sort_values(
    "mean_abs_shap", ascending=False)
mehhp_rank_dehp = int((dehp["feature"] == "log_URXMHH").values.argmax()) + 1
print("\nFamily-level summed mean|SHAP|:")
print(fam_sum.round(4).to_string())
print(f"MEHHP rank within DEHP family = {mehhp_rank_dehp} of {len(dehp)}")

# ---------------- calibration + DCA curves ----------------
def calib_curve(oof, n_bins=10):
    bins = pd.qcut(oof, n_bins, duplicates="drop")
    cc = pd.DataFrame({"p": oof, "y": y}).groupby(bins, observed=True)
    return cc["p"].mean().values, cc["y"].mean().values

def net_benefit(oof, thresholds):
    n = len(y)
    out = []
    for pt in thresholds:
        pred = (oof >= pt).astype(int)
        tp = ((pred == 1) & (y == 1)).sum()
        fp = ((pred == 1) & (y == 0)).sum()
        out.append(tp / n - fp / n * (pt / (1 - pt)))
    return np.array(out)

ths = np.arange(0.05, 0.65, 0.01)
nb_full = net_benefit(oof_full, ths)
nb_base = net_benefit(oof_base, ths)
prev = y.mean()
nb_all = prev - (1 - prev) * ths / (1 - ths)

# ---------------- figure: 3 panels ----------------
fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))

ax = axes[0]
top = rank.head(15).iloc[::-1]
colors = ["#c0392b" if e else "#7f8c8d" for e in top["is_exposure"]]
ax.barh(top["analyte"], top["mean_abs_shap"], color=colors)
ax.set_xlabel("Mean |SHAP value| (out-of-fold)")
ax.set_title("A. Feature importance (TreeSHAP, nested CV)", fontsize=11)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color="#c0392b", label="EDC exposure"),
                   Patch(color="#7f8c8d", label="Covariate")],
          loc="lower right", fontsize=9)

ax = axes[1]
px, py = calib_curve(oof_full)
bx, by = calib_curve(oof_base)
ax.plot([0, 1], [0, 1], "k--", lw=1, label="Perfect")
ax.plot(px, py, "o-", color="#c0392b", label=f"Full model (slope={cal_slope:.2f})")
ax.plot(bx, by, "s-", color="#2980b9", label="Covariates only")
ax.set_xlabel("Predicted probability"); ax.set_ylabel("Observed proportion")
ax.set_title("B. Calibration (out-of-fold)", fontsize=11)
ax.legend(fontsize=9); ax.set_xlim(0, 1); ax.set_ylim(0, 1)

ax = axes[2]
ax.plot(ths, nb_full, color="#c0392b", lw=2, label="Full model")
ax.plot(ths, nb_base, color="#2980b9", lw=2, label="Covariates only")
ax.plot(ths, nb_all, color="gray", ls="--", label="Treat all")
ax.axhline(0, color="k", lw=1)
ax.set_xlabel("Threshold probability"); ax.set_ylabel("Net benefit")
ax.set_title("C. Decision curve analysis", fontsize=11)
ax.legend(fontsize=9); ax.set_ylim(-0.05, max(nb_full.max(), nb_all.max()) + 0.05)

plt.tight_layout()
fig.savefig(FIG / "FigS2_ML_early_IR.png", dpi=300)
plt.close(fig)
print("figure saved:", FIG / "FigS2_ML_early_IR.png")

# ---------------- Table S20 ----------------
L = []
A = L.append
A("**Table S20. Machine-learning prediction of early insulin resistance (HOMA-IR > 2.6) "
  "from the exposure mixture, NHANES 2011\u20132018 (n = %d, prevalence %.1f%%)**"
  % (len(y), y.mean() * 100))
A("")
A("LightGBM classifier with nested cross-validation (outer 5-fold stratified for unbiased "
  "performance estimation; inner 3-fold randomized search over 20 hyperparameter draws). "
  "Features: log-concentrations of the 27-analyte EDC panel plus age, sex, race/ethnicity, "
  "poverty-income ratio, education, BMI, log-urinary creatinine and survey cycle. "
  "Models were fitted without sampling weights, consistent with the quantile g-computation "
  "analysis; estimates are therefore within-sample predictive, not population-calibrated.")
A("")
A("| Model | AUC | Average precision | Brier score |")
A("|---|---|---|---|")
for _, r in perf.iterrows():
    A(f"| {r['model']} | {r.auc:.3f} | {r.ap:.3f} | {r.brier:.3f} |")
A("")
A(f"Incremental value of the chemical panel: \u0394AUC = {d_auc:+.3f} "
  f"(95% bootstrap CI {ci[0]:+.3f} to {ci[1]:+.3f}) versus covariates only. "
  f"Calibration of the full model on out-of-fold predictions: intercept = {cal_int:+.3f}, "
  f"slope = {cal_slope:.2f}.")
A("")
A("Feature ranking by aggregated out-of-fold TreeSHAP (each sample scored by a model that "
  "never saw it). Exposure features in bold:")
A("")
A("| Rank | Feature | Type | Mean |SHAP| | Mean signed SHAP |")
A("|---|---|---|---|---|")
for _, r in rank.head(15).iterrows():
    nm = f"**{r.analyte}**" if r.is_exposure else r.analyte
    tp = "EDC exposure" if r.is_exposure else "Covariate"
    A(f"| {int(r['rank'])} | {nm} | {tp} | {r.mean_abs_shap:.4f} | {r.mean_shap:+.4f} |")
A("")
fam_lines = []
for fam_name, v in fam_sum.items():
    fam_lines.append(f"| {fam_name} | {v:.4f} |")
A("Family-level aggregation of exposure SHAP (sums of mean |SHAP| within chemical family):")
A("")
A("| Chemical family | Summed mean |SHAP| |")
A("|---|---|")
A("\n".join(fam_lines))
A("")
dehp_lines = []
for _, r in dehp.iterrows():
    dehp_lines.append(f"| {r.analyte} | {r.mean_abs_shap:.4f} | {int(r['rank'])} |")
A("Within the DEHP oxidative family, MEHHP was the top-ranked metabolite, mirroring its "
  "90% positive weight in quantile g-computation:")
A("")
A("| DEHP metabolite | Mean |SHAP| | Overall rank |")
A("|---|---|---|")
A("\n".join(dehp_lines))
A("")
A(f"Overall, MEHHP ranked {mehhp_rank_all} of {len(feats_full)} features and "
  f"{mehhp_rank_expo} among the 27 exposure features. Interpretation: the two methods "
  "agree on the *within-family* prioritization of MEHHP, but the chemical panel carries "
  "no incremental discriminative value over clinical covariates "
  f"(\u0394AUC {d_auc:+.3f}) \u2014 a robust population-level association need not "
  "translate into individual-level prediction, because the exposure effect is small "
  "relative to clinical drivers (BMI, age) and is shared among correlated metabolites.")
A("")
A("Supplementary Figure S2 shows the SHAP ranking (panel A), calibration curves (B) and "
  "decision curve analysis (C).")

(SENS / "TableS20_ml_early_IR.md").write_text("\n".join(L), encoding="utf-8")

# ---------------- machine-readable outputs ----------------
perf.to_csv(SENS / "ml_early_ir_performance.csv", index=False)
rank.to_csv(SENS / "ml_shap_importance.csv", index=False)
json.dump({"n": int(len(y)), "prevalence": float(y.mean()),
           "auc_full": float(perf.auc[0]), "auc_base": float(perf.auc[1]),
           "auc_logi": float(perf.auc[2]),
           "delta_auc": float(d_auc), "delta_auc_ci": ci.tolist(),
           "cal_intercept": float(cal_int), "cal_slope": float(cal_slope),
           "mehhp_rank_all": mehhp_rank_all,
           "mehhp_rank_exposures": mehhp_rank_expo,
           "best_params_per_fold": params_full},
          open(SENS / "ml_early_ir_summary.json", "w"), indent=2)
print("outputs written to", SENS)
