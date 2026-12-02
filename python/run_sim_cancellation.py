# -*- coding: utf-8 -*-
"""
Supplementary Note S34 / Figure S4: toy simulation of directional cancellation and
conditional-weight instability under collinearity (200 replicates per setting).
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

n = 4000
REPS = 200

def qgcomp_linear(Y, Q):
    Qd = np.column_stack([np.digitize(Q[:, j], np.quantile(Q[:, j], [0.25, 0.5, 0.75]))
                          for j in range(Q.shape[1])]).astype(float)
    X = np.column_stack([np.ones(len(Y)), Qd])
    b = np.linalg.lstsq(X, Y, rcond=None)[0][1:]
    return b.sum(), b

def make_data(r12, rng):
    L = np.array([[1, 0, 0, 0],
                  [r12, np.sqrt(1 - r12**2), 0, 0],
                  [0.30, 0.30, np.sqrt(1 - 0.18), 0],
                  [0, 0, 0, 1.0]])
    Z = rng.standard_normal((n, 4)) @ L.T
    Y = 0.05 * Z[:, 0] + 0.04 * Z[:, 1] - 0.06 * Z[:, 2] - 0.04 * Z[:, 3] \
        + rng.standard_normal(n) * 0.35
    return Z, Y

res = {"marg": [[] for _ in range(4)], "idx": [], "all": [], "dehp": []}
for rep in range(REPS):
    rng = np.random.default_rng(1000 + rep)
    Z, Y = make_data(0.95, rng)
    Qd = np.column_stack([np.digitize(Z[:, j], np.quantile(Z[:, j], [0.25, 0.5, 0.75]))
                          for j in range(4)]).astype(float)
    for j in range(4):
        res["marg"][j].append(np.linalg.lstsq(np.column_stack([np.ones(n), Qd[:, j]]), Y, rcond=None)[0][1])
    res["idx"].append(np.linalg.lstsq(np.column_stack([np.ones(n), Qd.mean(axis=1)]), Y, rcond=None)[0][1])
    res["all"].append(qgcomp_linear(Y, Z)[0])
    res["dehp"].append(qgcomp_linear(Y, Z[:, :2])[0])

# B: 条件系数 vs r
rs = [0.0, 0.5, 0.8, 0.9, 0.95, 0.97]
b2_dist = {}
for r in rs:
    vals = []
    for rep in range(REPS):
        rng = np.random.default_rng(5000 + rep)
        Z, Y = make_data(r, rng)
        _, b = qgcomp_linear(Y, Z[:, :2])
        vals.append(b[1])
    b2_dist[r] = np.array(vals)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
ax = axes[0]
labels = ["Marginal\nZ1", "Marginal\nZ2", "Marginal\nZ3", "Marginal\nZ4",
          "Pooled index\n(single score)", "qgcomp\nall four", "qgcomp\nZ1+Z2 only"]
series = [res["marg"][0], res["marg"][1], res["marg"][2], res["marg"][3],
          res["idx"], res["all"], res["dehp"]]
means = [np.mean(s) for s in series]
sds = [np.std(s) for s in series]
colors = ["#2980b9", "#2980b9", "#c0392b", "#c0392b", "#7f8c8d", "#7f8c8d", "#2980b9"]
ax.bar(range(len(means)), means, yerr=sds, color=colors, capsize=3, error_kw=dict(lw=0.8))
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, fontsize=7.5)
ax.set_ylabel("Effect estimate (per quartile)")
ax.set_title("A. Pooled indices attenuate; family-resolved models recover the positive signal", fontsize=10)

ax = axes[1]
data = [b2_dist[r] for r in rs]
bp = ax.boxplot(data, positions=range(len(rs)), widths=0.55, showfliers=False,
                medianprops=dict(color="black", lw=1))
for i, d in enumerate(data):
    ax.scatter(np.full(len(d), i) + np.random.default_rng(7).normal(0, 0.06, len(d)),
               d, s=3, alpha=0.25, color="#c0392b")
frac_neg = [100 * (b2_dist[r] < 0).mean() for r in rs]
lo = min(np.min(d) for d in data)
ax.set_ylim(lo - 0.03, 0.045)
for i, f in enumerate(frac_neg):
    ax.text(i, lo - 0.022, f"{f:.0f}% neg", ha="center", fontsize=7.5, color="#7f8c8d")
ax.axhline(0.04, color="#2980b9", ls="--", lw=1, label="True effect of Z2 (0.04)")
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(range(len(rs))); ax.set_xticklabels([f"{r}" for r in rs], fontsize=8)
ax.set_xlabel("Correlation between Z1 and Z2 (r)")
ax.set_ylabel("Conditional coefficient of Z2")
ax.set_title("B. Conditional weights destabilize under extreme collinearity", fontsize=10)
ax.legend(fontsize=8, loc="lower left")
plt.tight_layout()
fig.savefig("figures/FigS4_directional_cancellation_simulation.png", dpi=300)
fig.savefig("投稿包/figures/FigS4_directional_cancellation_simulation.png", dpi=300)

print("A means:", {l: f"{m:+.3f}±{s:.3f}" for l, m, s in zip(labels, means, sds)})
for r in rs:
    d = b2_dist[r]
    print(f"r={r}: Z2 cond coef mean={d.mean():+.3f}, sd={d.std():.3f}, frac_neg={100*(d<0).mean():.0f}%")
