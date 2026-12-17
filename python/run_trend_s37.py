# -*- coding: utf-8 -*-
# Table S37: survey-weighted exposure trends across NHANES 2011-2018 (4 cycles)
# Same analytic sample as the paper (analysis_core_blockA, n=2,254)
# Design: weight = coalesce(WTSA2YR_PHTH, WTSB2YR_PHTH)/4; strata SDMVSTRA; PSU SDMVPSU
# Taylor linearization (with-replacement), lonely PSU = "adjust" (same as main pipeline)
import numpy as np, pandas as pd
from scipy import stats

df = pd.read_csv('nhanes_matrix_out/BlockA_analytic_dataset_v3.csv')
d = df[df['analysis_core_blockA'] == True].copy()
d['wt8'] = d['WTSA2YR_PHTH'].fillna(d['WTSB2YR_PHTH']) / 4.0
assert d['wt8'].notna().all() and (d['wt8'] > 0).all()

MW = {'URXMHP': 278.34, 'URXMHH': 294.34, 'URXMOH': 292.33, 'URXECP': 308.37}
for v, mw in MW.items():
    d['nmol_' + v] = d[v] * 1000 / mw
d['sumDEHP'] = d[['nmol_' + v for v in MW]].sum(axis=1, min_count=4)

ANALYTES = [
    ('URXMHH', 'MEHHP'), ('URXMOH', 'MEOHP'), ('URXECP', 'MECPP'), ('URXMHP', 'MEHP'),
    ('URXCNP', 'MCNP'), ('URXMHNC', 'MHNCH'), ('URXMEP', 'MEP'), ('URXMBP', 'MnBP'),
    ('sumDEHP', 'SigmaDEHP_molar'),
]
CYCLES = ['2011-2012', '2013-2014', '2015-2016', '2017-2018']
CNUM = {c: i + 1 for i, c in enumerate(CYCLES)}


def taylor_var(scores, strata, psu):
    """Variance of a sum of scores under with-replacement Taylor linearization.
    scores: (n,) or (n,k) individual-level contributions; aggregates to PSU,
    centers within stratum, multiplies nh/(nh-1). Lonely PSU -> adjust (use overall mean)."""
    S = pd.DataFrame({'s': strata, 'p': psu})
    X = np.asarray(scores)
    if X.ndim == 1:
        X = X[:, None]
    agg = pd.DataFrame(X, columns=[f'u{k}' for k in range(X.shape[1])])
    agg['s'], agg['p'] = S['s'].values, S['p'].values
    psu_sum = agg.groupby(['s', 'p'])[[c for c in agg.columns if c.startswith('u')]].sum()
    V = np.zeros((X.shape[1], X.shape[1]))
    grand = psu_sum.groupby('s').sum().sum()  # not used; keep structure
    for s, sub in psu_sum.groupby('s'):
        nh = len(sub)
        if nh == 1:  # lonely PSU: adjust -> center at overall mean of all PSU sums
            center = psu_sum.mean()
        else:
            center = sub.mean()
        Z = (sub - center).values
        V += (nh / (nh - 1)) * (Z.T @ Z)
    return V


def wmean_design(y, w, strata, psu):
    """Weighted mean with design-based SE (linearization)."""
    sw = w.sum()
    m = (w * y).sum() / sw
    u = w * (y - m) / sw          # linearized contributions of the mean
    V = taylor_var(u, strata, psu)[0, 0]
    return m, np.sqrt(V)


def wreg_design(y, X, w, strata, psu):
    """WLS with design-based sandwich SE. X includes intercept."""
    XtW = X.T * w
    A = XtW @ X
    Ainv = np.linalg.inv(A)
    beta = Ainv @ XtW @ y
    r = y - X @ beta
    U = X * (w * r)[:, None]       # score contributions
    B = taylor_var(U, strata, psu)
    V = Ainv @ B @ Ainv
    return beta, np.sqrt(np.diag(V)), V


rows = []
for var, label in ANALYTES:
    dd = d[['cycle', var, 'wt8', 'SDMVSTRA', 'SDMVPSU']].dropna()
    y_log = np.log(dd[var].values.astype(float))
    w = dd['wt8'].values
    st, ps = dd['SDMVSTRA'].values, dd['SDMVPSU'].values

    gm, gm_lo, gm_hi = [], [], []
    for c in CYCLES:
        idx = (dd['cycle'] == c).values
        m, se = wmean_design(y_log[idx], w[idx], st[idx], ps[idx])
        gm.append(np.exp(m)); gm_lo.append(np.exp(m - 1.96 * se)); gm_hi.append(np.exp(m + 1.96 * se))

    cn = dd['cycle'].map(CNUM).values.astype(float)
    X = np.column_stack([np.ones(len(cn)), cn])
    beta, se, V = wreg_design(y_log, X, w, st, ps)
    n_psu = len(pd.unique(pd.Series(ps.astype(str) + '-' + st.astype(str))))
    n_str = len(pd.unique(st))
    dfree = n_psu - n_str
    t = beta[1] / se[1]
    p = 2 * stats.t.sf(abs(t), dfree)
    pct = (gm[3] / gm[0] - 1) * 100
    rows.append({
        'analyte': label, 'n': len(dd),
        'GM_2011_2012': gm[0], 'GM_2013_2014': gm[1], 'GM_2015_2016': gm[2], 'GM_2017_2018': gm[3],
        'GM_2011_2012_CI': f'{gm_lo[0]:.3f}-{gm_hi[0]:.3f}',
        'GM_2017_2018_CI': f'{gm_lo[3]:.3f}-{gm_hi[3]:.3f}',
        'trend_beta_per_cycle': beta[1], 'trend_se': se[1],
        'trend_ci_lo': beta[1] - 1.96 * se[1], 'trend_ci_hi': beta[1] + 1.96 * se[1],
        'trend_t': t, 'df': dfree, 'trend_p': p,
        'pct_change_first_to_last': pct,
    })

res = pd.DataFrame(rows)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
out = res.copy()
for c in ['GM_2011_2012','GM_2013_2014','GM_2015_2016','GM_2017_2018','trend_beta_per_cycle',
          'trend_se','trend_ci_lo','trend_ci_hi','pct_change_first_to_last']:
    out[c] = out[c].astype(float).round(4)
out['trend_p'] = out['trend_p'].map(lambda x: f'{x:.2e}')
print(out[['analyte','n','GM_2011_2012','GM_2013_2014','GM_2015_2016','GM_2017_2018',
           'trend_beta_per_cycle','trend_ci_lo','trend_ci_hi','trend_p','pct_change_first_to_last']].to_string(index=False))
res.to_csv('nhanes_matrix_out/TableS37_exposure_trends.csv', index=False)
print('\nsaved -> nhanes_matrix_out/TableS37_exposure_trends.csv')

# sanity: compare MEHHP overall weighted GM with any known paper number
dd = d[['URXMHH','wt8','SDMVSTRA','SDMVPSU']].dropna()
m, se = wmean_design(np.log(dd['URXMHH']), dd['wt8'].values, dd['SDMVSTRA'].values, dd['SDMVPSU'].values)
print(f'\nMEHHP overall weighted GM = {np.exp(m):.2f} ng/mL (design df = {dd.SDMVPSU.astype(str).nunique()} PSU approx)')
