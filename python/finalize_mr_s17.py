# -*- coding: utf-8 -*-
"""Finalize Table S17: cis-MR Wald-ratio screen, core targets -> FinnGen R12 T2D."""
import pandas as pd, numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests

lv = pd.read_csv('nhanes_matrix_out/sensitivity/mr_liver_lead_eqtl.csv'); lv['tissue'] = 'Liver (GTEx v10, n=261)'
bl = pd.read_csv('nhanes_matrix_out/sensitivity/mr_blood_lead_eqtl.csv'); bl['tissue'] = 'Whole blood (GTEx v10, n=800)'
exp = pd.concat([lv, bl]).drop_duplicates('variant')
exp = exp[exp.p_beta < 0.05].copy()
exp['pvalue'] = exp['pvalue'].astype(float)
exp['beta_exp'] = exp['beta']
exp['se_exp'] = np.abs(exp['beta_exp']) / stats.norm.isf(exp['pvalue'] / 2)
exp['F_stat'] = (exp['beta_exp'] / exp['se_exp']) ** 2
exp = exp[['gene_symbol', 'variant', 'tissue', 'beta_exp', 'se_exp', 'pvalue', 'p_beta', 'F_stat']]

raw = pd.read_csv('nhanes_matrix_out/sensitivity/mr_finngen_t2d_raw.csv')
hits = raw[raw.raw.notna()].copy()
cols = ['chrom', 'pos', 'ref', 'alt', 'rsids', 'nearest_genes', 'pval_gwas', 'mlogp',
        'beta_gwas', 'se_gwas', 'af_alt', 'af_cases', 'af_controls']
hits[cols] = hits['raw'].str.split('\t', expand=True)[list(range(13))]
hits[['pos_e', 'ref_e', 'alt_e']] = hits['variant_eqtl'].apply(lambda v: pd.Series(v.split('_')[1:4]))
exact = hits[(hits['pos'] == hits['pos_e']) & (hits['ref'] == hits['ref_e']) & (hits['alt'] == hits['alt_e'])].copy()

m = exact.merge(exp, left_on=['gene', 'variant_eqtl'], right_on=['gene_symbol', 'variant'])
m['beta_out'] = m['beta_gwas'].astype(float)
m['se_out'] = m['se_gwas'].astype(float)
m['pval_out'] = m['pval_gwas'].astype(float)

m['wr_beta'] = m['beta_out'] / m['beta_exp']
m['wr_se'] = m['se_out'] / m['beta_exp'].abs()
m['wr_p'] = 2 * stats.norm.sf(np.abs(m['wr_beta'] / m['wr_se']))
m['OR'] = np.exp(m['wr_beta'])
m['OR_lo'] = np.exp(m['wr_beta'] - 1.96 * m['wr_se'])
m['OR_hi'] = np.exp(m['wr_beta'] + 1.96 * m['wr_se'])
m['wr_fdr'] = multipletests(m['wr_p'], method='fdr_bh')[1]

out = m[['gene', 'tissue', 'variant_eqtl', 'rsids', 'beta_exp', 'se_exp', 'F_stat', 'p_beta',
         'beta_out', 'se_out', 'pval_out', 'wr_beta', 'wr_se', 'wr_p', 'wr_fdr', 'OR', 'OR_lo', 'OR_hi']]
out = out.sort_values('wr_p')
out.to_csv('nhanes_matrix_out/sensitivity/TableS17_cisMR_T2D.csv', index=False)

pd.set_option('display.width', 250)
print(out[['gene', 'tissue', 'variant_eqtl', 'beta_exp', 'F_stat', 'beta_out',
           'wr_p', 'wr_fdr', 'OR', 'OR_lo', 'OR_hi']].to_string(index=False))
print('\nFDR<0.05:', (out.wr_fdr < 0.05).sum(), 'of', len(out))
print('unique genes:', out.gene.nunique())
