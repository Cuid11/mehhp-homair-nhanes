# -*- coding: utf-8 -*-
"""Build Table S24 markdown: cis-MR second outcome (MAGIC fasting insulin)."""
import pandas as pd
from pathlib import Path

SENS = Path("nhanes_matrix_out/sensitivity")
fi = pd.read_csv(SENS / "TableS24_cisMR_MAGIC_FI.csv")

L = []
A = L.append
A("**Table S24. Target-level cis-MR screen against a second outcome: fasting insulin "
  "(MAGIC, European ancestry; single-instrument Wald ratios)**")
A("")
A("Same 16 lead cis-eQTL instruments as Table S17 (one lead variant, an insertion, is absent from "
  "the SNP-only MAGIC release), matched by rsID and harmonized to the eQTL effect allele. "
  "Outcome: MAGIC consortium European-ancestry fasting-insulin genome-wide summary statistics "
  "(harmonized release). Benjamini\u2013Hochberg FDR across the 16 tests.")
A("")
A("| Gene | Tissue | \u03b2_exposure (eQTL) | \u03b2_outcome (FI) | Wald ratio | P | FDR |")
A("|---|---|---|---|---|---|---|")
for _, r in fi.iterrows():
    tis = "Liver" if "Liver" in r.tissue else "Blood"
    A(f"| {r.gene} | {tis} | {r.beta_exp:+.3f} | {r.beta_out:+.4f} | "
      f"{r.wr_beta:+.4f} | {r.wr_p:.4f} | {r.wr_fdr:.4f} |")
A("")
sig = fi[fi.wr_fdr < 0.05]
A(f"One test survived FDR correction: higher genetically predicted liver NR3C2 expression was "
  f"associated with higher fasting insulin (Wald ratio {sig.iloc[0].wr_beta:+.4f}, "
  f"P={sig.iloc[0].wr_p:.4f}, FDR={sig.iloc[0].wr_fdr:.4f}); this signal did not extend to "
  "type 2 diabetes in FinnGen (OR 0.99, P=0.83), suggesting a glycemia-proximal rather than "
  "disease-level effect. The four instruments significant for type 2 diabetes (NR4A2, NR1H3 "
  "blood and liver, TGFB1) showed no significant association with fasting insulin "
  "(all FDR > 0.7) \u2014 consistent with cis-MR instruments capturing long-term disease "
  "liability rather than steady-state insulin levels.")

(SENS / "TableS24_cisMR_MAGIC_FI.md").write_text("\n".join(L), encoding="utf-8")
print("wrote TableS24")
