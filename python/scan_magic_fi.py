# -*- coding: utf-8 -*-
"""
Scan MAGIC fasting-insulin summary statistics (Build37 harmonised, 1 GB gzip)
for the 17 lead cis-eQTL variants of Table S17, aligned by rsID with
allele-orientation harmonization against the eQTL ALT allele.
Output: nhanes_matrix_out/sensitivity/mr_magic_fi_raw.csv
"""
import gzip
import pandas as pd
from pathlib import Path

SENS = Path("nhanes_matrix_out/sensitivity")
s17 = pd.read_csv(SENS / "TableS17_cisMR_T2D.csv")

# eQTL variant format: chr_pos_ref_alt  ->  effect allele = alt
want = {}
for _, r in s17.iterrows():
    parts = r.variant_eqtl.split("_")
    ref, alt = parts[2], parts[3]
    want[r.rsids] = {"gene": r.gene, "tissue": r.tissue,
                     "variant_eqtl": r.variant_eqtl, "ref": ref, "alt": alt,
                     "beta_exp": r.beta_exp, "se_exp": r.se_exp}
print(f"looking for {len(want)} rsids")

hits = []
with gzip.open("nhanes_cache/MAGIC_fasting_insulin_EUR.h.tsv.gz", "rt") as f:
    header = f.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(header)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        rs = p[ix["hm_rsid"]] or p[ix["variant_id"]]
        if rs in want:
            hits.append(p)
        elif p[ix["variant_id"]] in want:
            hits.append(p)

print(f"matched {len(hits)} lines")
cols = ["hm_variant_id", "hm_rsid", "hm_chrom", "hm_pos", "hm_other_allele",
        "hm_effect_allele", "beta", "standard_error", "p_value",
        "effect_allele_frequency", "variant_id"]
rows = []
for p in hits:
    rec = {c: p[ix[c]] if c in ix else "" for c in cols}
    rows.append(rec)
m = pd.DataFrame(rows)
if m.empty:
    print("NO MATCHES - check rsid columns")
    raise SystemExit(1)

def orient(rec):
    w = want[rec["hm_rsid"] if rec["hm_rsid"] in want else rec["variant_id"]]
    ea, oa = rec["hm_effect_allele"].upper(), rec["hm_other_allele"].upper()
    alt, ref = w["alt"].upper(), w["ref"].upper()
    beta = float(rec["beta"]); se = float(rec["standard_error"])
    if ea == alt and oa == ref:
        aligned = beta          # MAGIC effect allele == eQTL alt
        how = "same"
    elif ea == ref and oa == alt:
        aligned = -beta         # flip
        how = "flipped"
    else:
        aligned = None
        how = f"allele_mismatch({oa}/{ea} vs {ref}/{alt})"
    return pd.Series({"gene": w["gene"], "tissue": w["tissue"],
                      "variant_eqtl": w["variant_eqtl"],
                      "beta_exp": w["beta_exp"], "se_exp": w["se_exp"],
                      "beta_out": aligned, "se_out": se,
                      "pval_out": float(rec["p_value"]),
                      "align": how,
                      "eaf": rec["effect_allele_frequency"]})

out = m.apply(orient, axis=1)
out.to_csv(SENS / "mr_magic_fi_raw.csv", index=False)
print(out[["gene", "tissue", "align", "beta_out", "se_out", "pval_out"]].to_string(index=False))
print("matched genes:", out.gene.nunique(), "of", s17.gene.nunique())
