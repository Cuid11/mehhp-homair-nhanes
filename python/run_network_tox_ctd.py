from pathlib import Path
import gzip
import pandas as pd
import requests

CTD = Path("ctd_cache")
OUT = Path("nhanes_matrix_out") / "network_tox"
OUT.mkdir(parents=True, exist_ok=True)
CTD.mkdir(exist_ok=True)

CHEM_URL = "https://ctdbase.org/reports/CTD_chemicals.tsv.gz"
IXN_URL = "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz"
CHEM = CTD / "CTD_chemicals.tsv.gz"
IXN = CTD / "CTD_chem_gene_ixns.tsv.gz"

PATTERNS = [
    "bis(2-ethylhexyl) phthalate", "di(2-ethylhexyl) phthalate", "diethylhexyl phthalate", "dehp",
    "mono-(2-ethyl-5-hydroxyhexyl)", "mono(2-ethyl-5-hydroxyhexyl)", "mehhp",
    "mono-(2-ethyl-5-carboxypentyl)", "mono(2-ethyl-5-carboxypentyl)", "mecpp",
    "mono-(2-ethyl-5-oxohexyl)", "mono(2-ethyl-5-oxohexyl)", "meohp",
    "mono-(2-ethylhexyl) phthalate", "mono(2-ethylhexyl) phthalate", "mehp",
]
SEED_DEHP_IR = ["CASP3", "CTNNB1", "TNF", "ITGB1", "PRKCA", "ACE2", "EGFR", "NCOR2"]

CHEM_COLS = ["ChemicalName", "ChemicalID", "CasRN", "Definition", "ParentIDs", "TreeNumbers", "ParentTreeNumbers", "Synonyms", "DrugBankIDs"]
IXN_COLS = ["ChemicalName", "ChemicalID", "CasRN", "GeneSymbol", "GeneID", "GeneForms", "Organism", "OrganismID", "Interaction", "InteractionActions", "PubMedIDs"]


def download(url, path):
    if path.exists() and path.stat().st_size > 0:
        return
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    path.write_bytes(r.content)


def read_ctd(path, cols):
    # CTD report files are tab-separated; comment lines begin with '#'. Some exports include a header row.
    try:
        df = pd.read_csv(path, sep="\t", comment="#", dtype=str, low_memory=False)
        if "ChemicalID" not in df.columns:
            raise ValueError("no header")
        return df
    except Exception:
        return pd.read_csv(path, sep="\t", comment="#", header=None, names=cols, dtype=str, low_memory=False)


def main():
    download(CHEM_URL, CHEM)
    chem = read_ctd(CHEM, CHEM_COLS)
    for c in ["ChemicalName", "Synonyms", "CasRN", "ChemicalID"]:
        if c not in chem.columns:
            chem[c] = ""
    text = (chem["ChemicalName"].fillna("") + " | " + chem["Synonyms"].fillna("") + " | " + chem["CasRN"].fillna("")).str.lower()
    mask = pd.Series(False, index=chem.index)
    for p in PATTERNS:
        mask |= text.str.contains(p, regex=False)
    matched = chem[mask].copy()
    matched.to_csv(OUT / "CTD_matched_DEHP_metabolite_chemicals.csv", index=False, encoding="utf-8-sig")
    ids = set(matched["ChemicalID"].dropna())
    print("matched chemicals:", len(matched), "ids:", sorted(list(ids))[:20])

    if not IXN.exists():
        print("CTD interaction file not present; download later if needed:", IXN_URL)
        return
    ixn = read_ctd(IXN, IXN_COLS)
    for c in IXN_COLS:
        if c not in ixn.columns:
            ixn[c] = ""
    sub = ixn[ixn["ChemicalID"].isin(ids)].copy()
    if "OrganismID" in sub.columns:
        hs = sub[sub["OrganismID"].isin(["9606", ""])].copy()
        if len(hs) > 0:
            sub = hs
    sub.to_csv(OUT / "CTD_DEHP_metabolite_gene_interactions_raw.csv", index=False, encoding="utf-8-sig")

    def nunique(s):
        return s.dropna().replace("", pd.NA).dropna().nunique()
    agg = (
        sub.assign(GeneSymbol=sub["GeneSymbol"].str.upper())
        .groupby("GeneSymbol")
        .agg(
            n_chemicals=("ChemicalID", nunique),
            n_interactions=("Interaction", "size"),
            n_pubmed=("PubMedIDs", lambda s: sum(len(str(x).split("|")) for x in s if str(x) not in {"", "nan"})),
            chemicals=("ChemicalName", lambda s: "; ".join(sorted(set(x for x in s if x))[:8])),
            example_actions=("InteractionActions", lambda s: "; ".join(sorted(set(x for x in s if x))[:12])),
        )
        .reset_index()
        .sort_values(["n_chemicals", "n_pubmed", "n_interactions"], ascending=False)
    )
    agg["in_Li2025_DEHP_IR_seed"] = agg["GeneSymbol"].isin(SEED_DEHP_IR)
    agg.to_csv(OUT / "CTD_DEHP_metabolite_targets_aggregated.csv", index=False, encoding="utf-8-sig")

    seed = agg[agg["in_Li2025_DEHP_IR_seed"]].copy()
    seed.to_csv(OUT / "CTD_overlap_with_Li2025_DEHP_IR_seed.csv", index=False, encoding="utf-8-sig")
    print("interactions:", len(sub), "genes:", agg.shape[0], "seed overlap:", seed.shape[0])
    print(agg.head(30).to_string(index=False))
    print("wrote outputs in", OUT)


if __name__ == "__main__":
    main()
