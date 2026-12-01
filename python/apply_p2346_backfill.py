# -*- coding: utf-8 -*-
"""Backfill P2/P3/P4/P6 increments into BOTH manuscript copies identically, then diff."""
import sys, io, hashlib

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

FILES = ["投稿包/manuscript_v3_源文件.md", "nhanes_matrix_out/manuscript_draft_v3.md"]

# ---- 1) Methods 2.5: append new validation layers after the GSE293605 sentence ----
METH_ANCHOR = "Note that the organoid exposure compound was MEHP, the upstream hydrolytic precursor of MEHHP, so this layer constitutes supportive rather than confirmatory evidence for MEHHP itself."
METH_ADD = (" A second public dataset, GSE160826 (HepG2 cells ± MEHP with or without M1/M2 macrophage co-culture; human; n=3 per group), "
            "was used for qualitative replication and for quantitative review of its published MEHP-responsive PPAR-pathway gene table. "
            "In-vitro potency of DEHP and MEHP against core targets was retrieved from ChEMBL (quantitative IC50/Ki/AC50/potency endpoints, predominantly Tox21 qHTS confirmatory assays; MEHHP and MECPP have no curated records) and compared with the urinary MEHHP 75th percentile of the present sample (10.8 ng/mL ≈ 38.8 nM; MW 278.34 g/mol) as a margin-of-exposure anchor (Table S16). "
            "Liver cell-type localization of core targets was assessed in the Human Protein Atlas single-cell RNA consensus (10 liver cell types; per-gene nTPM averaged across clusters; one-sided Mann–Whitney enrichment versus all other protein-coding genes, Benjamini–Hochberg correction) (Table S18). "
            "Finally, a target-level genetic check retrieved the lead cis-eQTL of each core gene from GTEx v10 via the eQTL Catalogue (liver, n=261; whole blood, n=800) and computed Wald-ratio estimates against type 2 diabetes (FinnGen R12, 82,878 cases/403,489 controls) with Benjamini–Hochberg correction across 17 gene–tissue tests (Table S17); this is a target-level (gene-expression) Mendelian-randomization screen for prioritization, not an exposure-level MR, and single-instrument estimates cannot exclude horizontal pleiotropy.")

# ---- 2) Results 3.7: append closing paragraph ----
RES_ANCHOR = "indicating that bioactivity enrichment and transcriptional regulation capture complementary evidence layers (Fig. 5D)."
RES_ADD = (" Three further layers bound the plausibility of this network. "
           "First, curated in-vitro potencies of MEHP at PPARγ (7.9–44.7 μM), PPARα (28.2–35.5 μM), PXR (14.1–39.8 μM) and NFE2L2 (54.5–66.8 μM) exceed the urinary MEHHP 75th percentile (≈39 nM) by roughly 200- to 1,400-fold; the most potent curated hit, glucocorticoid-receptor signaling (6.3–112 nM; margin of exposure ≈0.2–3), derives its lowest value from a single confirmatory replicate and warrants caution (Table S16). "
           "Second, core-target expression localized to hepatocytes (median nTPM 15.1 vs 2.9 background, FDR=1.7×10⁻⁴) and Kupffer cells (7.5 vs 3.9, FDR=5.5×10⁻⁴) in the human liver single-cell consensus, with no enrichment in lymphoid compartments (Table S18) — placing the network in the two compartments coupling xenobiotic metabolism to hepatic inflammation. "
           "Third, 16 core genes carried a strong lead cis-eQTL (all F>16); against FinnGen R12 type 2 diabetes, four tests survived FDR correction (Table S17): higher genetically predicted NR4A2 (OR=0.89, 95% CI 0.84–0.95) and NR1H3 via the blood instrument (OR=0.93, 0.89–0.97) were protective, whereas the liver NR1H3 instrument predicted higher risk (OR=1.10, 1.03–1.17), as did liver TGFB1 (OR=1.04, 1.01–1.07) — the tissue-opposite NR1H3 estimates mirroring the metabolite-level directional heterogeneity. "
           "Independent qualitative replication came from MEHP-treated HepG2 cells (GSE160826): all five assayed core nuclear receptors (PPARA, PPARG, PPARD, RXRA, NR1H3) were MEHP-responsive, with macrophage-state-dependent directions (e.g., PPARD +0.26 in M1 vs −2.45 Z-score units in M2 co-culture), and canonical PPAR target genes (ACOX1, CPT1A, PLIN2, FABP4/5, SCD) were co-induced, confirming engagement of the PPAR/RXR/LXR module in a second experimental system.")

# ---- 3) Discussion: append triangulation paragraph after evidence-grading paragraph ----
DISC_ANCHOR = "the organoid layer is supportive but compound-mismatched (MEHP exposure, n=3 per group) (Table 4)."
DISC_ADD = (" Three orthogonal layers further bound the interpretation. "
            "The potency–exposure margin (Table S16) implies that, at typical population exposures, any single-receptor engagement is weak, so the epidemiological association — if causal — most plausibly reflects small concurrent effects across a nuclear-receptor network rather than potent single-target activation. "
            "The hepatocyte/Kupffer localization (Table S18) places this network exactly where xenobiotic handling meets inflammatory signaling. "
            "And the target-level cis-MR screen (Table S17) genetically links NR4A2, NR1H3 and TGFB1 to type 2 diabetes, the tissue-opposite NR1H3 instruments providing a genetic echo of the context-dependent directionality that motivates our within-class framework.")

# ---- 4) Limitations: replace single-dataset sentence + add new caveats ----
LIM_OLD = "Transcriptomic validation was limited to a single public dataset with three replicates per group, and the organoid exposure compound was MEHP (the hydrolytic precursor of MEHHP) rather than MEHHP itself; this layer is therefore supportive, not confirmatory."
LIM_NEW = ("Transcriptomic validation draws on two public datasets — one quantitative (GSE293605 organoids) and one qualitative (GSE160826 HepG2) — each with three replicates per group, and both used MEHP (the hydrolytic precursor of MEHHP) rather than MEHHP itself; these layers are therefore supportive, not confirmatory. "
           "The margin-of-exposure comparison relies on urinary metabolite levels, which underestimate target-tissue dose and ignore protein binding, whereas qHTS potencies come from engineered reporter systems (Table S16). "
           "The cis-MR screen uses single lead instruments and cannot exclude horizontal pleiotropy or linkage confounding; the tissue-opposite NR1H3 estimates should be read as context dependence, not a definitive causal direction (Table S17).")

# ---- 5) Data Availability: extend dataset list ----
DA_OLD = "the transcriptomic validation dataset is available from the Gene Expression Omnibus under accession GSE293605. Compound bioactivity records were retrieved from PubChem BioAssay."
DA_NEW = ("the transcriptomic validation datasets are available from the Gene Expression Omnibus under accessions GSE293605 and GSE160826. "
          "Compound bioactivity records were retrieved from PubChem BioAssay and ChEMBL. "
          "Single-cell expression data were taken from the Human Protein Atlas single-cell consensus; cis-eQTL statistics from GTEx v10 via the eQTL Catalogue (QTD000266, QTD000356); type 2 diabetes summary statistics from FinnGen R12.")

def apply(text):
    n0 = text
    assert METH_ANCHOR in text, "methods anchor missing"
    text = text.replace(METH_ANCHOR, METH_ANCHOR + METH_ADD)
    assert RES_ANCHOR in text, "results anchor missing"
    text = text.replace(RES_ANCHOR, RES_ANCHOR + RES_ADD)
    assert DISC_ANCHOR in text, "discussion anchor missing"
    text = text.replace(DISC_ANCHOR, DISC_ANCHOR + DISC_ADD)
    assert LIM_OLD in text, "limitations anchor missing"
    text = text.replace(LIM_OLD, LIM_NEW)
    assert DA_OLD in text, "data availability anchor missing"
    text = text.replace(DA_OLD, DA_NEW)
    return text, len(text) - len(n0)

hashes = []
for f in FILES:
    t = open(f, encoding="utf-8").read()
    t2, delta = apply(t)
    open(f, "w", encoding="utf-8", newline="\n").write(t2)
    h = hashlib.md5(t2.encode("utf-8")).hexdigest()
    hashes.append(h)
    print(f"{f}: +{delta} chars, md5 {h}")

print("SYNC_OK" if hashes[0] == hashes[1] else "SYNC_MISMATCH")
