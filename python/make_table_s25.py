# -*- coding: utf-8 -*-
"""Generate Table S25: regression-attenuation (ICC) correction of the MEHHP estimate.

Logic
-----
Primary estimate: beta = 0.055 per log-unit MEHHP (95% CI 0.025 to 0.086),
survey-weighted, creatinine-adjusted (manuscript section 3.3).

A single spot urine is an error-prone proxy of habitual exposure. Under the
classical measurement-error model with reliability ratio lambda, the observed
coefficient is attenuated: beta_obs = lambda * beta_true, so the corrected
estimate is beta_true = beta_obs / lambda. For log-transformed biomarkers
measured repeatedly, the intraclass correlation coefficient (ICC) is the
usual estimate of lambda.

Published MEHHP ICCs (pregnancy cohorts, repeat spot urines):
  - Adibi et al. 2008, Environ Health Perspect 116(4):467-473 (PMID 18414628):
    MEHHP ICC = 0.36 (late pregnancy).
  - Cantonwine et al. 2014, Environ Int 62:1-11 (PMID 24161445):
    MEHHP ICC = 0.25 unadjusted / 0.24 specific-gravity-adjusted
    (95% CI 0.14-0.37); SG-adjusted value used here as most comparable to
    our creatinine-adjusted model.

Scenarios: ICC = 0.36 (high), 0.30 (midpoint), 0.24 (low, SG-adjusted).
"""

import os

BETA, LO, HI = 0.055, 0.025, 0.086

SCENARIOS = [
    (0.36, "Adibi 2008 [17], late-pregnancy repeat urines"),
    (0.30, "Midpoint of published range"),
    (0.24, "Cantonwine 2014 [18], SG-adjusted (95% CI 0.14-0.37)"),
]

OUT_DIR = os.path.join("nhanes_matrix_out", "sensitivity")
os.makedirs(OUT_DIR, exist_ok=True)
out = os.path.join(OUT_DIR, "TableS25_attenuation_correction.md")

lines = [
    "# Table S25. Attenuation correction of the MEHHP-HOMA-IR association for single-spot-urine exposure misclassification",
    "",
    "Primary estimate (survey-weighted, creatinine-adjusted): "
    f"beta = {BETA} per log-unit MEHHP (95% CI {LO} to {HI}).",
    "",
    "Under classical non-differential measurement error, beta_observed = lambda x beta_true, "
    "where lambda is the reliability ratio. For log-transformed urinary phthalate metabolites "
    "measured repeatedly, the intraclass correlation coefficient (ICC) is the standard estimate "
    "of lambda; corrected beta = observed beta / ICC, with confidence limits divided likewise.",
    "",
    "| Reliability scenario | Source | ICC | Corrected beta | Corrected 95% CI |",
    "|---|---|---:|---:|---:|",
]
for icc, src in SCENARIOS:
    lines.append(f"| {src} | see below | {icc:.2f} | {BETA/icc:.3f} | {LO/icc:.3f} to {HI/icc:.3f} |")

lines += [
    "",
    "Interpretation: across the published reliability range, the attenuation-corrected "
    "MEHHP coefficient is approximately 0.15-0.23 per log-unit, i.e. the reported "
    "single-spot estimate is conservative. This pattern is expected: random exposure "
    "misclassification biases toward the null and cannot create a spurious positive association.",
    "",
    "Caveats:",
    "- ICCs derive from pregnancy cohorts (Adibi 2008, PMID 18414628; Cantonwine 2014, "
    "PMID 24161445); extrapolation to the general adult non-diabetic population adds "
    "uncertainty, and adult ICCs for DEHP oxidative metabolites are of similar magnitude "
    "in the few available studies.",
    "- The reliability-ratio-equals-ICC equality assumes classical, non-differential error "
    "on the log scale and independent within-person fluctuations; systematic (e.g. "
    "behaviour-linked) error would change the direction of bias unpredictably.",
    "- This is a sensitivity computation, not a re-estimated result; the primary reported "
    "estimate remains the observed beta = 0.055.",
]

with open(out, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("written:", out)
for icc, _ in SCENARIOS:
    print(f"  ICC {icc:.2f} -> beta {BETA/icc:.3f} ({LO/icc:.3f}, {HI/icc:.3f})")
