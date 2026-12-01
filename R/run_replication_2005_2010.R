#!/usr/bin/env Rscript
# =============================================================================
# Independent-cycle replication: NHANES 2005-2010
# MEHHP / DEHP-related metabolites vs log-HOMA-IR (non-diabetic adults >=20y)
# Mirrors the main analysis (NHANES 2011-2018): survey-weighted linear models,
# same exclusion cascade, same covariate set, cycle indicator added.
# =============================================================================

suppressPackageStartupMessages(library(survey))

options(survey.lonely.psu = "adjust")

ds_path <- "nhanes_matrix_out/replication_2005_2010_dataset.csv"
out_dir <- "nhanes_matrix_out/sensitivity"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df <- read.csv(ds_path, stringsAsFactors = FALSE)
cat("Loaded rows:", nrow(df), "\n")

# ---- factors -------------------------------------------------------------
df$sex   <- factor(df$sex,   levels = c("Male", "Female"))
df$race  <- factor(df$race)
df$edu   <- factor(df$edu)
df$cycle <- factor(df$cycle, levels = c("2005-2006", "2007-2008", "2009-2010"))

# drop rows missing anything in the model (weights, covariates, outcome)
model_vars <- c("log_homa_ir", "log_MEHHP", "log_MEOHP", "log_MECPP",
                "log_MCNP", "log_MEP",
                "RIDAGEYR", "sex", "race", "INDFMPIR", "edu",
                "BMXBMI", "log_ucr", "cycle",
                "WTSAF6YR", "SDMVSTRA", "SDMVPSU")
keep <- complete.cases(df[, model_vars]) & df$WTSAF6YR > 0
d <- df[keep, ]
cat("Complete-case n:", nrow(d), "\n")
print(table(d$cycle))

# ---- survey design -------------------------------------------------------
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTSAF6YR,
                 data = d, nest = TRUE)

covariates <- "RIDAGEYR + sex + race + INDFMPIR + edu + BMXBMI + log_ucr + cycle"

exposures <- c("log_MEHHP", "log_MEOHP", "log_MECPP", "log_MCNP", "log_MEP")

run_one <- function(expo) {
  f <- as.formula(paste("log_homa_ir ~", expo, "+", covariates))
  fit <- svyglm(f, design = des)
  co <- summary(fit)$coefficients
  ci <- confint(fit, parm = expo)
  data.frame(
    exposure = expo,
    beta     = co[expo, "Estimate"],
    se       = co[expo, "Std. Error"],
    t        = co[expo, "t value"],
    p        = co[expo, "Pr(>|t|)"],
    ci_low   = ci[1],
    ci_high  = ci[2],
    n        = nrow(d)
  )
}

res <- do.call(rbind, lapply(exposures, run_one))
res$beta_pct <- (exp(res$beta) - 1) * 100  # % change in HOMA-IR per 1-log-unit

cat("\n=== Single-exposure models, NHANES 2005-2010 (n =", nrow(d), ") ===\n")
print(res, digits = 4)

write.csv(res, file.path(out_dir, "replication_2005_2010_results.csv"),
          row.names = FALSE)

# ---- per-cycle MEHHP models (cycle heterogeneity) -------------------------
per_cycle <- do.call(rbind, lapply(levels(d$cycle), function(cc) {
  dd <- subset(des, cycle == cc)
  f <- as.formula(paste("log_homa_ir ~ log_MEHHP +",
                        "RIDAGEYR + sex + race + INDFMPIR + edu + BMXBMI + log_ucr"))
  fit <- svyglm(f, design = dd)
  co <- summary(fit)$coefficients
  ci <- confint(fit, parm = "log_MEHHP")
  data.frame(cycle = cc, beta = co["log_MEHHP", "Estimate"],
             se = co["log_MEHHP", "Std. Error"],
             p = co["log_MEHHP", "Pr(>|t|)"],
             ci_low = ci[1], ci_high = ci[2], n = nrow(dd$variables))
}))
cat("\n=== MEHHP by cycle ===\n")
print(per_cycle, digits = 4)
write.csv(per_cycle, file.path(out_dir, "replication_2005_2010_by_cycle.csv"),
          row.names = FALSE)

# ---- fixed-effect meta-combine with main-period estimate -----------------
# Main analysis anchor (NHANES 2011-2018): MEHHP beta = +0.055
# SE recovered from reported p=0.002 (two-sided, z ~ 3.09) if exact SE unknown;
# here we also re-derive it if a main-results CSV is available.
main_beta <- 0.055
main_se <- NA

# try to recover exact main-period SE from sensitivity table S15 if present
s15 <- list.files(out_dir, pattern = "S15|creatinine", full.names = TRUE)
if (length(s15) > 0) {
  tmp <- tryCatch(read.csv(s15[1], stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(tmp) && all(c("exposure", "beta", "se") %in% tolower(names(tmp)))) {
    nm <- tolower(names(tmp)); names(tmp) <- nm
    hit <- tmp[grepl("MEHHP", tmp$exposure), ]
    if (nrow(hit) > 0) { main_beta <- hit$beta[1]; main_se <- hit$se[1] }
  }
}
if (is.na(main_se)) main_se <- 0.055 / 3.09  # fallback from p=0.002

rep_row <- res[res$exposure == "log_MEHHP", ]
w1 <- 1 / main_se^2
w2 <- 1 / rep_row$se^2
meta_beta <- (w1 * main_beta + w2 * rep_row$beta) / (w1 + w2)
meta_se <- sqrt(1 / (w1 + w2))
meta_z <- meta_beta / meta_se
meta_p <- 2 * pnorm(-abs(meta_z))
q_stat <- w1 * (main_beta - meta_beta)^2 + w2 * (rep_row$beta - meta_beta)^2
q_p <- pchisq(q_stat, df = 1, lower.tail = FALSE)
i2 <- max(0, (q_stat - 1) / q_stat) * 100

meta <- data.frame(
  period = c("2011-2018 (main)", "2005-2010 (replication)", "Fixed-effect pooled"),
  beta = c(main_beta, rep_row$beta, meta_beta),
  se = c(main_se, rep_row$se, meta_se),
  p = c(0.002, rep_row$p, meta_p)
)
cat("\n=== Meta-combination of MEHHP effect ===\n")
print(meta, digits = 4)
cat(sprintf("Heterogeneity: Q = %.3f (p = %.3f), I^2 = %.1f%%\n", q_stat, q_p, i2))
write.csv(meta, file.path(out_dir, "replication_meta_MEHHHP.csv"), row.names = FALSE)

sink(file.path(out_dir, "replication_2005_2010_session.txt"))
cat("Replication run:", format(Sys.time()), "\n")
cat("n =", nrow(d), "\n\n")
print(res, digits = 4)
cat("\n")
print(per_cycle, digits = 4)
cat("\n")
print(meta, digits = 4)
cat(sprintf("\nHeterogeneity: Q = %.3f (p = %.3f), I^2 = %.1f%%\n", q_stat, q_p, i2))
cat("\nSession info:\n")
print(sessionInfo())
sink()

cat("\nDone. Outputs written to", out_dir, "\n")
