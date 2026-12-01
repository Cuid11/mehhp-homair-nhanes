#!/usr/bin/env Rscript
# =============================================================================
# E-value sensitivity analysis for unmeasured confounding (Table S21)
# MEHHP -> early insulin resistance (HOMA-IR > 2.6) and log-HOMA-IR (continuous)
# NHANES 2011-2018, n = 2,254 non-diabetic adults
# Method: VanderWeele & Ding (Ann Intern Med 2017); OR->RR via sqrt approx.
# =============================================================================

suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu = "adjust")

d <- read.csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv")
as01 <- function(x) as.integer(x == TRUE | x == "True" | x == 1)
d <- d[as01(d$analysis_core_blockA) == 1, ]
d$y_bin <- as01(d$high_HOMA_IR_2_6)
d$log_MEHHP <- log(d$URXMHH)
d$log_ucr <- log(d$URXUCR)
d$sex <- factor(ifelse(d$RIAGENDR == 1, "Male", "Female"))
d$race <- factor(d$RIDRETH3)
d$edu <- factor(d$DMDEDUC2)
d$cycle <- factor(d$SDDSRVYR)

keep <- complete.cases(d[, c("y_bin", "log_MEHHP", "log_ucr", "RIDAGEYR",
                             "sex", "race", "INDFMPIR", "edu", "BMXBMI",
                             "cycle", "log_HOMA_IR",
                             "wt_exposure_blockA_8yr_placeholder",
                             "SDMVSTRA", "SDMVPSU")])
d <- d[keep, ]
cat("n =", nrow(d), "\n")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder,
                 data = d, nest = TRUE)

covs <- "RIDAGEYR + sex + race + INDFMPIR + edu + BMXBMI + log_ucr + cycle"

## ---- 1. Binary outcome: survey-weighted logistic --------------------------
fit_b <- svyglm(as.formula(paste("y_bin ~ log_MEHHP +", covs)),
                design = des, family = quasibinomial())
co <- summary(fit_b)$coefficients
ci <- confint(fit_b, parm = "log_MEHHP")
or <- exp(co["log_MEHHP", "Estimate"])
or_lo <- exp(ci[1]); or_hi <- exp(ci[2])
cat(sprintf("Binary: OR = %.3f (95%% CI %.3f to %.3f), p = %.4g\n",
            or, or_lo, or_hi, co["log_MEHHP", "Pr(>|t|)"]))

## common outcome (39%) -> convert OR to RR by sqrt approximation
rr <- sqrt(or); rr_lo <- sqrt(or_lo)
evalue <- function(r) r + sqrt(r * (r - 1))
ev_bin <- evalue(rr)
ev_bin_lo <- evalue(rr_lo)
cat(sprintf("RR approx = %.3f (lo %.3f); E-value = %.2f (CI limit %.2f)\n",
            rr, rr_lo, ev_bin, ev_bin_lo))

## ---- 2. Continuous outcome: standardized effect -> RR ---------------------
fit_c <- svyglm(as.formula(paste("log_HOMA_IR ~ log_MEHHP +", covs)),
                design = des)
beta <- summary(fit_c)$coefficients["log_MEHHP", "Estimate"]
se_b <- summary(fit_c)$coefficients["log_MEHHP", "Std. Error"]
sd_x <- stats::sd(d$log_MEHHP)
sd_y <- stats::sd(d$log_HOMA_IR)
d_eff <- beta * sd_x / sd_y              # Cohen's d per 1-SD exposure
d_lo <- (beta - 1.96 * se_b) * sd_x / sd_y
## Chinn (2000): d -> OR ; then sqrt -> RR
or_c <- exp(d_eff * pi / sqrt(3))
or_c_lo <- exp(d_lo * pi / sqrt(3))
rr_c <- sqrt(or_c); rr_c_lo <- sqrt(or_c_lo)
ev_con <- evalue(rr_c)
ev_con_lo <- evalue(rr_c_lo)
cat(sprintf("Continuous: d = %.4f per SD; E-value = %.2f (CI limit %.2f)\n",
            d_eff, ev_con, ev_con_lo))

out <- data.frame(
  analysis = c("Binary (HOMA-IR > 2.6)", "Continuous (log-HOMA-IR)"),
  estimate = c(sprintf("OR %.3f (%.3f to %.3f)", or, or_lo, or_hi),
               sprintf("d %.4f per SD exposure", d_eff)),
  rr_approx = c(rr, rr_c), rr_lower = c(rr_lo, rr_c_lo),
  evalue_point = c(ev_bin, ev_con), evalue_ci = c(ev_bin_lo, ev_con_lo))
write.csv(out, "nhanes_matrix_out/sensitivity/evalue_S21.csv", row.names = FALSE)
print(out)
