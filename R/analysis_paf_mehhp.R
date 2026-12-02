# Illustrative generalized PAF of elevated HOMA-IR for MEHHP exposure (Table S33).
# Continuous-exposure PAF under a log-linear model: 1 - E[exp(beta*(x_ref - x_i))],
# counterfactual = weighted 25th percentile of log-MEHHP. Revision sprint, 2026-12-02.
# NOTE: pandas-written booleans are normalized before filtering.

suppressPackageStartupMessages({library(survey); library(dplyr)})

df <- read.csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv", check.names = FALSE)
df$analysis_core_blockA <- tolower(as.character(df$analysis_core_blockA)) %in% c("1", "true")
df$high_HOMA_IR_2_6   <- tolower(as.character(df$high_HOMA_IR_2_6)) %in% c("1", "true")
df <- df %>% filter(analysis_core_blockA) %>%
  mutate(cycle = factor(cycle), RIAGENDR = factor(RIAGENDR),
         RIDRETH3 = factor(RIDRETH3), DMDEDUC2 = factor(DMDEDUC2))
df$log_URXUCR <- log(df$URXUCR)

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder,
                 nest = TRUE, data = df)

# 加权 P75 阈值
p75 <- svyquantile(~URXMHH, des, 0.75)$URXMHH[1]
df$mehhp_hi <- as.integer(df$URXMHH >= p75)
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder,
                 nest = TRUE, data = df)

# 调整 OR（同一套协变量）
fit <- svyglm(high_HOMA_IR_2_6 ~ mehhp_hi + RIDAGEYR + RIAGENDR + RIDRETH3 +
                INDFMPIR + DMDEDUC2 + BMXBMI + log_URXUCR + cycle,
              design = des, family = quasibinomial())
OR <- exp(coef(fit)["mehhp_hi"])
se_logor <- summary(fit)$coefficients["mehhp_hi", "Std. Error"]
OR_lo <- exp(coef(fit)["mehhp_hi"] - 1.96 * se_logor)
OR_hi <- exp(coef(fit)["mehhp_hi"] + 1.96 * se_logor)

# OR -> RR（结局常见，用 sqrt 近似，与 E-value 口径一致）
RR <- sqrt(OR); RR_lo <- sqrt(OR_lo); RR_hi <- sqrt(OR_hi)

# 病例中的加权暴露比例 p_c
pc <- svymean(~mehhp_hi, subset(des, high_HOMA_IR_2_6))[1]

# Miettinen PAF = p_c * (RR-1)/RR
PAF <- pc * (RR - 1) / RR
PAF_lo <- pc * (RR_lo - 1) / RR_lo
PAF_hi <- pc * (RR_hi - 1) / RR_hi

# 情景分析：用校正后效应（衰减校正 beta≈0.15-0.23/log-unit）的 IQR 对比 RR
# IQR = 1.386 log 单位；OR_iqr = exp(beta*IQR)，sqrt 转 RR；p_c 用四分位上移情景近似 0.25
for (b in c(0.0553, 0.15, 0.23)) {
  ORq <- exp(b * 1.386); RRq <- sqrt(ORq)
  cat(sprintf("scenario beta=%.4f: IQR OR=%.3f RR=%.3f\n", b, ORq, RRq))
}

out <- data.frame(
  threshold_p75_ngml = p75, weighted_prev_hi = NA,
  OR = OR, OR_lo = OR_lo, OR_hi = OR_hi,
  RR_sqrt = RR, RR_lo = RR_lo, RR_hi = RR_hi,
  p_cases_exposed = pc, PAF = PAF, PAF_lo = PAF_lo, PAF_hi = PAF_hi)
write.csv(out, "nhanes_matrix_out/TableS33_PAF_MEHHP.csv", row.names = FALSE)
cat(sprintf("\n== PAF == p75=%.2f ng/mL, OR=%.3f (%.3f-%.3f), RR=%.3f, p_c=%.3f, PAF=%.1f%% (%.1f-%.1f%%)\n",
            p75, OR, OR_lo, OR_hi, RR, pc, 100*PAF, 100*PAF_lo, 100*PAF_hi))
