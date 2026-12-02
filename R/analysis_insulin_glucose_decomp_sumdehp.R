# Insulin/glucose component decomposition of the DEHP-HOMA-IR association (Table S29)
# and molar-sum SigmaDEHP exposure-index model (Table S30) — revision sprint analyses.
# Design identical to analysis_BlockA_final.R: analysis_core_blockA subset,
# eight-year environmental-subsample weights, strata/PSU, primary covariate set.
# NOTE: pandas-written booleans (True/False) are parsed as character by base read.csv;
# they are normalized explicitly before filtering.

suppressPackageStartupMessages({library(survey); library(dplyr)})

df <- read.csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv", check.names = FALSE)
df$analysis_core_blockA <- tolower(as.character(df$analysis_core_blockA)) %in% c("1", "true")
df$high_HOMA_IR_2_6   <- tolower(as.character(df$high_HOMA_IR_2_6)) %in% c("1", "true")
df <- df %>% filter(analysis_core_blockA) %>%
  mutate(cycle = factor(cycle), RIAGENDR = factor(RIAGENDR),
         RIDRETH3 = factor(RIDRETH3), DMDEDUC2 = factor(DMDEDUC2))

# 对数暴露（与主分析一致）
dehp <- c(URXMHH = "MEHHP", URXMOH = "MEOHP", URXECP = "MECPP", URXMHP = "MEHP")
for (v in names(dehp)) df[[paste0("log_", v)]] <- log(as.numeric(df[[v]]))
df$log_URXUCR <- log(df$URXUCR)

# 结局
df$log_insulin <- log(as.numeric(df$fasting_insulin_uuml))
df$log_glucose <- log(as.numeric(df$fasting_glucose_mgdl))

cov_base <- paste(c("RIDAGEYR", "RIAGENDR", "RIDRETH3", "INDFMPIR", "DMDEDUC2",
                    "BMXBMI", "log_URXUCR", "cycle"), collapse = " + ")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder,
                 nest = TRUE, data = df)

run_one <- function(expo, outcome, design) {
  f <- as.formula(paste(outcome, "~", expo, "+", cov_base))
  fit <- svyglm(f, design = design)
  co <- summary(fit)$coefficients
  b <- co[expo, "Estimate"]; se <- co[expo, "Std. Error"]; p <- co[expo, "Pr(>|t|)"]
  c(beta = b, se = se, lo = b - 1.96 * se, hi = b + 1.96 * se, p = p,
    n = length(fit$residuals))
}

# ---- A. 分解模型 ----
rowsA <- list()
for (v in names(dehp)) {
  expo <- paste0("log_", v)
  r_ins  <- run_one(expo, "log_insulin", des)
  r_glu  <- run_one(expo, "log_glucose", des)
  r_homa <- run_one(expo, "log_HOMA_IR", des)
  rowsA[[dehp[[v]]]] <- tibble(
    metabolite = dehp[[v]],
    beta_insulin = r_ins["beta"], p_insulin = r_ins["p"],
    beta_glucose = r_glu["beta"], p_glucose = r_glu["p"],
    beta_homa    = r_homa["beta"], p_homa = r_homa["p"],
    beta_sum_check = r_ins["beta"] + r_glu["beta"],  # 应≈β_homa
    n = r_ins["n"])
}
tabA <- bind_rows(rowsA)

# BH-FDR（4 个代谢物 × 2 结局，各自族内校正）
tabA$q_insulin <- p.adjust(tabA$p_insulin, method = "BH")
tabA$q_glucose <- p.adjust(tabA$p_glucose, method = "BH")

print(tabA, width = 140)
write.csv(tabA, "nhanes_matrix_out/TableS29_insulin_glucose_decomposition.csv",
          row.names = FALSE)

# ---- B. ΣDEHP 摩尔和 ----
MW <- c(URXMHP = 278.34, URXMHH = 294.34, URXMOH = 292.33, URXECP = 308.37)  # g/mol
# ng/mL = µg/L；nmol/L = µg/L × 1000 / MW
for (v in names(MW)) df[[paste0("nmol_", v)]] <- as.numeric(df[[v]]) * 1000 / MW[v]
df$sumDEHP_nmolL <- rowSums(df[, paste0("nmol_", names(MW))], na.rm = FALSE)
df$log_sumDEHP <- log(df$sumDEHP_nmolL)

des2 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                  weights = ~wt_exposure_blockA_8yr_placeholder,
                  nest = TRUE, data = df)
r_sum <- run_one("log_sumDEHP", "log_HOMA_IR", des2)
tabB <- tibble(
  exposure = "ΣDEHP molar sum (MEHP+MEHHP+MEOHP+MECPP, nmol/L)",
  beta = r_sum["beta"], se = r_sum["se"],
  ci_lo = r_sum["lo"], ci_hi = r_sum["hi"], p = r_sum["p"], n = r_sum["n"])
print(tabB, width = 140)
write.csv(tabB, "nhanes_matrix_out/TableS30_sumDEHP_molar.csv", row.names = FALSE)

# 供手稿引用的关键数
m <- tabA %>% filter(metabolite == "MEHHP")
cat(sprintf("\n== KEY == MEHHP: beta_ins=%.4f (p=%.2e), beta_glu=%.4f (p=%.3f), beta_homa=%.4f; sumDEHP beta=%.4f (95%%CI %.4f to %.4f, p=%.2e)\n",
            m$beta_insulin, m$p_insulin, m$beta_glucose, m$p_glucose, m$beta_homa,
            tabB$beta, tabB$ci_lo, tabB$ci_hi, tabB$p))
