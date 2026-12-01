# Table 1 完整版补丁：连续变量 overall/group mean + SD（svyvar），分类 overall 比例
suppressPackageStartupMessages({library(tidyverse); library(survey)})
options(survey.lonely.psu = "adjust")

df <- readr::read_csv("nhanes_matrix_out/BlockA_analytic_dataset_v2.csv",
                      show_col_types = FALSE) %>%
  filter(analysis_core_blockA == TRUE) %>%
  mutate(cycle = factor(cycle), RIAGENDR = factor(RIAGENDR),
         RIDRETH3 = factor(RIDRETH3), DMDEDUC2 = factor(DMDEDUC2),
         smoking_status = factor(smoking_status, levels = 0:2,
                                 labels = c("never", "former", "current")),
         current_drinker = factor(current_drinker), pa_active = factor(pa_active))
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder, nest = TRUE, data = df)
des_hi <- subset(des, !is.na(high_HOMA_IR_2_6))

tab1_vars <- c("RIDAGEYR", "INDFMPIR", "BMXBMI", "BMXWAIST", "URXUCR",
               "fasting_glucose_mgdl", "fasting_insulin_uuml", "HOMA_IR",
               "sedentary_min", "drinks_per_day")

cont <- bind_rows(lapply(tab1_vars, function(v) {
  f <- as.formula(paste0("~", v))
  o_mean <- svymean(f, des, na.rm = TRUE)[1]
  o_sd <- sqrt(svyvar(f, des, na.rm = TRUE)[1])
  g <- svyby(f, ~high_HOMA_IR_2_6, des_hi, svymean, na.rm = TRUE)
  gs <- svyby(f, ~high_HOMA_IR_2_6, des_hi, svyvar, na.rm = TRUE)
  fit <- tryCatch(svyglm(as.formula(paste(v, "~ high_HOMA_IR_2_6")), design = des_hi),
                  error = function(e) NULL)
  tibble(variable = v,
         overall_mean = o_mean, overall_sd = o_sd,
         group0_mean = g[1, 2], group0_sd = sqrt(gs[1, 2]),
         group1_mean = g[2, 2], group1_sd = sqrt(gs[2, 2]),
         p_value = if (is.null(fit)) NA_real_ else summary(fit)$coefficients[2, 4])
}))
write_csv(cont, "nhanes_matrix_out/blockA_results_final/Table1_continuous_full.csv")

cat_vars <- c("RIAGENDR", "RIDRETH3", "DMDEDUC2", "smoking_status", "current_drinker", "pa_active")
catres <- bind_rows(lapply(cat_vars, function(v) {
  f <- as.formula(paste0("~", v))
  o <- svymean(f, des, na.rm = TRUE)
  p <- svyby(f, ~high_HOMA_IR_2_6, des_hi, svymean, na.rm = TRUE, keep.var = FALSE)
  lev_cols <- setdiff(names(p), "high_HOMA_IR_2_6")
  mean_names <- sub("^statistic\\.", "", lev_cols)   # svyby 列名带 statistic. 前缀，svymean 向量名不带
  levs <- sub(paste0("^", v), "", mean_names)
  pv <- tryCatch(svychisq(as.formula(paste0("~", v, " + high_HOMA_IR_2_6")),
                          des_hi, statistic = "Chisq")$p.value, error = function(e) NA_real_)
  tibble(variable = v, value = levs,
         overall_prop = as.numeric(o[mean_names]),
         group0_prop = as.numeric(unlist(p[1, lev_cols])),
         group1_prop = as.numeric(unlist(p[2, lev_cols])),
         p_value = as.numeric(pv))
}))
write_csv(catres, "nhanes_matrix_out/blockA_results_final/Table1_categorical_full.csv")
cat("Table1 full done\n")
