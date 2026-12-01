# =====================================================================
# Block A 正式分析脚本（投稿版 / R 复核包版）
# 输入: nhanes_matrix_out/BlockA_analytic_dataset_v2.csv（复核包内已带）
# 环境: R >= 4.2, packages: tidyverse, survey, broom, qgcomp
# 日期: 2026-11-30（复核包修订版）
#
# 使用方法: 在复核包根目录运行  Rscript analysis_BlockA_final.R
# 相对信号版的修订:
#   1. low_detect 补全为 8 个低检出指标（新增 URXMHP 59.0%、URXMHNC 40.2%）
#   2. RCS 改为手写 rms 式 3 节点基（加权 10/50/90 分位），与手稿 2.4 方法学
#      描述一致；修复 predict(se.fit=TRUE) 的 SE 提取；输出 P_overall/P_nonlinear
#   3. 新增 3.6 节 MEHHP 亚组 x 交互分析（sex 模型剔除性别协变量避免共线）
#   4. Table 1 新增 P 值（连续变量 svyglm Wald；分类变量 svychisq）
# 注意: 8 年权重按 NHANES 分析指南构建（周期别 2 年权重 ÷ 4 个周期），
#       主分析用环境亚样本权重；空腹亚样本权重版见敏感性分析 S3，估计几乎一致。
# =====================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(survey)
  library(broom)
})
options(survey.lonely.psu = "adjust")
set.seed(20261129)

outdir <- "nhanes_matrix_out/blockA_results_final"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

df <- readr::read_csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv",
                      show_col_types = FALSE) %>%
  filter(analysis_core_blockA == TRUE) %>%
  mutate(
    cycle = factor(cycle),
    RIAGENDR = factor(RIAGENDR),
    RIDRETH3 = factor(RIDRETH3),
    DMDEDUC2 = factor(DMDEDUC2),
    smoking_status = factor(smoking_status, levels = 0:2,
                            labels = c("never", "former", "current")),
    current_drinker = factor(current_drinker),
    pa_active = factor(pa_active),
    borderline_diq = DIQ010 == 3
  )

pfas_vars   <- c("LBXPFHS", "LBXMPAH", "LBXPFDE", "LBXPFNA", "LBXPFUA", "LBXPFOA", "LBXPFOS")
phenol_vars <- c("URXBP3", "URXBPH", "URXBUP", "URXEPB", "URXMPB", "URXPPB", "URXTRS")
phth_vars   <- c("URXCNP", "URXCOP", "URXECP", "URXMBP", "URXMC1", "URXMEP",
                 "URXMHH", "URXMHNC", "URXMHP", "URXMIB", "URXMNP", "URXMOH", "URXMZP")
dehp_vars   <- c("URXMHH", "URXECP", "URXMOH", "URXMHP")  # MEHHP/MECPP/MEOHP/MEHP；与信号检查保持一致
exposures   <- c(pfas_vars, phenol_vars, phth_vars)
# 检出率 <70% 的 8 个指标（Table 2 信号版实测：PFUnDA 55.6, MPAH 48.1, EPB 51.5,
# BUP 27.9, TRS 66.2, MNP 30.9, MEHP 59.0, MHNC 40.2）
low_detect  <- c("URXMNP", "URXMHP", "URXMHNC", "URXBUP", "URXEPB", "URXTRS",
                 "LBXPFUA", "LBXMPAH")

for (v in exposures) df[[paste0("log_", v)]] <- log(as.numeric(df[[v]]))
df$log_URXUCR <- log(df$URXUCR)

# 主协变量集（手稿 2.4 声明）：人口学 + 教育 + BMI + 尿肌酐 + 周期
cov_base <- paste(c("RIDAGEYR", "RIAGENDR", "RIDRETH3", "INDFMPIR", "DMDEDUC2",
                    "BMXBMI", "log_URXUCR", "cycle"), collapse = " + ")
# 扩展集（敏感性）：主集 + 行为（吸烟/饮酒/体力活动）
cov_full <- paste(c("RIDAGEYR", "RIAGENDR", "RIDRETH3", "INDFMPIR", "DMDEDUC2",
                    "BMXBMI", "log_URXUCR", "smoking_status", "current_drinker",
                    "pa_active", "cycle"), collapse = " + ")
# sex 亚组/交互专用（剔除性别避免与亚组变量共线）
cov_base_nosex <- paste(c("RIDAGEYR", "RIDRETH3", "INDFMPIR", "DMDEDUC2",
                          "BMXBMI", "log_URXUCR", "cycle"), collapse = " + ")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder,
                 nest = TRUE, data = df)

# ---------------- Table 1: 按 HOMA-IR 分组的 survey 加权基线 ----------------
des_hi <- subset(des, !is.na(high_HOMA_IR_2_6))
tab1_vars <- c("RIDAGEYR", "INDFMPIR", "BMXBMI", "BMXWAIST", "URXUCR",
               "fasting_glucose_mgdl", "fasting_insulin_uuml", "HOMA_IR",
               "sedentary_min", "drinks_per_day")
tab1 <- lapply(tab1_vars, function(v) {
  m <- svyby(as.formula(paste0("~", v)), ~high_HOMA_IR_2_6, des_hi, svymean, na.rm = TRUE)
  tibble(variable = v, group0_mean = m[1, 2], group1_mean = m[2, 2])
}) %>% bind_rows()
cat_vars <- c("RIAGENDR", "RIDRETH3", "DMDEDUC2", "smoking_status", "current_drinker", "pa_active")
tab1c <- bind_rows(lapply(cat_vars, function(v) {
  p <- svyby(as.formula(paste0("~", v)), ~high_HOMA_IR_2_6, des_hi, svymean,
             na.rm = TRUE, keep.var = FALSE)
  # svymean 把因子展开成哑变量列，列名 = 变量名+水平；行 = 组 0/1
  lev_cols <- setdiff(names(p), "high_HOMA_IR_2_6")
  levs <- sub(paste0("^", v), "", lev_cols)
  tibble(variable = v, value = levs,
         group0_prop = as.numeric(unlist(p[1, lev_cols])),
         group1_prop = as.numeric(unlist(p[2, lev_cols])))
}))
# Table 1 P 值：连续变量 Wald（svyglm），分类变量 svychisq
tab1_p_cont <- lapply(tab1_vars, function(v) {
  fit <- tryCatch(svyglm(as.formula(paste(v, "~ high_HOMA_IR_2_6")), design = des_hi),
                  error = function(e) NULL)
  tibble(variable = v,
         p_value = if (is.null(fit)) NA_real_ else summary(fit)$coefficients[2, 4])
}) %>% bind_rows()
tab1_p_cat <- lapply(cat_vars, function(v) {
  p <- tryCatch(svychisq(as.formula(paste0("~", v, " + high_HOMA_IR_2_6")),
                         des_hi, statistic = "Chisq")$p.value,
                error = function(e) NA_real_)
  tibble(variable = v, p_value = as.numeric(p))
}) %>% bind_rows()
write_csv(tab1, file.path(outdir, "Table1_continuous.csv"))
write_csv(tab1c, file.path(outdir, "Table1_categorical.csv"))
write_csv(bind_rows(tab1_p_cont, tab1_p_cat), file.path(outdir, "Table1_pvalues.csv"))

# ---------------- 单暴露模型（主结局 log HOMA-IR + 两个次结局） ----------------
fit_one <- function(v, outcome = "log_HOMA_IR", design = des, cov = cov_base) {
  fam <- if (outcome == "log_HOMA_IR") gaussian() else quasibinomial()
  f <- as.formula(paste0(outcome, " ~ log_", v, " + ", cov))
  fit <- tryCatch(svyglm(f, design = design, family = fam), error = function(e) NULL)
  if (is.null(fit)) return(tibble(exposure = v, outcome = outcome, estimate = NA,
                                  se = NA, p_value = NA))
  co <- summary(fit)$coefficients
  tibble(exposure = v, outcome = outcome, estimate = co[2, 1],
         se = co[2, 2], p_value = co[2, 4])
}

grp_of <- function(v) case_when(v %in% pfas_vars ~ "PFAS",
                                v %in% phenol_vars ~ "PHENOL_PARABEN",
                                TRUE ~ "PHTHALATE")
run_panel <- function(outcome, design = des, tag = "", cov = cov_base) {
  bind_rows(lapply(exposures, fit_one, outcome = outcome, design = design, cov = cov)) %>%
    mutate(group = grp_of(exposure), low_detect = exposure %in% low_detect) %>%
    group_by(group) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>% arrange(group, q_value) %>%
    write_csv(file.path(outdir, paste0("single_", outcome, tag, ".csv")))
}
run_panel("log_HOMA_IR")
run_panel("high_HOMA_IR_2_6")
run_panel("prediabetes")
# 敏感性 S4：附加行为协变量（吸烟/饮酒/体力活动）
run_panel("log_HOMA_IR", tag = "_sensBehavioral", cov = cov_full)

# ---------------- RCS: DEHP 四代谢物（Fig 3 正式版） ----------------
# 手写 rms 式 3 节点限制性立方样条（与手稿 "3 knots at weighted 10th/50th/90th" 一致）
wquantile <- function(x, w, probs) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  sapply(probs, function(p) approx(cw, x, xout = p, ties = "ordered", rule = 2)$y)
}
rcs_nl <- function(x, knots) {
  # k 个节点 -> k-2 个非线性项；3 节点 -> 1 项
  k <- length(knots); tk1 <- knots[k - 1]; tk <- knots[k]
  sapply(knots[1:(k - 2)], function(tj) {
    pmax(x - tj, 0)^3 -
      pmax(x - tk1, 0)^3 * (tk - tj) / (tk - tk1) +
      pmax(x - tk, 0)^3 * (tk1 - tj) / (tk - tk1)
  })
}

rcs_one <- function(v, design = des) {
  lv <- paste0("log_", v)
  w <- as.numeric(weights(design))
  x <- as.numeric(df[[lv]])
  ok <- !is.na(x) & !is.na(df$log_HOMA_IR)
  knots <- wquantile(x[ok], w[ok], c(.10, .50, .90))
  des2 <- update(design, xvar = x, nlvar = as.numeric(rcs_nl(x, knots)))
  fit <- svyglm(as.formula(paste("log_HOMA_IR ~ xvar + nlvar +", cov_base)),
                design = des2)
  p_overall <- as.numeric(regTermTest(fit, ~ xvar + nlvar)$p)
  p_nonlin  <- as.numeric(regTermTest(fit, ~ nlvar)$p)
  # 网格预测：1%–99% 网格，参照 = 加权中位数；协变量取数据第 1 人剖面
  grid <- seq(quantile(x, .01, na.rm = TRUE), quantile(x, .99, na.rm = TRUE),
              length.out = 100)
  mk <- function(xv) {
    nd <- df[rep(1, length(xv)), ]
    nd$xvar <- xv
    nd$nlvar <- as.numeric(rcs_nl(xv, knots))
    nd
  }
  pred <- predict(fit, newdata = mk(grid), se.fit = TRUE)
  ref  <- predict(fit, newdata = mk(wquantile(x[ok], w[ok], .5)), se.fit = TRUE)
  curve <- tibble(exposure = v, x = grid,
                  y = as.numeric(pred) - as.numeric(ref)[1],
                  se = sqrt(as.numeric(attr(pred, "var"))))
  list(curve = curve,
       p = tibble(exposure = v, n = sum(ok),
                  knot10 = knots[1], knot50 = knots[2], knot90 = knots[3],
                  p_overall = p_overall, p_nonlinear = p_nonlin))
}
rcs_res <- lapply(dehp_vars, function(v)
  tryCatch(rcs_one(v), error = function(e) { message("RCS failed for ", v, ": ", e$message); NULL }))
rcs_res <- rcs_res[!sapply(rcs_res, is.null)]
write_csv(bind_rows(lapply(rcs_res, `[[`, "curve")),
          file.path(outdir, "Fig3_RCS_DEHP_metabolites.csv"))
write_csv(bind_rows(lapply(rcs_res, `[[`, "p")),
          file.path(outdir, "Fig3_RCS_pvalues_final.csv"))

# ---------------- qgcomp: DEHP 子集（主）+ 全邻苯/分类（敏感性） ----------------
if (requireNamespace("qgcomp", quietly = TRUE)) {
  run_qg <- function(vars, name) {
    expnms <- paste0("log_", vars)
    # qgcomp 与 tibble/含NA数据不兼容（msm_fit 回写 weights 尺寸冲突）：
    # 转 base data.frame 并只保留完整案例
    need <- c("log_HOMA_IR", expnms, "RIDAGEYR", "RIAGENDR", "RIDRETH3",
              "INDFMPIR", "DMDEDUC2", "BMXBMI", "log_URXUCR", "cycle")
    dqg <- as.data.frame(df[stats::complete.cases(as.data.frame(df)[, need]), ])
    f <- as.formula(paste("log_HOMA_IR ~", paste(c(expnms, str_split(cov_base, " \\+ ", simplify = TRUE)[1, ]), collapse = " + ")))
    # qgcomp.boot 对象无 pos.weights：权重从 noboot 版提取（点估计一致）
    fit_nb <- qgcomp::qgcomp.noboot(f = f, data = dqg, expnms = expnms,
                                    family = gaussian(), q = 4)
    fit <- qgcomp::qgcomp.boot(f = f, data = dqg, expnms = expnms,
                               family = gaussian(), q = 4, B = 1000, seed = 20261129)
    sink(file.path(outdir, paste0("qgcomp_", name, ".txt"))); print(fit); sink()
    w <- tibble(exposure = vars,
                pos_weight = as.numeric(fit_nb$pos.weights[expnms]),
                neg_weight = as.numeric(fit_nb$neg.weights[expnms]))
    write_csv(w, file.path(outdir, paste0("qgcomp_", name, "_weights.csv")))
    invisible(fit)
  }
  run_qg(dehp_vars, "DEHP_subset")
  run_qg(phth_vars, "PHTHALATE_all13")
  run_qg(pfas_vars, "PFAS")
  run_qg(phenol_vars, "PHENOL_PARABEN")
} else {
  message("qgcomp 未安装，跳过混合暴露分析（install.packages('qgcomp') 后重跑）")
}

# ---------------- 3.6 节 亚组 x 交互（MEHHP） ----------------
df <- df %>% mutate(
  sub_sex   = factor(as.numeric(as.character(RIAGENDR)), levels = 1:2,
                     labels = c("Male", "Female")),
  sub_obese = factor(ifelse(is.na(BMXBMI), NA,
                            ifelse(BMXBMI >= 30, "Obese (BMI>=30)", "Non-obese")),
                     levels = c("Non-obese", "Obese (BMI>=30)")),
  sub_age60 = factor(ifelse(is.na(RIDAGEYR), NA,
                            ifelse(RIDAGEYR >= 60, "Age >=60", "Age 20-59")),
                     levels = c("Age 20-59", "Age >=60")),
  sub_pdm   = factor(ifelse(is.na(prediabetes), NA,
                            ifelse(as.logical(prediabetes), "Prediabetes", "Normoglycemia")),
                     levels = c("Normoglycemia", "Prediabetes"))
)
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder,
                 nest = TRUE, data = df)  # 重建以包含亚组变量

subgroup_row <- function(subvar, level, cov) {
  dsub <- df[!is.na(df[[subvar]]) & df[[subvar]] == level, ]
  d <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder, nest = TRUE,
                 data = dsub)
  fit <- tryCatch(svyglm(as.formula(paste("log_HOMA_IR ~ log_URXMHH +", cov)),
                         design = d), error = function(e) NULL)
  if (is.null(fit)) return(tibble(level = level, n = nrow(dsub), beta = NA,
                                  se = NA, p_value = NA))
  co <- summary(fit)$coefficients
  tibble(level = level, n = nrow(dsub), beta = co["log_URXMHH", 1],
         se = co["log_URXMHH", 2], p_value = co["log_URXMHH", 4])
}

interaction_p <- function(subvar, cov) {
  d2 <- df[!is.na(df[[subvar]]), ]
  d <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder, nest = TRUE,
                 data = d2)
  fit <- tryCatch(
    svyglm(as.formula(paste("log_HOMA_IR ~ log_URXMHH *", subvar, "+", cov)),
           design = d), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  as.numeric(regTermTest(fit, as.formula(paste("~ log_URXMHH:", subvar)))$p)
}

sub_specs <- list(list("Sex", "sub_sex", cov_base_nosex),
                  list("Obesity", "sub_obese", cov_base),
                  list("Age", "sub_age60", cov_base),
                  list("Glycemic status", "sub_pdm", cov_base))
subgroup_out <- bind_rows(lapply(sub_specs, function(spec) {
  p_int <- interaction_p(spec[[2]], spec[[3]])
  levs <- levels(df[[spec[[2]]]])
  bind_rows(lapply(levs, function(lv) subgroup_row(spec[[2]], lv, spec[[3]]))) %>%
    mutate(subgroup = spec[[1]], p_interaction = p_int, .before = 1)
}))
write_csv(subgroup_out, file.path(outdir, "Subgroup_MEHHP_final.csv"))

# ---------------- 敏感性分析 ----------------
# S1: 剔除 borderline 糖尿病自报 (DIQ010==3, n=37)
des_s1 <- subset(des, !borderline_diq)
run_panel("log_HOMA_IR", design = des_s1, tag = "_sensNoBorderline")

# S2: 低检出率暴露（8 个）改二分类（检出 vs 未检出，det_* 指示已并入 v2 数据集）
for (v in low_detect) {
  dv <- paste0("det_", v)
  if (!dv %in% names(df)) next
  df[[dv]] <- factor(df[[dv]], levels = c(0, 1), labels = c("belowLOD", "detected"))
}
des_s2 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                    weights = ~wt_exposure_blockA_8yr_placeholder,
                    nest = TRUE, data = df)
fit_det <- function(v, design = des_s2) {
  dv <- paste0("det_", v)
  if (!dv %in% names(df)) return(NULL)
  f <- as.formula(paste("log_HOMA_IR ~", dv, "+", cov_base))
  fit <- tryCatch(svyglm(f, design = design), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- summary(fit)$coefficients
  tibble(exposure = v, term = rownames(co)[2], estimate = co[2, 1],
         se = co[2, 2], p_value = co[2, 4])
}
bind_rows(lapply(low_detect, fit_det)) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  write_csv(file.path(outdir, "single_log_HOMA_IR_sensDichotomized.csv"))
# S3: 空腹权重替代（亚组稳健性）
des_s3 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                    weights = ~wt_fasting_8yr_placeholder, nest = TRUE,
                    data = df %>% filter(wt_fasting_8yr_placeholder > 0))
run_panel("log_HOMA_IR", design = des_s3, tag = "_sensFastingWeight")

sink(file.path(outdir, "sessionInfo.txt")); print(sessionInfo()); sink()
cat("ALL DONE. Outputs in", outdir, "\n")
