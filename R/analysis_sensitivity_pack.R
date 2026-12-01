# =====================================================================
# analysis_sensitivity_pack.R — EI 投稿前增强敏感性分析（2026-11-30）
# 内容：
#   S5  加权 qgcomp（DEHP 子集 + 全 13 邻苯；环境亚样本权重）
#   S6  WQS（gWQS，加权，DEHP 子集，双向）
#   S7  Leave-one-cycle-out（MEHHP 主模型逐周期剔除）
#   S8  MEHHP×肥胖交互（不在模型中调整 BMI 的敏感性版本）
#   S9  LOD ROS 多重插补敏感性（8 个低检出指标，m=20，Rubin 合并）
#   S10 RCS 置信带 SE 修正（sqrt(var(pred)+var(ref))），输出 Fig3 修正曲线
# 输入：nhanes_matrix_out/BlockA_analytic_dataset_v2.csv（与主脚本一致）
# 输出：nhanes_matrix_out/blockA_sensitivity/
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(survey); library(qgcomp); library(gWQS)
  library(NADA); library(broom)
})
options(survey.lonely.psu = "adjust")
set.seed(20261130)

outdir <- "nhanes_matrix_out/blockA_sensitivity"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

df <- readr::read_csv("nhanes_matrix_out/BlockA_analytic_dataset_v2.csv",
                      show_col_types = FALSE) %>%
  filter(analysis_core_blockA == TRUE) %>%
  mutate(
    cycle = factor(cycle), RIAGENDR = factor(RIAGENDR),
    RIDRETH3 = factor(RIDRETH3), DMDEDUC2 = factor(DMDEDUC2),
    smoking_status = factor(smoking_status, levels = 0:2,
                            labels = c("never", "former", "current")),
    current_drinker = factor(current_drinker), pa_active = factor(pa_active)
  )

phth_vars <- c("URXCNP","URXCOP","URXECP","URXMBP","URXMC1","URXMEP",
               "URXMHH","URXMHNC","URXMHP","URXMIB","URXMNP","URXMOH","URXMZP")
dehp_vars <- c("URXMHH","URXECP","URXMOH","URXMHP")
low_detect <- c("URXMNP","URXMHP","URXMHNC","URXBUP","URXEPB","URXTRS",
                "LBXPFUA","LBXMPAH")
exposures <- unique(c(phth_vars, low_detect, "URXMHH"))
for (v in exposures) df[[paste0("log_", v)]] <- log(as.numeric(df[[v]]))
df$log_URXUCR <- log(df$URXUCR)

cov_base <- paste(c("RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2",
                    "BMXBMI","log_URXUCR","cycle"), collapse = " + ")
cov_nobmi <- paste(c("RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2",
                     "log_URXUCR","cycle"), collapse = " + ")

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder, nest = TRUE, data = df)

log_phth <- paste0("log_", phth_vars)
log_dehp <- paste0("log_", dehp_vars)

# ---------- S5 加权 qgcomp ----------
cat("== S5 weighted qgcomp ==\n")
qdat <- df %>%
  select(log_HOMA_IR, all_of(log_phth),
         RIDAGEYR, RIAGENDR, RIDRETH3, INDFMPIR, DMDEDUC2, BMXBMI,
         log_URXUCR, cycle, wt_exposure_blockA_8yr_placeholder) %>%
  drop_na() %>% as.data.frame()
w <- qdat$wt_exposure_blockA_8yr_placeholder

qg_w <- function(expnms, tag) {
  f <- as.formula(paste("log_HOMA_IR ~", paste(expnms, collapse = " + "), "+", cov_base))
  fit0 <- qgcomp.noboot(f, data = qdat, expnms = expnms, q = 4,
                        family = gaussian(), weights = w)
  fitb <- tryCatch(
    qgcomp.boot(f, data = qdat, expnms = expnms, q = 4,
                family = gaussian(), weights = w, B = 1000, seed = 20261130),
    error = function(e) { message("boot failed: ", e$message); NULL })
  res <- data.frame(mixture = tag,
                    psi_point = coef(fit0)["psi1"],
                    pos_weight = sum(fit0$pos.weights),
                    neg_weight = sum(fit0$neg.weights))
  if (!is.null(fitb)) {
    res$psi_boot <- coef(fitb)["psi1"]
    res$ci_low <- fitb$ci[1]; res$ci_high <- fitb$ci[2]
    res$p_boot <- fitb$pvalue["psi1"]
  }
  # 方向权重明细
  wpos <- sort(fit0$pos.weights, decreasing = TRUE)
  wneg <- sort(fit0$neg.weights, decreasing = TRUE)
  write_csv(data.frame(dir = c(rep("pos", length(wpos)), rep("neg", length(wneg))),
                       exposure = c(names(wpos), names(wneg)),
                       weight = c(wpos, wneg)),
            file.path(outdir, paste0("S5_qgcomp_weighted_weights_", tag, ".csv")))
  res
}
s5 <- bind_rows(
  qg_w(log_dehp, "DEHP_subset"),
  qg_w(log_phth, "all13_phthalates"))
write_csv(s5, file.path(outdir, "S5_qgcomp_weighted_psi.csv"))
print(s5)

# ---------- S6 WQS（加权，DEHP 子集） ----------
cat("== S6 WQS ==\n")
wqs_run <- function(pos, tag) {
  f <- as.formula(paste("log_HOMA_IR ~ wqs +", cov_base))
  fit <- gwqs(f, data = qdat, mix_name = log_dehp, q = 4,
              weights = "wt_exposure_blockA_8yr_placeholder",
              b = 100, b1_pos = pos, validation = 0.6,
              family = gaussian(), rs = 20261130,
              plan_strategy = "sequential")
  list(coef = summary(fit)$coefficients["wqs", ],
       wts = fit$final_weights, fit = fit)
}
wqs_pos <- tryCatch(wqs_run(TRUE, "pos"), error = function(e) { message(e$message); NULL })
wqs_neg <- tryCatch(wqs_run(FALSE, "neg"), error = function(e) { message(e$message); NULL })
s6 <- data.frame(
  direction = c("positive", "negative"),
  estimate = c(if (!is.null(wqs_pos)) wqs_pos$coef["Estimate"] else NA,
               if (!is.null(wqs_neg)) wqs_neg$coef["Estimate"] else NA),
  p_value  = c(if (!is.null(wqs_pos)) wqs_pos$coef[4] else NA,
               if (!is.null(wqs_neg)) wqs_neg$coef[4] else NA))
write_csv(s6, file.path(outdir, "S6_WQS_DEHP.csv"))
if (!is.null(wqs_pos)) write_csv(wqs_pos$wts %>% rownames_to_column("exposure"),
                                 file.path(outdir, "S6_WQS_weights_pos.csv"))
print(s6)

# ---------- S7 Leave-one-cycle-out（MEHHP） ----------
cat("== S7 leave-one-cycle-out ==\n")
s7 <- lapply(levels(df$cycle), function(cc) {
  d <- subset(des, cycle != cc)
  fit <- svyglm(as.formula(paste("log_HOMA_IR ~ log_URXMHH +", cov_base)),
                design = d)
  b <- coef(fit)["log_URXMHH"]; se <- SE(fit)["log_URXMHH"]
  data.frame(omitted_cycle = cc, n = nrow(d$variables),
             beta = b, se = se, lo = b - 1.96 * se, hi = b + 1.96 * se,
             p = 2 * pnorm(-abs(b / se)))
}) %>% bind_rows()
write_csv(s7, file.path(outdir, "S7_LOCO_MEHHP.csv"))
print(s7)

# ---------- S8 交互模型：不调整 BMI ----------
cat("== S8 interaction without BMI ==\n")
des2 <- update(des, sub_obese = factor(ifelse(is.na(BMXBMI), NA,
                ifelse(BMXBMI >= 30, "Obese", "Non-obese")),
                levels = c("Non-obese", "Obese")))
fit_int <- svyglm(as.formula(
  paste("log_HOMA_IR ~ log_URXMHH * sub_obese +", cov_nobmi)), design = des2)
ci <- confint(fit_int)["log_URXMHH:sub_obeseObese", ]
s8 <- data.frame(term = "log_URXMHH:sub_obeseObese",
                 beta = coef(fit_int)["log_URXMHH:sub_obeseObese"],
                 lo = ci[1], hi = ci[2],
                 p_interaction = summary(fit_int)$coefficients[
                   "log_URXMHH:sub_obeseObese", "Pr(>|t|)"])
# 分层点估计（同模型）
b_main <- coef(fit_int)["log_URXMHH"]; b_int <- coef(fit_int)["log_URXMHH:sub_obeseObese"]
V <- vcov(fit_int)
se_main <- sqrt(V["log_URXMHH", "log_URXMHH"])
se_ob <- sqrt(V["log_URXMHH","log_URXMHH"] + V["log_URXMHH:sub_obeseObese","log_URXMHH:sub_obeseObese"] +
              2*V["log_URXMHH","log_URXMHH:sub_obeseObese"])
s8$beta_nonobese <- b_main; s8$se_nonobese <- se_main
s8$beta_obese <- b_main + b_int; s8$se_obese <- se_ob
write_csv(s8, file.path(outdir, "S8_interaction_noBMI.csv"))
print(s8)

# ---------- S9 ROS 多重插补（低检出 8 指标 + MEHHP 对照） ----------
cat("== S9 ROS multiple imputation ==\n")
m <- 20
pool_rubin <- function(ests, ses) {
  qb <- mean(ests); ub <- mean(ses^2)
  bb <- ifelse(length(ests) > 1, var(ests), 0)
  se <- sqrt(ub + (1 + 1 / length(ests)) * bb)
  list(est = qb, se = se, p = 2 * pnorm(-abs(qb / se)))
}
s9 <- lapply(c(low_detect, "URXMHH"), function(v) {
  x <- as.numeric(df[[v]])
  ok <- !is.na(x)
  plateau <- min(x[ok])                    # LOD/√2 插补平台
  lod <- plateau * sqrt(2)                 # 删失阈值的合理近似
  cen <- ok & (x <= plateau + 1e-12)
  ests <- ses <- numeric(0)
  for (i in seq_len(m)) {
    xv <- x
    if (any(cen)) {
      fit <- tryCatch(suppressWarnings(cenros(x[ok], cen[ok])),
                      error = function(e) NULL)
      mu <- tryCatch(as.numeric(mean(fit)), error = function(e) NA_real_)
      sdl <- tryCatch(as.numeric(sd(fit)), error = function(e) NA_real_)
      if (!is.null(fit) && is.finite(mu) && is.finite(sdl) && sdl > 0) {
        lim <- pnorm(log(lod), mu, sdl)
        idx <- which(cen)
        if (is.finite(lim) && lim > 1e-6 && length(idx) > 0)
          xv[idx] <- exp(qnorm(runif(length(idx), 0, lim), mu, sdl))
      }
    }
    dfi <- df; dfi$ros_exp <- log(xv)
    desi <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                      weights = ~wt_exposure_blockA_8yr_placeholder,
                      nest = TRUE, data = dfi)
    fiti <- tryCatch(svyglm(as.formula(paste("log_HOMA_IR ~ ros_exp +", cov_base)),
                            design = desi), error = function(e) NULL)
    if (!is.null(fiti)) {
      ests <- c(ests, coef(fiti)["ros_exp"]); ses <- c(ses, SE(fiti)["ros_exp"])
    }
  }
  if (length(ests) < m / 2)
    return(data.frame(exposure = v, beta = NA, se = NA, p = NA))
  r <- pool_rubin(ests, ses)
  data.frame(exposure = v, beta = r$est, se = r$se, p = r$p,
             lo = r$est - 1.96 * r$se, hi = r$est + 1.96 * r$se,
             m_used = length(ests))
}) %>% bind_rows()
write_csv(s9, file.path(outdir, "S9_ROS_imputation.csv"))
print(s9)

# ---------- S10 RCS 置信带 SE 修正 ----------
cat("== S10 RCS SE fix ==\n")
library(rms)
rcs_nl <- function(x, knots) {
  k <- length(knots); tk1 <- knots[k - 1]; tk <- knots[k]
  sapply(knots[1:(k - 2)], function(tj) {
    (pmax(x - tj, 0)^3 - pmax(x - tk1, 0)^3 * (tk - tj) / (tk - tk1) +
     pmax(x - tk, 0)^3 * (tk1 - tj) / (tk - tk1)) / (tk - knots[1])^2
  })
}
wquantile <- Hmisc::wtd.quantile
rcs_fix <- function(v) {
  x <- df[[paste0("log_", v)]]
  ok <- !is.na(x) & !is.na(df$log_HOMA_IR)
  w <- df$wt_exposure_blockA_8yr_placeholder
  knots <- as.numeric(wquantile(x[ok], w[ok], c(.10, .50, .90)))
  des3 <- update(des, xvar = x, nlvar = as.numeric(rcs_nl(x, knots)))
  fit <- svyglm(as.formula(paste("log_HOMA_IR ~ xvar + nlvar +", cov_base)),
                design = des3)
  ref <- knots[2]
  grid <- seq(quantile(x[ok], .01), quantile(x[ok], .99), length.out = 100)
  mk <- function(xv) {
    nd <- df[rep(1, length(xv)), ]; nd$xvar <- xv
    nd$nlvar <- as.numeric(rcs_nl(xv, knots)); nd
  }
  pred <- predict(fit, newdata = mk(grid), se.fit = TRUE)
  prf <- predict(fit, newdata = mk(ref), se.fit = TRUE)
  data.frame(exposure = v, x = grid,
             y = as.numeric(pred) - as.numeric(prf)[1],
             se_fixed = sqrt(as.numeric(attr(pred, "var")) +
                             as.numeric(attr(prf, "var"))[1]),
             knot10 = knots[1], knot50 = knots[2], knot90 = knots[3])
}
s10 <- lapply(dehp_vars, function(v)
  tryCatch(rcs_fix(v), error = function(e) { message("RCS fix failed ", v, ": ", e$message); NULL }))
s10 <- bind_rows(s10[!sapply(s10, is.null)])
write_csv(s10, file.path(outdir, "S10_Fig3_RCS_SEfixed.csv"))
cat("S10 done\n")

cat("== ALL SENSITIVITY PACK DONE ==\n")
