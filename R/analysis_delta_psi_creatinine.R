# S14: Δψ bootstrap 检验（DEHP 子集 ψ − 全13邻苯 ψ，同一重抽样内成对）
# S15: 肌酐校正浓度敏感性（MEHHP μg/g creatinine 作为暴露）
# 与 analysis_BlockA_final.R 的数据预处理保持一致
suppressMessages({ library(tidyverse); library(survey); library(qgcomp) })

df <- readr::read_csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv",
                      show_col_types = FALSE) %>%
  filter(analysis_core_blockA == TRUE) %>%
  mutate(
    cycle = factor(cycle), RIAGENDR = factor(RIAGENDR),
    RIDRETH3 = factor(RIDRETH3), DMDEDUC2 = factor(DMDEDUC2)
  )

phth_vars <- c("URXCNP","URXCOP","URXECP","URXMBP","URXMC1","URXMEP",
               "URXMHH","URXMHNC","URXMHP","URXMIB","URXMNP","URXMOH","URXMZP")
dehp_vars <- c("URXMHH","URXECP","URXMOH","URXMHP")
for (v in phth_vars) df[[paste0("log_", v)]] <- log(as.numeric(df[[v]]))
df$log_URXUCR <- log(df$URXUCR)
df$log_HOMA_IR <- log(as.numeric(df$HOMA_IR))

cov_base <- paste(c("RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2",
                    "BMXBMI","log_URXUCR","cycle"), collapse = " + ")

# qgcomp 与主分析一致：未加权完全案例
qvars <- c(paste0("log_", phth_vars), "log_HOMA_IR",
           "RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2","BMXBMI","log_URXUCR","cycle")
qdat <- df %>% select(all_of(qvars)) %>% drop_na()
cat("qgcomp complete-case n =", nrow(qdat), "\n")

log_dehp <- paste0("log_", dehp_vars)
log_phth <- paste0("log_", phth_vars)
f_dehp <- as.formula(paste("log_HOMA_IR ~", paste(log_dehp, collapse = " + "), "+", cov_base))
f_phth <- as.formula(paste("log_HOMA_IR ~", paste(log_phth, collapse = " + "), "+", cov_base))

psi_pair <- function(d) {
  a <- tryCatch(qgcomp.noboot(f_dehp, data = d, expnms = log_dehp, q = 4, family = gaussian()),
                error = function(e) { message("dehp: ", e$message); NULL })
  b <- tryCatch(qgcomp.noboot(f_phth, data = d, expnms = log_phth, q = 4, family = gaussian()),
                error = function(e) { message("phth: ", e$message); NULL })
  if (is.null(a) || is.null(b)) return(c(NA, NA, NA))
  c(coef(a)["psi1"], coef(b)["psi1"], coef(a)["psi1"] - coef(b)["psi1"])
}

point <- psi_pair(qdat)
cat(sprintf("point: psi_DEHP=%.4f psi_all13=%.4f delta=%.4f\n", point[1], point[2], point[3]))

set.seed(20261201)
B <- 500
boots <- matrix(NA_real_, B, 3)
n0 <- nrow(qdat)
t0 <- Sys.time()
for (b in seq_len(B)) {
  idx <- sample.int(n0, n0, replace = TRUE)
  boots[b, ] <- psi_pair(qdat[idx, , drop = FALSE])
  if (b %% 100 == 0) cat("boot", b, "/", B, " elapsed:",
                         round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
ok <- complete.cases(boots)
dl <- boots[ok, 3]
ci <- quantile(dl, c(0.025, 0.975), na.rm = TRUE)
p_one <- mean(dl <= 0)   # 单侧：Δ≤0 的比例
s14 <- data.frame(
  item = c("psi_DEHP_subset", "psi_all13_phthalate", "delta_psi"),
  point = point,
  ci_low = c(quantile(boots[ok,1], .025), quantile(boots[ok,2], .025), ci[1]),
  ci_high = c(quantile(boots[ok,1], .975), quantile(boots[ok,2], .975), ci[2]),
  boot_n = sum(ok),
  note = c("", "", paste0("one-sided P(delta<=0) = ", round(p_one, 4)))
)
dir.create("nhanes_matrix_out/blockA_sensitivity", showWarnings = FALSE, recursive = TRUE)
write_csv(s14, "nhanes_matrix_out/blockA_sensitivity/S14_delta_psi_bootstrap.csv")
cat("S14 done. delta psi =", round(point[3], 4), " 95% CI", round(ci[1], 4), "to", round(ci[2], 4),
    " P(delta<=0) =", round(p_one, 4), "\n")

# ---------- S15 肌酐校正浓度敏感性 ----------
# 暴露 = log(URXx / URXUCR)（μg/g），协变量去掉 log_URXUCR
cc_vars <- c("URXMHH", "URXECP", "URXMOH", "URXMHP")
for (v in cc_vars) df[[paste0("cc_", v)]] <- log(as.numeric(df[[v]]) / as.numeric(df$URXUCR))
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
                 weights = ~wt_exposure_blockA_8yr_placeholder, data = df, nest = TRUE)
cov_noucr <- paste(c("RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2",
                     "BMXBMI","cycle"), collapse = " + ")
res <- lapply(cc_vars, function(v) {
  f2 <- as.formula(paste0("log_HOMA_IR ~ cc_", v, " + ", cov_noucr))
  fit <- tryCatch(svyglm(f2, design = des), error = function(e) { message(v, ": ", e$message); NULL })
  if (is.null(fit)) return(tibble(exposure = v, beta = NA, se = NA, p = NA))
  co <- summary(fit)$coefficients
  tibble(exposure = v, beta = co[2,1], se = co[2,2], p = co[2,4])
})
s15 <- bind_rows(res) %>%
  mutate(ci_low = beta - 1.96*se, ci_high = beta + 1.96*se)
write_csv(s15, "nhanes_matrix_out/blockA_sensitivity/S15_creatinine_corrected.csv")
print(s15)
cat("S15 done\n")
