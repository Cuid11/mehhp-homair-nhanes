# P1/P5 修复包（2026-12-02，评审响应）
#   S26  13 种邻苯代谢物 Spearman 相关矩阵（论证边际/条件方向区分）
#   S14b Δψ 成对 bootstrap：双侧 p（未加权）+ 加权版 Δψ bootstrap
#   S27  氧化三人组 qgcomp（MEHHP+MECPP+MEOHP，检出均 ≥99%）：未加权 + 加权
#   S28  仅高检出（≥70%）邻苯混合物敏感性（剔除 URXMNP/URXMHNC/URXMHP）
# 与 analysis_BlockA_final.R / analysis_delta_psi_creatinine.R 预处理一致
suppressMessages({ library(tidyverse); library(survey); library(qgcomp) })

df <- readr::read_csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv",
                      show_col_types = FALSE) %>%
  filter(analysis_core_blockA == TRUE) %>%
  mutate(cycle = factor(cycle), RIAGENDR = factor(RIAGENDR),
         RIDRETH3 = factor(RIDRETH3), DMDEDUC2 = factor(DMDEDUC2))

phth_vars <- c("URXCNP","URXCOP","URXECP","URXMBP","URXMC1","URXMEP",
               "URXMHH","URXMHNC","URXMHP","URXMIB","URXMNP","URXMOH","URXMZP")
dehp_vars <- c("URXMHH","URXECP","URXMOH","URXMHP")
trio_vars <- c("URXMHH","URXECP","URXMOH")          # 氧化三人组，检出 ≥99%
hidet_vars <- setdiff(phth_vars, c("URXMNP","URXMHNC","URXMHP"))  # 检出 ≥70% 的 10 种

for (v in phth_vars) df[[paste0("log_", v)]] <- log(as.numeric(df[[v]]))
df$log_URXUCR <- log(df$URXUCR)
df$log_HOMA_IR <- log(as.numeric(df$HOMA_IR))

cov_base <- paste(c("RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2",
                    "BMXBMI","log_URXUCR","cycle"), collapse = " + ")

qvars <- c(paste0("log_", phth_vars), "log_HOMA_IR",
           "RIDAGEYR","RIAGENDR","RIDRETH3","INDFMPIR","DMDEDUC2","BMXBMI",
           "log_URXUCR","cycle","wt_exposure_blockA_8yr_placeholder")
qdat <- df %>% select(all_of(qvars)) %>% drop_na() %>% as.data.frame()
w <- qdat$wt_exposure_blockA_8yr_placeholder
cat("complete-case n =", nrow(qdat), "\n")

outdir <- "nhanes_matrix_out/blockA_sensitivity"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

mk <- function(vars) paste0("log_", vars)
f_of <- function(expnms) as.formula(paste("log_HOMA_IR ~", paste(expnms, collapse = " + "), "+", cov_base))

# ---------- S26 相关矩阵 ----------
cat("== S26 Spearman correlation matrix ==\n")
cmat <- cor(qdat[, mk(phth_vars)], method = "spearman")
write_csv(as.data.frame(cmat) %>% rownames_to_column("exposure"),
          file.path(outdir, "S26_phthalate_spearman_matrix.csv"))
print(round(cmat[mk(dehp_vars), mk(dehp_vars)], 3))

# ---------- 通用 paired bootstrap（未加权/加权同框架） ----------
psi_pair <- function(d, wt = NULL) {
  get <- function(expnms) {
    args <- list(f = f_of(expnms), data = d, expnms = expnms, q = 4, family = gaussian())
    if (!is.null(wt)) args$weights <- wt
    fit <- tryCatch(do.call(qgcomp.noboot, args), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    unname(coef(fit)["psi1"])
  }
  a <- get(mk(dehp_vars)); b <- get(mk(phth_vars))
  c(a, b, a - b)
}

run_boot <- function(wt = NULL, tag = "unweighted", B = 500, seed = 20261201) {
  point <- psi_pair(qdat, wt)
  set.seed(seed)
  boots <- matrix(NA_real_, B, 3); n0 <- nrow(qdat)
  t0 <- Sys.time()
  for (b in seq_len(B)) {
    idx <- sample.int(n0, n0, replace = TRUE)
    boots[b, ] <- psi_pair(qdat[idx, , drop = FALSE], if (is.null(wt)) NULL else wt[idx])
    if (b %% 100 == 0) cat(tag, "boot", b, "/", B, "\n")
  }
  ok <- complete.cases(boots); dl <- boots[ok, 3]
  ci <- quantile(dl, c(0.025, 0.975), na.rm = TRUE)
  p_one <- mean(dl <= 0); p_two <- 2 * min(p_one, mean(dl >= 0))
  res <- data.frame(
    version = tag,
    item = c("psi_DEHP_subset", "psi_all13_phthalate", "delta_psi"),
    point = point,
    ci_low = c(quantile(boots[ok,1], .025), quantile(boots[ok,2], .025), ci[1]),
    ci_high = c(quantile(boots[ok,1], .975), quantile(boots[ok,2], .975), ci[2]),
    boot_n = sum(ok),
    p_one_sided = c(NA, NA, p_one),
    p_two_sided = c(NA, NA, p_two))
  write_csv(res, file.path(outdir, paste0("S14_delta_psi_bootstrap_", tag, ".csv")))
  cat(tag, sprintf("delta=%.4f (%.4f, %.4f) p1=%.4f p2=%.4f\n",
                   point[3], ci[1], ci[2], p_one, p_two))
  res
}

cat("== S14b delta-psi bootstrap (unweighted + weighted) ==\n")
s14_unw <- run_boot(NULL, "unweighted")
s14_w   <- run_boot(w, "weighted")

# ---------- S27/S28 单次 qgcomp + boot CI ----------
qg_full <- function(expnms, tag, B = 1000, seed = 20261130) {
  for (ver in c("unweighted", "weighted")) {
    wt <- if (ver == "unweighted") NULL else w
    a0 <- list(f = f_of(expnms), data = qdat, expnms = expnms, q = 4, family = gaussian())
    ab <- list(f = f_of(expnms), data = qdat, expnms = expnms, q = 4, family = gaussian(), B = B, seed = seed)
    if (!is.null(wt)) { a0$weights <- wt; ab$weights <- wt }
    f0 <- tryCatch(do.call(qgcomp.noboot, a0), error = function(e) NULL)
    fb <- tryCatch(do.call(qgcomp.boot, ab), error = function(e) NULL)
    if (is.null(f0)) { cat(tag, ver, "FAILED\n"); next }
    wpos <- sort(f0$pos.weights, decreasing = TRUE)
    wneg <- sort(f0$neg.weights, decreasing = TRUE)
    write_csv(data.frame(version = ver,
                         dir = c(rep("pos", length(wpos)), rep("neg", length(wneg))),
                         exposure = c(names(wpos), names(wneg)),
                         weight = c(wpos, wneg)),
              file.path(outdir, paste0(tag, "_weights_", ver, ".csv")))
    line <- data.frame(mixture = tag, version = ver,
                       psi = unname(coef(f0)["psi1"]),
                       ci_low = if (!is.null(fb)) fb$ci[1] else NA,
                       ci_high = if (!is.null(fb)) fb$ci[2] else NA,
                       p = if (!is.null(fb)) unname(fb$pval["psi1"]) else NA)
    print(line)
    write_csv(line, file.path(outdir, paste0(tag, "_psi_", ver, ".csv")))
  }
}

cat("== S27 oxidative trio qgcomp ==\n")
qg_full(mk(trio_vars), "S27_trio_qgcomp")
cat("== S28 high-detection (>=70%) phthalate mixture ==\n")
qg_full(mk(hidet_vars), "S28_hidetection_qgcomp")

cat("ALL DONE\n")
