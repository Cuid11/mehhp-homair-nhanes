# BKMR 敏感性：DEHP 四代谢物子集（2026-11-30；iter=3000，2026-12-02；n=1000 固定种子子样本，敏感性层级）
# 目的：回应"qgcomp 仅适用于单调同向效应"的质疑，检验非线性/交互
# 注：bkmr 不支持抽样权重，属未加权敏感性分析（与 qgcomp 主分析口径一致）
suppressPackageStartupMessages({library(tidyverse); library(bkmr)})
set.seed(20261130)
outdir <- "nhanes_matrix_out/blockA_sensitivity"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

df <- readr::read_csv("nhanes_matrix_out/BlockA_analytic_dataset_v3.csv",
                      show_col_types = FALSE) %>%
  filter(analysis_core_blockA == TRUE)
for (v in c("URXMHH","URXECP","URXMOH","URXMHP")) df[[paste0("log_", v)]] <- log(df[[v]])
df$log_URXUCR <- log(df$URXUCR)
df$cycle <- factor(df$cycle); df$RIAGENDR <- factor(df$RIAGENDR)
df$RIDRETH3 <- factor(df$RIDRETH3); df$DMDEDUC2 <- factor(df$DMDEDUC2)

mix <- c("log_URXMHH","log_URXECP","log_URXMOH","log_URXMHP")
d <- df %>%
  select(log_HOMA_IR, all_of(mix), RIDAGEYR, RIAGENDR, RIDRETH3, INDFMPIR,
         DMDEDUC2, BMXBMI, log_URXUCR, cycle) %>%
  drop_na() %>% as.data.frame()
# 计算可行性：全样本 n=2236 在本机参考 BLAS 下每迭代约 15s（3000 迭代 ≈14h），
# 故用固定种子抽取 n=1000 子样本（约 0.9s/迭代，≈45min），作为敏感性层级。
set.seed(20261202)
d <- d[sample.int(nrow(d), 1000), ]
cat("BKMR n =", nrow(d), "\n")

y <- d$log_HOMA_IR
Z <- as.matrix(d[, mix])
Z <- scale(Z)                       # BKMR 标准化暴露
X <- model.matrix(~ RIDAGEYR + RIAGENDR + RIDRETH3 + INDFMPIR + DMDEDUC2 +
                  BMXBMI + log_URXUCR + cycle, data = d)[, -1]

fit <- kmbayes(y = y, Z = Z, X = X, iter = 3000, verbose = TRUE, varsel = TRUE)
saveRDS(fit, file.path(outdir, "S32_BKMR_fit.rds"))

# PIP（后验包含概率）
pip <- ExtractPIPs(fit)
write_csv(pip, file.path(outdir, "S32_BKMR_PIP.csv"))
print(pip)

# 单暴露剂量反应（其余固定在中位数）
pred <- PredictorResponseUnivar(fit, q.fixed = 0.5, min.plot.dist = 0.5)
write_csv(pred, file.path(outdir, "S32_BKMR_univar_doseresponse.csv"))

# 总体效应：25→75 分位对比
est <- OverallRiskSummaries(fit, qs = seq(0.25, 0.75, by = 0.05), q.fixed = 0.5)
write_csv(est, file.path(outdir, "S32_BKMR_overall_risk.csv"))

cat("== BKMR DONE ==\n")
