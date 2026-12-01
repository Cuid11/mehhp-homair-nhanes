# R 复核包依赖安装脚本
# 用法: Rscript install_packages.R
pkgs <- c("tidyverse", "survey", "broom", "qgcomp")
new <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]
if (length(new)) {
  install.packages(new, repos = "https://cloud.r-project.org")
  cat("installed:", paste(new, collapse = ", "), "\n")
} else {
  cat("all packages already installed\n")
}
# 验证可加载
for (p in pkgs) {
  ok <- suppressPackageStartupMessages(require(p, character.only = TRUE))
  cat(sprintf("%-10s %s\n", p, ifelse(ok, "OK", "FAILED")))
}
