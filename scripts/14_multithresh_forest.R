# ============================================================
# 14_multithresh_forest.R -- RICTOR 多阈值 × 多队列 IVW 效应对比图
# 输入 results/RICTOR_multithresh_IVW_summary.csv
# 输出 results/figures/RICTOR_multithresh_effect.png
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
suppressPackageStartupMessages({library(ggplot2)})
f <- "results/RICTOR_multithresh_IVW_summary.csv"
if (!file.exists(f)) { message("[SKIP] 无多阈值汇总表"); quit(status = 0) }
d <- read.csv(f, stringsAsFactors = FALSE)
for (cc in c("b", "se", "pval", "OR", "CI_lo", "CI_hi", "n_iv", "threshold")) d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
th_label <- function(x) {
  if (x <= 5e-6) "5e-6 (3 SNP)" else if (x <= 5e-5) "5e-5 (4 SNP)" else "5e-4 (9 SNP)"
}
d$th <- factor(vapply(d$threshold, th_label, character(1)),
               levels = c("5e-6 (3 SNP)", "5e-5 (4 SNP)", "5e-4 (9 SNP)"))
d$sig <- d$pval < 0.05
d$label_ds <- d$dataset

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
p <- ggplot(d, aes(x = b, y = th, color = factor(role, levels = c("discovery", "replication", "sensitivity", "negative_control")))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se), height = 0.15, linewidth = 0.7) +
  geom_point(aes(shape = sig), size = 2.8) +
  scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 19), guide = "none") +
  facet_wrap(~ label_ds, ncol = 1, scales = "free_x") +
  labs(title = "RICTOR eQTL effect on ICH across IVW thresholds and cohorts",
       subtitle = "Point = IVW beta; bar = 95% CI; filled = p<0.05; color = cohort role",
       x = "IVW beta (log-odds)", y = "eQTL threshold", color = "Role") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 9),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, color = "grey40"))
ggsave("results/figures/RICTOR_multithresh_effect.png", p, width = 9, height = 9, dpi = 180)
cat("[OK] 多阈值效应对比图已保存\n")
