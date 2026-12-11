# ============================================================
# 12_replication_forest.R -- RICTOR 跨队列 replication 森林图
# 输入 results/RICTOR_replication_IVW_summary.csv
# 输出 results/figures/RICTOR_replication_forest.png
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

f <- "results/RICTOR_replication_IVW_summary.csv"
if (!file.exists(f)) { message("[SKIP] 无 replication 汇总表"); quit(status = 0) }
d <- read.csv(f, stringsAsFactors = FALSE)
for (cc in c("OR", "CI_lo", "CI_hi", "pval")) d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
d <- d[order(d$OR), ]
d$dataset <- factor(d$dataset, levels = d$dataset)
d$grp <- ifelse(d$role == "negative_control", "Negative control", "ICH cohort")
d$sig <- ifelse(d$pval < 0.05, "p < 0.05", "NS")
d$label <- paste0(d$dataset, "  OR=", signif(d$OR, 3),
                  " [", signif(d$CI_lo, 3), ", ", signif(d$CI_hi, 3), "]",
                  "  p=", signif(d$pval, 3))
d$label <- factor(d$label, levels = d$label)

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
p <- ggplot(d, aes(x = OR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi, color = grp), height = 0.22, linewidth = 0.9) +
  geom_point(aes(color = grp), size = 3) +
  scale_color_manual(values = c("ICH cohort" = "#c0392b", "Negative control" = "#2c3e50")) +
  labs(title = "RICTOR eQTL effects on ICH: cross-cohort replication",
       subtitle = "IVW estimate; red = ICH cohorts, dark = ischemic-stroke negative control",
       x = "Odds ratio (95% CI) per SD increase in RICTOR expression", y = NULL, color = "Panel") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
        axis.text.y = element_text(size = 9))
ggsave("results/figures/RICTOR_replication_forest.png", p, width = 8.5, height = 5.2, dpi = 180)
cat("[OK] replication 森林图已保存，队列数:", nrow(d), "\n")
