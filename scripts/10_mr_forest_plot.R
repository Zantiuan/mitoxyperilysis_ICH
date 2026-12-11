# ============================================================
# 10_mr_forest_plot.R -- MR 结果森林图（IVW 主效应）
# 输入 results/MR_summary.csv；输出 results/figures/MR_forest_IVW.png
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
suppressPackageStartupMessages({library(ggplot2)})

f <- "results/MR_summary.csv"
if (!file.exists(f)) { message("[SKIP] 无 MR_summary.csv"); quit(status = 0) }
d <- read.csv(f, stringsAsFactors = FALSE)
d$b <- suppressWarnings(as.numeric(d$b)); d$se <- suppressWarnings(as.numeric(d$se))
d$pval <- suppressWarnings(as.numeric(d$pval))
ivw <- d[grepl("Inverse variance", d$method, ignore.case = TRUE), ]
ivw <- ivw[!is.na(ivw$b) & !is.na(ivw$se), ]
if (!nrow(ivw)) { message("[SKIP] 无 IVW 结果"); quit(status = 0) }

ivw <- ivw[order(ivw$b), ]
ivw$gene <- factor(ivw$gene, levels = ivw$gene)
ivw$lo <- ivw$b - 1.96 * ivw$se
ivw$hi <- ivw$b + 1.96 * ivw$se
ivw$sig <- ifelse(ivw$pval < 0.05, "p < 0.05", "NS")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
p <- ggplot(ivw, aes(x = b, y = gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = lo, xmax = hi, color = sig), height = 0.25, linewidth = 0.8) +
  geom_point(aes(color = sig), size = 2.6) +
  scale_color_manual(values = c("p < 0.05" = "#c0392b", "NS" = "#7f8c8d")) +
  labs(title = "eQTL effects on Intracerebral hemorrhage (IVW)",
       subtitle = "OpenGWAS outcome: ebi-a-GCST90018870 | error bar = 95% CI",
       x = "IVW beta (log-odds)", y = NULL, color = "Significance") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, color = "grey40"))
ggsave("results/figures/MR_forest_IVW.png", p, width = 7.2, height = 6.5, dpi = 180)
cat("[OK] 森林图已保存，基因数：", nrow(ivw), "\n")
