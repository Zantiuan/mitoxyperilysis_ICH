# ============================================================
# 17_robustness_heatmap.R -- 稳健性筛选结果可视化
# 输入 results/screen_all_genes_MR_all.csv + gene_robustness_score.csv
# 输出 figures/robustness_heatmap.png + robustness_score.png
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
RESULTS <- "results"
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})
FIG <- file.path(RESULTS, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

d <- read.csv(file.path(RESULTS, "screen_all_genes_MR_all.csv"), stringsAsFactors = FALSE)
d <- d[d$method == "Inverse variance weighted", ]
for (cc in c("b", "pval", "threshold", "n_iv")) d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))
main_thr <- max(d$threshold, na.rm = TRUE)
dm <- d[d$threshold == main_thr, ]

# ---- 图1：基因 × 队列 IVW beta 热图（主阈值）----
hm <- dm[, c("gene", "dataset", "b", "pval")]
hm$sig <- ifelse(hm$pval < 0.05, "*", "")
hm$label <- sprintf("%+.2f%s", hm$b, hm$sig)
ds_order <- c("European ICH (discovery)", "East Asian ICH", "FinnGen ICH",
              "FinnGen ICH (EXNONE)", "Ischemic stroke")
hm$dataset <- factor(hm$dataset, levels = ds_order)
p1 <- ggplot(hm, aes(x = dataset, y = gene, fill = b)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 3) +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
                       midpoint = 0, name = "IVW beta") +
  labs(title = "Gene x Cohort IVW effects (p<5e-4, * p<0.05)",
       x = "", y = "") +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
                     axis.text.y = element_text(size = 9),
                     legend.position = "right")
ggsave(file.path(FIG, "robustness_heatmap.png"), p1, width = 9, height = 6, dpi = 150)
cat("[OK] robustness_heatmap.png\n")

# ---- 图2：稳健性评分条形图 ----
sf <- file.path(RESULTS, "gene_robustness_score.csv")
if (file.exists(sf)) {
  sc <- read.csv(sf, stringsAsFactors = FALSE)
  sc <- sc[order(-sc$score), ]; sc$gene <- factor(sc$gene, levels = rev(sc$gene))
  p2 <- ggplot(sc, aes(x = gene, y = score, fill = score)) +
    geom_col() + coord_flip() +
    scale_fill_gradient(low = "#deebf7", high = "#08519c", name = "Score") +
    geom_text(aes(label = score), hjust = -0.3, size = 3.5) +
    labs(title = "MR robustness score (max 6)", x = "", y = "Score") +
    theme_bw() + theme(legend.position = "none") + ylim(0, 6.5)
  ggsave(file.path(FIG, "robustness_score.png"), p2, width = 7, height = 6, dpi = 150)
  cat("[OK] robustness_score.png\n")
}
