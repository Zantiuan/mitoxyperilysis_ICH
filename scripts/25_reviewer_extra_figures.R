# ============================================================
# 25_reviewer_extra_figures.R
# 审稿修订新增图：
#  Fig. 2C 髓系高表达基因零分布 vs 观测差
#  Supplementary: 12 基因检出率热图（按细胞类型）
# ============================================================
repo_root <- getwd()
while (!file.exists(file.path(repo_root,"README.md")) && dirname(repo_root)!=repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({ library(ggplot2) })
OUT <- "results/stratified"
FIG <- "results/figures_submission"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ---- Fig 2C: myeloid-gene null distribution ----
nul <- read.csv(file.path(OUT, "myeloid_high_null_distribution.csv"))
sm  <- read.csv(file.path(OUT, "myeloid_high_null_summary.csv"))
obs <- sm$observed_diff[1]
pval <- sm$p_value[1]

p <- ggplot(nul, aes(x = null_diff)) +
  geom_histogram(aes(y = after_stat(count)), bins = 40, fill = "#9ecae1",
                 colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = obs, colour = "#c0392b", linewidth = 0.9, linetype = "solid") +
  geom_vline(xintercept = sm$myeloid_null_mean[1], colour = "#2c3e50",
             linewidth = 0.7, linetype = "dashed") +
  annotate("text", x = obs, y = Inf, label = sprintf("Observed = %.3f", obs),
           vjust = 1.2, hjust = -0.05, colour = "#c0392b", size = 3.5) +
  annotate("text", x = sm$myeloid_null_mean[1], y = Inf,
           label = sprintf("Myeloid-gene null = %.3f", sm$myeloid_null_mean[1]),
           vjust = 3.0, hjust = 0.5, colour = "#2c3e50", size = 3.5) +
  annotate("text", x = Inf, y = Inf,
           label = sprintf("p = %.3f (%d permutations)", pval, sm$n_permutations[1]),
           vjust = 1.2, hjust = 1.02, size = 3.5, colour = "#2c3e50") +
  coord_cartesian(ylim = c(0, 260)) +
  theme_bw(base_size = 11) +
  labs(x = "Myeloid - non-myeloid score difference (within-HS z)",
       y = "Number of permutations",
       title = "Expression-matched myeloid-gene null (n = 2,347 genes)",
       subtitle = "Observed 12-gene score is smaller than the myeloid-gene null") +
  theme(plot.title = element_text(size = 12, face = "bold"),
        plot.subtitle = element_text(size = 10, colour = "#555555"))
ggsave(file.path(FIG, "Fig2C_myeloid_null.png"), p, width = 7.2, height = 5, dpi = 300)
ggsave(file.path(FIG, "Fig2C_myeloid_null.pdf"), p, width = 7.2, height = 5)
ggsave(file.path(FIG, "Fig2C_myeloid_null.tiff"), p, width = 7.2, height = 5, dpi = 300, compression = "lzw")

# ---- Supplementary: detection-rate heatmap ----
det <- read.csv(file.path(OUT, "gene_detection_by_celltype_HS.csv"))
order_ct <- c("macrophage","microglia","OPC","endothelial","astrocyte",
              "oligodendrocyte","neuron","pericyte","Unknown")
det$celltype <- factor(det$celltype, levels = order_ct)
ord_genes <- c("TLR2","TLR4","TLR7","TLR8","MYD88","TNFRSF1A","TNFRSF1B",
               "BAK1","BAX","BID","RHOA","RICTOR")
det$gene <- factor(det$gene, levels = ord_genes)

p2 <- ggplot(det, aes(x = celltype, y = gene, fill = pct_expressing)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = round(pct_expressing, 0)), size = 2.6,
            colour = ifelse(det$pct_expressing > 50, "white", "#222222")) +
  scale_fill_gradient2(low = "#f7fbff", mid = "#6baed6", high = "#08306b",
                       midpoint = 30, limits = c(0, 100), name = "% cells\nexpressing") +
  theme_bw(base_size = 10) +
  labs(x = NULL, y = NULL,
       title = "Detection of the 12 signature genes by cell type (HS cells)",
       subtitle = "Top 7: innate-immune genes; bottom 5: non-immune core genes") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right",
        plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 9, colour = "#555555"))
ggsave(file.path(FIG, "FigS_detection_heatmap.png"), p2, width = 8.5, height = 6, dpi = 300)
ggsave(file.path(FIG, "FigS_detection_heatmap.pdf"), p2, width = 8.5, height = 6)
ggsave(file.path(FIG, "FigS_detection_heatmap.tiff"), p2, width = 8.5, height = 6, dpi = 300, compression = "lzw")

cat("[DONE] extra figures saved to", FIG, "\n")
