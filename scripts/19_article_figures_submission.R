# ============================================================
# 19_article_figures_submission.R
# 生成投稿级配图：矢量 PDF + 600 dpi TIFF + 600 dpi PNG（Word 内嵌）
# 期刊规格：线图 >=1000 dpi（用矢量 PDF 满足）；组合图/彩图 >=500 dpi
# 图内文字精简：UMAP 去簇数字标签，缩写（Mφ/Mg）在图注解释
# 输出目录：results/figures/submission/
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(ggplot2); library(dplyr); library(reshape2)
})
FIG <- "results/figures/submission"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

C_HIGH <- "#C0392B"; C_LOW <- "#2471A3"; C_GREY <- "#7F8C8D"

theme_ibr <- function(base = 12) {
  theme_bw(base_size = base) +
    theme(
      panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
      axis.text = element_text(colour = "black", size = base - 1),
      axis.title = element_text(colour = "black", size = base),
      legend.title = element_blank(), legend.text = element_text(size = base - 1),
      strip.text = element_text(size = base, face = "bold")
    )
}

# 统一保存：矢量 PDF + 600dpi TIFF + 600dpi PNG
save_triple <- function(plot, basename, w, h) {
  # 矢量 PDF（线图无限分辨率，满足 >=1000 dpi）
  ggplot2::ggsave(file.path(FIG, paste0(basename, ".pdf")), plot,
                  width = w, height = h, device = "pdf", bg = "white")
  # 600 dpi TIFF（组合图/彩图 >=500 dpi，线图位图版）
  ggplot2::ggsave(file.path(FIG, paste0(basename, ".tif")), plot,
                  width = w, height = h, dpi = 600, device = "tiff",
                  compression = "lzw", bg = "white")
  # 600 dpi PNG（用于 Word 内嵌，保证视觉质量）
  ggplot2::ggsave(file.path(FIG, paste0(basename, ".png")), plot,
                  width = w, height = h, dpi = 600, bg = "white")
  message("[OK] ", basename, " (pdf + tif + png @600dpi)")
}

# ------------------------------------------------------------
# Fig 1：UMAP（去簇标签，保留图例；颜色即细胞类型，缩写留图注）
# ------------------------------------------------------------
sc <- readRDS("data/processed/GSE167593/GSE167593_seurat.rds")
# 图内不放标题（IBRO 要求标题只在图注），去掉默认 "celltype" title
p1 <- Seurat::DimPlot(sc, reduction = "umap", group.by = "celltype",
                      label = FALSE, pt.size = 0.3) +
  labs(x = "UMAP 1", y = "UMAP 2", title = NULL) +
  theme_ibr(12) + theme(legend.title = element_blank(), plot.title = element_blank())
save_triple(p1, "Fig1_umap_celltype", 7.0, 5.5)

# ------------------------------------------------------------
# Fig 2：按细胞类型的 mitoxyperilysis 评分（小提琴 + 均值点）
# ------------------------------------------------------------
ct <- as.data.frame(sc@meta.data[, c("celltype", "moxy_score")])
ct$celltype <- as.character(ct$celltype)
ord <- ct %>% group_by(celltype) %>% summarise(m = mean(moxy_score)) %>%
  arrange(desc(m)) %>% pull(celltype)
ct$celltype <- factor(ct$celltype, levels = ord)
myel <- c("macrophage", "microglia")
ct$grp <- ifelse(ct$celltype %in% myel, "Myeloid", "Other")
p2 <- ggplot(ct, aes(x = celltype, y = moxy_score, fill = grp)) +
  geom_violin(width = 0.8, scale = "width", alpha = 0.75, colour = NA) +
  stat_summary(fun = mean, geom = "point", size = 3, colour = "black") +
  stat_summary(fun = mean, geom = "errorbar",
               fun.max = function(x) mean(x) + sd(x)/sqrt(length(x)),
               fun.min = function(x) mean(x) - sd(x)/sqrt(length(x)),
               width = 0.2, colour = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = C_GREY, linewidth = 0.5) +
  scale_fill_manual(values = c(Myeloid = C_HIGH, Other = "#95A5A6")) +
  labs(x = NULL, y = "Mitoxyperilysis score") +
  theme_ibr() + theme(axis.text.x = element_text(angle = 40, hjust = 1),
                      legend.position = "none")
save_triple(p2, "Fig2_score_by_celltype", 8.5, 5.5)

# 图 2B：均值条形图
ctm <- ct %>% group_by(celltype) %>% summarise(
  mean = mean(moxy_score), sd = sd(moxy_score), n = n(), .groups = "drop")
ctm$grp <- ifelse(ctm$celltype %in% myel, "Myeloid", "Other")
p2b <- ggplot(ctm, aes(x = reorder(celltype, mean), y = mean, fill = grp)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd/sqrt(n), ymax = mean + sd/sqrt(n)), width = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = C_GREY, linewidth = 0.5) +
  scale_fill_manual(values = c(Myeloid = C_HIGH, Other = "#95A5A6")) +
  coord_flip() + labs(x = NULL, y = "Mean mitoxyperilysis score (± SEM)") +
  theme_ibr() + theme(legend.position = "none")
save_triple(p2b, "Fig2b_score_barplot", 8.0, 5.5)

# ------------------------------------------------------------
# Fig 3：CellChat 髓系通讯 High vs Low（缩写 Mφ/Mg 在图注解释）
# ------------------------------------------------------------
ccH <- readRDS("data/processed/GSE167593/GSE167593_cellchat_High.rds")
ccL <- readRDS("data/processed/GSE167593/GSE167593_cellchat_Low.rds")
make_net_df <- function(cc, label) {
  d <- expand.grid(sender = rownames(cc@net$count), receiver = colnames(cc@net$count))
  d$count <- as.vector(cc@net$count); d$weight <- as.vector(cc@net$weight)
  d$pair <- paste0(d$sender, " \u2192 ", d$receiver); d$group <- label; d
}
net <- rbind(make_net_df(ccH, "High"), make_net_df(ccL, "Low"))
lv <- c("macrophage \u2192 macrophage", "macrophage \u2192 microglia",
        "microglia \u2192 macrophage", "microglia \u2192 microglia")
net$pair <- factor(net$pair, levels = lv)
net$pair_lab <- factor(
  ifelse(net$pair == lv[1], "M\u03c6 \u2192 M\u03c6",
  ifelse(net$pair == lv[2], "M\u03c6 \u2192 Mg",
  ifelse(net$pair == lv[3], "Mg \u2192 M\u03c6", "Mg \u2192 Mg"))),
  levels = c("M\u03c6 \u2192 M\u03c6", "M\u03c6 \u2192 Mg", "Mg \u2192 M\u03c6", "Mg \u2192 Mg"))
p3a <- ggplot(net, aes(x = pair_lab, y = count, fill = group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = count, y = count + 0.7), position = position_dodge(width = 0.7),
            size = 3.8, colour = "black") +
  scale_fill_manual(values = c(High = C_HIGH, Low = C_LOW)) +
  labs(x = NULL, y = "Number of inferred interactions") +
  theme_ibr() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
                      legend.position = "bottom", legend.box = "horizontal")
save_triple(p3a, "Fig3a_cellchat_counts", 8.0, 5.5)
p3b <- ggplot(net, aes(x = pair_lab, y = weight, fill = group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c(High = C_HIGH, Low = C_LOW)) +
  labs(x = NULL, y = "Interaction weight") +
  theme_ibr() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
                      legend.position = "bottom", legend.box = "horizontal")
save_triple(p3b, "Fig3b_cellchat_weight", 8.0, 5.5)

# ------------------------------------------------------------
# Fig 4：bulk 队列评分-免疫签名相关热图
# ------------------------------------------------------------
imm <- read.csv("results/immune_signature_summary.csv", stringsAsFactors = FALSE)
imm <- imm[!is.na(imm$cor_moxy), ]
mat <- dcast(imm, signature ~ gse, value.var = "cor_moxy")
rn <- mat$signature; mat <- as.matrix(mat[, -1]); rownames(mat) <- rn
sig_order <- intersect(c("MACROPHAGE", "MICROGLIA", "LYSIS", "OXID", "M2", "M1"), rownames(mat))
mat <- mat[sig_order, , drop = FALSE]
melted <- melt(mat); colnames(melted) <- c("signature", "cohort", "r")
melted$signature <- factor(melted$signature, levels = rev(rownames(mat)))
p4 <- ggplot(melted, aes(x = cohort, y = signature, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(is.na(r), "", sprintf("%.2f", r))), size = 3.5, colour = "black") +
  scale_fill_gradient2(low = C_LOW, mid = "#F8F9F9", high = C_HIGH,
                       midpoint = 0, limits = c(-1, 1), na.value = "#E5E7E9") +
  labs(x = NULL, y = NULL) + theme_ibr() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.title = element_text(size = 10))
save_triple(p4, "Fig4_bulk_correlation_heatmap", 8.0, 5.0)

cat("\n[DONE] 投稿级配图已生成于 ", FIG, "\n")
