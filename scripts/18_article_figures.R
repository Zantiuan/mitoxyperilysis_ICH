# ============================================================
# 18_article_figures.R -- 单细胞描述性文章 3 张补图（图2/3/4）
# IBRO Neuroscience Reports 投稿配图，300 dpi，图内文字精简
# 图2: 按细胞类型的 mitoxyperilysis 评分（小提琴+均值点）
# 图3: CellChat 髓系细胞通讯 High vs Low（通讯数 + 权重）
# 图4: bulk 队列评分-免疫签名相关性热图
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(ggplot2); library(dplyr)
  library(reshape2)
})
FIG <- "results/figures"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# IBRO 统一配色（色盲友好，中性）
C_HIGH <- "#C0392B"   # High 组 / 髓系
C_LOW  <- "#2471A3"   # Low 组
C_GREY <- "#7F8C8D"

theme_ibr <- function(base = 12) {
  theme_bw(base_size = base) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.text = element_text(colour = "black", size = base - 1),
      axis.title = element_text(colour = "black", size = base),
      legend.title = element_blank(),
      legend.text = element_text(size = base - 1),
      strip.text = element_text(size = base, face = "bold")
    )
}

# ------------------------------------------------------------
# 图 2：按细胞类型的 mitoxyperilysis 评分
# ------------------------------------------------------------
sc <- readRDS("data/processed/GSE167593/GSE167593_seurat.rds")
ct <- as.data.frame(sc@meta.data[, c("celltype", "moxy_score")])
ct$celltype <- as.character(ct$celltype)
# 按均值排序，髓系置顶强调
ord <- ct %>% group_by(celltype) %>% summarise(m = mean(moxy_score)) %>% arrange(desc(m)) %>% pull(celltype)
ct$celltype <- factor(ct$celltype, levels = ord)
# 髓系高亮，其余灰
myel <- c("macrophage", "microglia")
ct$grp <- ifelse(ct$celltype %in% myel, "Myeloid", "Other")

p2 <- ggplot(ct, aes(x = celltype, y = moxy_score, fill = grp)) +
  geom_violin(width = 0.8, scale = "width", alpha = 0.75, colour = NA) +
  stat_summary(fun = mean, geom = "point", size = 3, colour = "black") +
  stat_summary(fun = mean, geom = "errorbar", fun.max = function(x) mean(x)+sd(x)/sqrt(length(x)),
               fun.min = function(x) mean(x)-sd(x)/sqrt(length(x)), width = 0.2, colour = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = C_GREY, linewidth = 0.5) +
  scale_fill_manual(values = c(Myeloid = C_HIGH, Other = "#95A5A6")) +
  labs(x = NULL, y = "Mitoxyperilysis score") +
  theme_ibr() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "none")
ggsave(file.path(FIG, "Fig2_score_by_celltype.png"), p2,
       width = 8.5, height = 5.5, dpi = 300, bg = "white")
message("[OK] Fig2_score_by_celltype.png")

# 图2b：均值条形图（数值标注版，更直观）
ctm <- ct %>% group_by(celltype) %>% summarise(
  mean = mean(moxy_score), sd = sd(moxy_score), n = n(), .groups = "drop")
ctm$grp <- ifelse(ctm$celltype %in% myel, "Myeloid", "Other")
p2b <- ggplot(ctm, aes(x = reorder(celltype, mean), y = mean, fill = grp)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd/sqrt(n), ymax = mean + sd/sqrt(n)), width = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = C_GREY, linewidth = 0.5) +
  scale_fill_manual(values = c(Myeloid = C_HIGH, Other = "#95A5A6")) +
  coord_flip() +
  labs(x = NULL, y = "Mean mitoxyperilysis score (± SEM)") +
  theme_ibr() + theme(legend.position = "none")
ggsave(file.path(FIG, "Fig2b_score_barplot.png"), p2b,
       width = 8, height = 5.5, dpi = 300, bg = "white")
message("[OK] Fig2b_score_barplot.png")

# ------------------------------------------------------------
# 图 3：CellChat 通讯数 High vs Low
# ------------------------------------------------------------
ccH <- readRDS("data/processed/GSE167593/GSE167593_cellchat_High.rds")
ccL <- readRDS("data/processed/GSE167593/GSE167593_cellchat_Low.rds")

make_net_df <- function(cc, label) {
  d <- expand.grid(sender = rownames(cc@net$count), receiver = colnames(cc@net$count))
  d$count <- as.vector(cc@net$count)
  d$weight <- as.vector(cc@net$weight)
  d$pair <- paste0(d$sender, " \u2192 ", d$receiver)
  d$group <- label
  d
}
net <- rbind(make_net_df(ccH, "High"), make_net_df(ccL, "Low"))
net$pair <- factor(net$pair, levels = c("macrophage \u2192 macrophage",
                                        "macrophage \u2192 microglia",
                                        "microglia \u2192 macrophage",
                                        "microglia \u2192 microglia"))
# 图内用缩写，防止倾斜标签被截断：M\u03c6 = macrophage, Mg = microglia
net$pair_lab <- factor(ifelse(net$pair == "macrophage \u2192 macrophage", "M\u03c6 \u2192 M\u03c6",
                       ifelse(net$pair == "macrophage \u2192 microglia", "M\u03c6 \u2192 Mg",
                       ifelse(net$pair == "microglia \u2192 macrophage", "Mg \u2192 M\u03c6",
                              "Mg \u2192 Mg"))),
                       levels = c("M\u03c6 \u2192 M\u03c6", "M\u03c6 \u2192 Mg",
                                  "Mg \u2192 M\u03c6", "Mg \u2192 Mg"))

p3a <- ggplot(net, aes(x = pair_lab, y = count, fill = group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = count, y = count + 0.7), position = position_dodge(width = 0.7),
            size = 3.8, colour = "black") +
  scale_fill_manual(values = c(High = C_HIGH, Low = C_LOW)) +
  labs(x = NULL, y = "Number of inferred interactions") +
  theme_ibr() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "bottom", legend.box = "horizontal")
ggsave(file.path(FIG, "Fig3a_cellchat_counts.png"), p3a,
       width = 8, height = 5.5, dpi = 300, bg = "white")
message("[OK] Fig3a_cellchat_counts.png")

p3b <- ggplot(net, aes(x = pair_lab, y = weight, fill = group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c(High = C_HIGH, Low = C_LOW)) +
  labs(x = NULL, y = "Interaction weight") +
  theme_ibr() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "bottom", legend.box = "horizontal")
ggsave(file.path(FIG, "Fig3b_cellchat_weight.png"), p3b,
       width = 8, height = 5.5, dpi = 300, bg = "white")
message("[OK] Fig3b_cellchat_weight.png")

# ------------------------------------------------------------
# 图 4：bulk 队列评分-免疫签名相关热图
# ------------------------------------------------------------
imm <- read.csv("results/immune_signature_summary.csv", stringsAsFactors = FALSE)
# 只保留有相关系数的行，构造 signature x GSE 矩阵
imm <- imm[!is.na(imm$cor_moxy), ]
mat <- dcast(imm, signature ~ gse, value.var = "cor_moxy")
rn <- mat$signature
mat <- as.matrix(mat[, -1]); rownames(mat) <- rn
sig_order <- c("MACROPHAGE", "MICROGLIA", "LYSIS", "OXID", "M2", "M1")
sig_order <- intersect(sig_order, rownames(mat))
mat <- mat[sig_order, , drop = FALSE]

melted <- melt(mat)
colnames(melted) <- c("signature", "cohort", "r")
melted$signature <- factor(melted$signature, levels = rev(rownames(mat)))

p4 <- ggplot(melted, aes(x = cohort, y = signature, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(is.na(r), "", sprintf("%.2f", r))), size = 3.5,
            colour = "black") +
  scale_fill_gradient2(low = C_LOW, mid = "#F8F9F9", high = C_HIGH,
                       midpoint = 0, limits = c(-1, 1), na.value = "#E5E7E9") +
  labs(x = NULL, y = NULL) +
  theme_ibr() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.title = element_text(size = 10))
ggsave(file.path(FIG, "Fig4_bulk_correlation_heatmap.png"), p4,
       width = 8, height = 5, dpi = 300, bg = "white")
message("[OK] Fig4_bulk_correlation_heatmap.png")

cat("\n[DONE] 全部 5 张图已生成（图2/2b/3a/3b/4）\n")
