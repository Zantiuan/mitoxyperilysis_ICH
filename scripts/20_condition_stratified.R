# ============================================================
# 20_condition_stratified.R
# 按 condition（control / IS / HS）分层重算评分
# 目的：验证"髓系富集"结论在纯出血（HS）细胞中是否仍成立
# barcode 后缀 -1/-2/-3 = GEO 样本顺序 = control / IS / HS
# ============================================================
# --- portable repo-root detection ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})

OUT <- "results/stratified"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

sc <- readRDS("data/processed/GSE167593/GSE167593_seurat.rds")
cat("[INFO] cells:", ncol(sc), " genes:", nrow(sc), "\n")

# ---- 1. 用 barcode 后缀恢复 condition ----
suf <- sub(".*-", "", colnames(sc))
cond_map <- c("1" = "control", "2" = "IS", "3" = "HS")
sc$condition <- factor(unname(cond_map[suf]), levels = c("control", "IS", "HS"))
cat("[INFO] condition by barcode suffix:\n"); print(table(sc$condition))
cat("[INFO] celltype x condition:\n"); print(table(sc$celltype, sc$condition))
write.csv(as.data.frame(table(celltype = sc$celltype, condition = sc$condition)),
          file.path(OUT, "celltype_by_condition.csv"), row.names = FALSE)

# ---- 2. 验证后缀映射：出血后髓系 Hmox1/Hb 吞噬基因应升高 ----
dat <- GetAssayData(sc, layer = "data")
verify <- c("Hmox1", "Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt", "S100a8", "S100a9")
verify <- verify[toupper(verify) %in% toupper(rownames(dat))]
cat("[VERIFY] genes found:", paste(verify, collapse = ", "), "\n")
if (length(verify)) {
  gi <- match(verify, rownames(dat))
  myel <- which(sc$celltype %in% c("microglia", "macrophage"))
  vdat <- as.matrix(dat[gi, myel, drop = FALSE])
  vres <- do.call(rbind, lapply(levels(sc$condition), function(cd) {
    cells <- which(sc$condition[myel] == cd)
    data.frame(condition = cd, gene = verify,
               mean_expr = round(apply(vdat[, cells, drop = FALSE], 1, mean), 4))
  }))
  write.csv(vres, file.path(OUT, "condition_mapping_verification.csv"), row.names = FALSE)
  cat("[VERIFY] myeloid expression by condition:\n")
  print(xtabs(mean_expr ~ gene + condition, data = vres))
}

# ---- 3. 分层重算评分（每层内部独立 z-score，避免跨条件 scale 污染）----
score_genes <- intersect(toupper(MOXY_GENES), toupper(rownames(dat)))
gi <- match(score_genes, rownames(dat))
cat("[INFO] scoring genes:", length(score_genes), "/", length(MOXY_GENES), "\n")

calc_scores <- function(genes, cells, mat) {
  g <- match(toupper(genes), toupper(rownames(mat))); g <- g[!is.na(g)]
  m <- as.matrix(mat[g, cells, drop = FALSE])
  if (nrow(m) == 0) return(rep(NA_real_, length(cells)))
  zm <- t(scale(t(m)))
  zm[is.na(zm)] <- 0
  colMeans(zm)
}

moxy_strat <- rep(NA_real_, ncol(sc))
for (cd in levels(sc$condition)) {
  cells <- which(sc$condition == cd)
  v <- unname(calc_scores(score_genes, cells, dat))
  moxy_strat[cells] <- v
  cat("[INFO] scored", cd, ":", length(cells), "cells, assigned non-NA:", sum(!is.na(v)), "\n")
}
sc@meta.data$moxy_strat <- moxy_strat
cat("[DBG] moxy_strat non-NA total:", sum(!is.na(sc@meta.data$moxy_strat)),
    "| moxy_score non-NA:", sum(!is.na(sc@meta.data$moxy_score)), "\n")
cat("[INFO] strat assigned: non-NA =", sum(!is.na(sc@meta.data$moxy_strat)),
    " | global vs strat cor =",
    round(cor(sc@meta.data$moxy_score, sc@meta.data$moxy_strat, use = "complete.obs"), 3), "\n")

# ---- 4. 各 condition 内：各细胞类型评分均值（核心结论）----
summ <- do.call(rbind, lapply(levels(sc$condition), function(cd) {
  s <- sc[, sc$condition == cd]
  do.call(rbind, lapply(levels(droplevels(s$celltype)), function(ct) {
    x <- s$moxy_strat[s$celltype == ct]
    x <- x[!is.na(x)]
    data.frame(condition = cd, celltype = ct, n = length(x),
               mean = round(mean(x), 4), median = round(median(x), 4),
               sd = round(sd(x), 4))
  }))
}))
write.csv(summ, file.path(OUT, "score_by_celltype_condition.csv"), row.names = FALSE)
cat("\n===== 各条件下评分均值（层内 z-score）=====\n")
print(summ[order(summ$condition, -summ$mean), ])

# ---- 5. 核心检验：HS 组髓系 vs 非髓系 ----
myeloid <- c("microglia", "macrophage")
for (cd in levels(sc$condition)) {
  s <- sc[, sc$condition == cd]
  my <- s$moxy_strat[s$celltype %in% myeloid]; my <- my[!is.na(my)]
  nonmy <- s$moxy_strat[!(s$celltype %in% myeloid)]; nonmy <- nonmy[!is.na(nonmy)]
  w <- wilcox.test(my, nonmy)
  cat(sprintf("[TEST] %s: myeloid n=%d mean=%.4f | nonmyeloid n=%d mean=%.4f | p=%.3g\n",
              cd, length(my), mean(my), length(nonmy), mean(nonmy), w$p.value))
}

# ---- 6. 非髓系细胞内部：HS 组各类型分布（是否也有正分）----
nonmy_ct <- setdiff(levels(sc$celltype), myeloid)
cat("\n===== HS 组非髓系细胞评分分布 =====\n")
hs_nonmy <- summ[summ$condition == "HS" & summ$celltype %in% nonmy_ct, ]
print(hs_nonmy[order(-hs_nonmy$mean), ])

# ---- 7. 作图：三条件分面柱状图 ----
p <- ggplot(summ, aes(x = reorder(celltype, mean), y = mean, fill = condition)) +
  geom_col(position = position_dodge(0.8)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~condition, scales = "free_x") +
  coord_flip() + theme_bw(base_size = 11) +
  labs(x = NULL, y = "Mean mitoxyperilysis score (within-condition z)",
       title = "Stratified scoring by condition") +
  theme(legend.position = "none")
ggsave(file.path(OUT, "score_by_condition_facet.png"), p, width = 9, height = 7, dpi = 300)

# HS 组单独主图
hs <- summ[summ$condition == "HS", ]
hs$myeloid <- hs$celltype %in% myeloid
p2 <- ggplot(hs, aes(x = reorder(celltype, mean), y = mean, fill = myeloid)) +
  geom_col() + geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  coord_flip() + theme_bw(base_size = 11) +
  scale_fill_manual(values = c("TRUE" = "#c0392b", "FALSE" = "#7f8c8d"), guide = "none") +
  labs(x = NULL, y = "Mean score (within-HS z)",
       title = "Hemorrhagic-only: score by cell type")
ggsave(file.path(OUT, "score_HS_only.png"), p2, width = 7, height = 5, dpi = 300)

saveRDS(sc, file.path(OUT, "GSE167593_condition_scored.rds"))
cat("\n[DONE] stratified results in", OUT, "\n")
