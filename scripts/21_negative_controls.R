# ============================================================
# 21_negative_controls.R
# 阴性对照：把"髓系富集"从同义反复变成有 p 值的比较
#  (A) 表达量匹配的随机 12 基因集置换检验 (1000 次)
#  (B) 剔除髓系标志基因后的剩余 5 核心基因重算
#  (C) 非髓系细胞内部的得分分布
# 关键：z-score 必须在整个 HS 组上做（与分层脚本一致），
#       再分别取髓系/非髓系均值；不能在髓系内部单独 scale（那样均值恒为 0）
# ============================================================
# --- portable repo-root detection ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(Seurat)})
set.seed(20261212)
OUT <- "results/stratified"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

sc <- readRDS(file.path(OUT, "GSE167593_condition_scored.rds"))
dat <- GetAssayData(sc, layer = "data")
cat("[INFO] cells:", ncol(sc), " genes:", nrow(dat), "\n")

myeloid <- c("microglia", "macrophage")
hs_cells <- which(sc$condition == "HS")
hs_my <- which(sc$celltype %in% myeloid & sc$condition == "HS")
hs_nonmy <- which(!(sc$celltype %in% myeloid) & sc$condition == "HS")
nm_my <- colnames(sc)[hs_my]; nm_nonmy <- colnames(sc)[hs_nonmy]
cat("[INFO] HS total:", length(hs_cells), "| HS myeloid:", length(hs_my),
    "| HS nonmyeloid:", length(hs_nonmy), "\n")

# 在给定基因上，对整个 HS 组所有细胞做 z-score，返回每个 HS 细胞的分数（命名向量）
hs_score <- function(gidx) {
  gidx <- gidx[!is.na(gidx)]
  m <- as.matrix(dat[gidx, hs_cells, drop = FALSE])
  zm <- t(scale(t(m))); zm[is.na(zm)] <- 0
  v <- colMeans(zm)
  names(v) <- colnames(sc)[hs_cells]
  v
}
gene_mean <- Matrix::rowMeans(dat)

# ---- 观测：真实 12 基因 ----
g12 <- match(toupper(MOXY_GENES), toupper(rownames(dat)))
g12 <- g12[!is.na(g12)]
obs_v <- hs_score(g12)
obs_my <- mean(obs_v[nm_my]); obs_nonmy <- mean(obs_v[nm_nonmy]); obs_diff <- obs_my - obs_nonmy
cat(sprintf("[OBS] true 12-gene: HS myeloid=%.4f | HS nonmyeloid=%.4f | diff=%.4f\n",
            obs_my, obs_nonmy, obs_diff))

# ---- (A) 表达量匹配的随机 12 基因置换 1000 次 ----
nperm <- 1000
bins <- cut(rank(gene_mean), breaks = 50, labels = FALSE)
g12_set <- unique(g12)
perm_diffs <- numeric(nperm)
for (i in seq_len(nperm)) {
  sampled <- integer(length(g12))
  for (j in seq_along(g12)) {
    b <- bins[g12[j]]
    pool <- which(bins == b & !(seq_along(gene_mean) %in% g12_set))
    sampled[j] <- sample(pool, 1)
  }
  v <- hs_score(unique(sampled))
  perm_diffs[i] <- mean(v[nm_my]) - mean(v[nm_nonmy])
  if (i %% 200 == 0) cat("[PERM]", i, "/", nperm, "\n")
}
p_perm <- (sum(perm_diffs >= obs_diff) + 1) / (nperm + 1)
cat(sprintf("[PERM-RESULT] null diff mean=%.4f sd=%.4f | observed=%.4f | p=%.4g\n",
            mean(perm_diffs), sd(perm_diffs), obs_diff, p_perm))
write.csv(data.frame(iter = seq_len(nperm), null_diff = perm_diffs),
          file.path(OUT, "permutation_null_distribution.csv"), row.names = FALSE)

# ---- (B) 剔除髓系标志后的 5 核心基因 ----
myeloid_markers <- c("TLR2","TLR4","TLR7","TLR8","MYD88","TNFRSF1A","TNFRSF1B")
core_nonmyeloid <- setdiff(MOXY_GENES, myeloid_markers)
cat("[CORE] genes:", paste(core_nonmyeloid, collapse = ", "), "\n")
gc <- match(toupper(core_nonmyeloid), toupper(rownames(dat))); gc <- gc[!is.na(gc)]
cv <- hs_score(gc)
core_my <- mean(cv[nm_my]); core_nonmy <- mean(cv[nm_nonmy])
w <- wilcox.test(cv[nm_my], cv[nm_nonmy])
cat(sprintf("[CORE-RESULT] HS myeloid=%.4f | nonmyeloid=%.4f | diff=%.4f | wilcox p=%.3g\n",
            core_my, core_nonmy, core_my - core_nonmy, w$p.value))
core_by_ct <- do.call(rbind, lapply(levels(sc$celltype), function(ct) {
  cn <- colnames(sc)[which(sc$celltype == ct & sc$condition == "HS")]
  if (!length(cn)) return(NULL)
  data.frame(celltype = ct, n = length(cn), mean_core = mean(cv[cn]))
}))
core_by_ct <- core_by_ct[order(-core_by_ct$mean_core), ]
cat("[CORE] HS by celltype:\n"); print(core_by_ct)
write.csv(core_by_ct, file.path(OUT, "core_nonmyeloid_by_celltype_HS.csv"), row.names = FALSE)

# ---- (C) 非髓系细胞内部：HS 组分布 ----
nm_by_ct <- do.call(rbind, lapply(setdiff(levels(sc$celltype), myeloid), function(ct) {
  cn <- colnames(sc)[which(sc$celltype == ct & sc$condition == "HS")]
  if (!length(cn)) return(NULL)
  v <- obs_v[cn]
  data.frame(celltype = ct, n = length(cn), mean = mean(v), median = median(v), sd = sd(v))
}))
nm_by_ct <- nm_by_ct[order(-nm_by_ct$mean), ]
cat("[NONMY] HS non-myeloid by celltype:\n"); print(nm_by_ct)
write.csv(nm_by_ct, file.path(OUT, "nonmyeloid_distribution_HS.csv"), row.names = FALSE)

# ---- 汇总 ----
summary <- data.frame(
  test = c("true_12gene_HS_myeloid_mean", "true_12gene_HS_nonmyeloid_mean",
           "true_12gene_diff", "perm_null_diff_mean", "perm_null_diff_sd",
           "perm_p_value", "core5_HS_myeloid_mean", "core5_HS_nonmyeloid_mean",
           "core5_wilcox_p"),
  value = c(obs_my, obs_nonmy, obs_diff, mean(perm_diffs), sd(perm_diffs), p_perm,
            core_my, core_nonmy, w$p.value))
write.csv(summary, file.path(OUT, "negative_controls_summary.csv"), row.names = FALSE)
cat("\n[DONE] negative controls saved to", OUT, "\n")
