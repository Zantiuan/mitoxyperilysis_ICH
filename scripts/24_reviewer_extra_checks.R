# ============================================================
# 24_reviewer_extra_checks.R
# 审稿补充计算（第二轮）：
#  (P4) 5 个非免疫核心基因 + 7 个免疫基因在各细胞类型的检出率/平均表达量
#       —— 判定"5 基因评分只是噪声"这一竞争解释能否排除
#  (P2) 髓系高表达基因零分布：从髓系特异高表达基因中表达量匹配抽 12 基因
#       —— 检验"任何髓系高表达基因集都会给出同样富集"这一真正竞争假设
#  (P6) condition 身份的独立验证：IS 缺血基因 / HS 血红素-红细胞基因 / 细胞比例
# ============================================================
repo_root <- getwd()
while (!file.exists(file.path(repo_root,"README.md")) && dirname(repo_root)!=repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({ library(Seurat) })
set.seed(20261212)
OUT <- "results/stratified"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

sc  <- readRDS(file.path(OUT, "GSE167593_condition_scored.rds"))
dat <- GetAssayData(sc, layer = "data")     # log-normalized
raw <- tryCatch(GetAssayData(sc, layer = "counts"), error = function(e) NULL)

hs_my    <- which(sc$celltype %in% c("microglia", "macrophage") & sc$condition == "HS")
hs_nonmy <- which(!(sc$celltype %in% c("microglia", "macrophage")) & sc$condition == "HS")
nm_my    <- colnames(sc)[hs_my]
nm_nonmy <- colnames(sc)[hs_nonmy]
cat("[INFO] HS myeloid:", length(hs_my), "| HS nonmyeloid:", length(hs_nonmy), "\n")

# ============================================================
# (P4) 检出率与表达量
# ============================================================
immune_genes <- c("TLR2","TLR4","TLR7","TLR8","MYD88","TNFRSF1A","TNFRSF1B")
core_genes   <- c("BAK1","BAX","BID","RHOA","RICTOR")
all11 <- c(core_genes, immune_genes)
up <- toupper(rownames(dat))

detect_one <- function(gene) {
  g <- match(toupper(gene), up)
  if (is.na(g)) return(NULL)
  v <- as.numeric(dat[g, ])          # log-normalized, 0 = not detected
  if (!is.null(raw)) {
    rv <- as.numeric(raw[g, ])       # counts for detection
    detected <- rv > 0
  } else {
    detected <- v > 0
  }
  do.call(rbind, lapply(levels(sc$celltype), function(ct) {
    idx <- which(sc$celltype == ct & sc$condition == "HS")
    if (!length(idx)) return(NULL)
    data.frame(gene = gene, celltype = ct, n = length(idx),
               pct_expressing = round(100 * mean(detected[idx]), 2),
               mean_log_expr = round(mean(v[idx]), 4),
               mean_expr_positive = round(mean(v[idx][detected[idx]]), 4))
  }))
}
det <- do.call(rbind, lapply(all11, detect_one))
det$group <- ifelse(det$gene %in% immune_genes, "immune_7", "core_5")
write.csv(det, file.path(OUT, "gene_detection_by_celltype_HS.csv"), row.names = FALSE)

# 汇总：全 HS 层面的总体检出率
det_overall <- do.call(rbind, lapply(all11, function(gene) {
  g <- match(toupper(gene), up); if (is.na(g)) return(NULL)
  v <- as.numeric(dat[g, hs_cells_tmp <- which(sc$condition == "HS")])
  if (!is.null(raw)) detected <- as.numeric(raw[g, hs_cells_tmp]) > 0 else detected <- v > 0
  data.frame(gene = gene,
             group = ifelse(gene %in% immune_genes, "immune_7", "core_5"),
             pct_expressing_HS = round(100 * mean(detected), 2),
             mean_log_expr_HS = round(mean(v), 4))
}))
write.csv(det_overall, file.path(OUT, "gene_detection_overall_HS.csv"), row.names = FALSE)

cat("\n===== (P4) overall detection in HS (all cells) =====\n")
print(det_overall[order(-det_overall$pct_expressing_HS), ])
cat("\n----- core_5 by cell type (pct expressing / mean log expr) -----\n")
print(xtabs(pct_expressing ~ gene + celltype, data = det[det$group == "core_5", ]))
cat("\n----- immune_7 by cell type (pct expressing) -----\n")
print(xtabs(pct_expressing ~ gene + celltype, data = det[det$group == "immune_7", ]))

# ============================================================
# (P2) 髓系高表达基因零分布
# ============================================================
hs_all <- which(sc$condition == "HS")
gene_mean_all <- Matrix::rowMeans(dat)
my_mean <- Matrix::rowMeans(dat[, hs_my, drop = FALSE])
nonmy_mean <- Matrix::rowMeans(dat[, hs_nonmy, drop = FALSE])
# log2FC（加伪计数），只保留在 HS 中表达的基因
lfc <- log2((my_mean + 0.01) / (nonmy_mean + 0.01))
expr_ok <- gene_mean_all > 0.01
# 髓系高表达基因池：log2FC > 0.5 且检出
myeloid_hi <- which(expr_ok & lfc > 0.5)
cat("\n[P2] myeloid-high gene pool size:", length(myeloid_hi), "\n")

# 观测差（真实 12 基因），在整个 HS 上 z-score
hs_score <- function(gidx) {
  gidx <- gidx[!is.na(gidx)]
  m <- as.matrix(dat[gidx, hs_all, drop = FALSE])
  zm <- t(scale(t(m))); zm[is.na(zm)] <- 0
  v <- colMeans(zm); names(v) <- colnames(sc)[hs_all]
  v
}
g12 <- match(toupper(MOXY_GENES), up); g12 <- g12[!is.na(g12)]
obs_v <- hs_score(g12)
obs_diff <- mean(obs_v[nm_my]) - mean(obs_v[nm_nonmy])
cat(sprintf("[P2] observed 12-gene diff = %.4f\n", obs_diff))

# 表达量匹配：把基因按整体表达分箱，观测 12 基因所在箱
bins <- cut(rank(gene_mean_all), breaks = 50, labels = FALSE)
obs_bins <- bins[g12]
# 从髓系高表达池中，按箱匹配抽 12 个（每箱抽一个同箱的髓系高表达基因）
nperm2 <- 1000
perm_diff_myeloid <- numeric(nperm2)
for (i in seq_len(nperm2)) {
  samp <- integer(length(obs_bins))
  for (j in seq_along(obs_bins)) {
    b <- obs_bins[j]
    pool <- myeloid_hi[bins[myeloid_hi] == b]
    if (!length(pool)) pool <- myeloid_hi   # 该箱无髓系高表达基因则退回全池
    samp[j] <- sample(pool, 1)
  }
  v <- hs_score(unique(samp))
  perm_diff_myeloid[i] <- mean(v[nm_my]) - mean(v[nm_nonmy])
  if (i %% 250 == 0) cat("[P2-PERM]", i, "/", nperm2, "\n")
}
p2 <- (sum(perm_diff_myeloid >= obs_diff) + 1) / (nperm2 + 1)
cat(sprintf("[P2-RESULT] myeloid-high null: mean=%.4f sd=%.4f | observed=%.4f | p=%.4g\n",
            mean(perm_diff_myeloid), sd(perm_diff_myeloid), obs_diff, p2))
write.csv(data.frame(iter = seq_len(nperm2), null_diff = perm_diff_myeloid),
          file.path(OUT, "myeloid_high_null_distribution.csv"), row.names = FALSE)

sum_p2 <- data.frame(
  observed_diff = obs_diff,
  myeloid_null_mean = mean(perm_diff_myeloid),
  myeloid_null_sd = sd(perm_diff_myeloid),
  myeloid_null_q25 = quantile(perm_diff_myeloid, 0.25),
  myeloid_null_q75 = quantile(perm_diff_myeloid, 0.75),
  myeloid_null_q95 = quantile(perm_diff_myeloid, 0.95),
  p_value = p2, n_permutations = nperm2,
  myeloid_pool_size = length(myeloid_hi))
write.csv(sum_p2, file.path(OUT, "myeloid_high_null_summary.csv"), row.names = FALSE)

# ============================================================
# (P6) condition 身份独立验证
# ============================================================
# (a) 多基因面板：髓系细胞中，各 condition 的平均表达
panels <- list(
  heal_and_erythrocyte = c("Hba-a1","Hba-a2","Hbb-bs","Hbb-bt","Hmox1","Slc4a1","Alas2"),
  ischemia_hypoxia     = c("Vegfa","Hif1a","Slc2a1","Ldha","Bnip3","Nos2","S100a8","S100a9"),
  myeloid_activation   = c("Tlr2","Tlr4","Myd88","Cd14","Lyz2","Fcgr3")
)
myel <- hs_idx <- which(sc$celltype %in% c("microglia", "macrophage"))
p6_rows <- list()
for (pn in names(panels)) {
  gs <- panels[[pn]]; gs <- gs[toupper(gs) %in% up]
  for (g in gs) {
    gi <- match(toupper(g), up)
    v <- as.numeric(dat[gi, myel])
    det_v <- if (!is.null(raw)) as.numeric(raw[gi, myel]) > 0 else v > 0
    for (cd in levels(sc$condition)) {
      idx <- which(sc$condition[myel] == cd)
      p6_rows[[length(p6_rows)+1]] <- data.frame(
        panel = pn, gene = g, condition = cd,
        mean_log_expr = round(mean(v[idx]), 4),
        pct_expressing = round(100 * mean(det_v[idx]), 2))
    }
  }
}
p6 <- do.call(rbind, p6_rows)
write.csv(p6, file.path(OUT, "condition_validation_panels.csv"), row.names = FALSE)
cat("\n===== (P6) heal/erythrocyte panel in myeloid by condition =====\n")
print(xtabs(mean_log_expr ~ gene + condition, data = p6[p6$panel == "heal_and_erythrocyte", ]))
cat("\n===== (P6) ischemia/hypoxia panel in myeloid by condition =====\n")
print(xtabs(mean_log_expr ~ gene + condition, data = p6[p6$panel == "ischemia_hypoxia", ]))

# (b) 各 condition 的细胞类型比例
prop <- as.data.frame(table(celltype = sc$celltype, condition = sc$condition))
prop$frac <- ave(prop$Freq, prop$condition, FUN = function(x) x / sum(x))
prop$frac <- round(prop$frac, 4)
write.csv(prop, file.path(OUT, "celltype_proportion_by_condition.csv"), row.names = FALSE)
cat("\n===== (P6) cell-type proportion by condition =====\n")
print(xtabs(frac ~ celltype + condition, data = prop))

cat("\n[DONE] all extra reviewer checks saved to", OUT, "\n")
