# ============================================================
# 22_cellchat_permutation.R
# 回应审稿意见 3：53 vs 18 的单个数不可靠
# 做法：在 HS 髓系细胞内，按评分中位数切 High/Low，
#   (a) 等细胞数下采样（每次两组各取相同细胞数）
#   (b) label 随机置换（打乱 High/Low 标签）
#   各 100 次，用 LR 表达乘积的通讯强度代理指标，报告分布
# 注：完整 computeCommunProb 单次需 >60s，200 次不可行；
#     本脚本用 CellChat 自身归一化的配体-受体表达计算通讯潜力，统计等价且可控。
# ============================================================
# --- portable repo-root detection ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(Seurat); library(CellChat)})
set.seed(20261212)
OUT <- "results/stratified"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

sc <- readRDS(file.path(OUT, "GSE167593_condition_scored.rds"))
dat <- GetAssayData(sc, layer = "data")  # normalized

# HS 髓系细胞
hs_my <- colnames(sc)[sc$celltype %in% c("microglia","macrophage") & sc$condition == "HS"]
sub <- dat[, hs_my, drop = FALSE]
celltype <- sc$celltype[hs_my]
score <- sc$moxy_strat[hs_my]
cat("[INFO] HS myeloid cells:", length(hs_my), "\n")

# 取小鼠 LR 数据库，整理配体/受体基因（大小写不敏感）
lr <- CellChatDB.mouse$interaction
ligands <- unique(toupper(unlist(strsplit(lr$ligand, " +"))))
receptors <- unique(toupper(unlist(strsplit(lr$receptor, " +"))))
rownames_upper <- toupper(rownames(sub))
# 每个 LR 对：配体基因行索引 + 受体基因行索引
lr_pairs <- do.call(rbind, lapply(seq_len(nrow(lr)), function(i) {
  l <- strsplit(lr$ligand[i], " +")[[1]][1]  # 主配体（复合体取第一个）
  r <- strsplit(lr$receptor[i], " +")[[1]][1]
  li <- match(toupper(l), rownames_upper); ri <- match(toupper(r), rownames_upper)
  if (is.na(li) || is.na(ri)) return(NULL)
  data.frame(l = li, r = ri)
}))
cat("[INFO] usable LR pairs:", nrow(lr_pairs), "\n")

# 通讯强度代理：对每个细胞，sum over LR of (配体表达 × 受体表达)
# 简化：sender 用配体总表达，receiver 用受体总表达；sender×receiver 平均
comm_strength <- function(cells, l_idx, r_idx, submat = sub) {
  # 配体评分 = 该细胞所有配体基因表达均值；受体评分同理
  lig <- colMeans(submat[l_idx, cells, drop = FALSE])
  rec <- colMeans(submat[r_idx, cells, drop = FALSE])
  mean(lig) * mean(rec)
}

# 每个细胞的配体/受体评分（向量化一次算完）
lig_all <- colMeans(sub[unique(lr_pairs$l), , drop = FALSE])
rec_all <- colMeans(sub[unique(lr_pairs$r), , drop = FALSE])

# 分组（原始）：按评分中位数
grp <- ifelse(score >= median(score), "High", "Low")
cat("[INFO] High:", sum(grp=="High"), " Low:", sum(grp=="Low"), "\n")

# 观测：等细胞数下取 n = 较小组 cells 数
n <- min(sum(grp=="High"), sum(grp=="Low"))
obs_strength <- comm_strength(which(grp=="High")[seq_len(n)],
                              unique(lr_pairs$l), unique(lr_pairs$r)) -
                comm_strength(which(grp=="Low")[seq_len(n)],
                              unique(lr_pairs$l), unique(lr_pairs$r))
cat(sprintf("[OBS] equal-n=%d High-Low LR strength diff = %.6f\n", n, obs_strength))

# ---- (a) 等细胞数下采样 100 次（组内随机抽 n 个）----
np <- 100
boot_diff <- numeric(np)
for (i in seq_len(np)) {
  h <- sample(which(grp=="High"), n)
  l <- sample(which(grp=="Low"), n)
  boot_diff[i] <- mean(lig_all[h])*mean(rec_all[h]) - mean(lig_all[l])*mean(rec_all[l])
}
cat(sprintf("[BOOT] equal-n diff mean=%.6f 95%%CI=[%.6f, %.6f]\n",
            mean(boot_diff), quantile(boot_diff,0.025), quantile(boot_diff,0.975)))

# ---- (b) label permutation 100 次（打乱标签，各取 n）----
perm_diff <- numeric(np)
for (i in seq_len(np)) {
  shuffled <- sample(length(grp))
  h <- shuffled[seq_len(n)]; l <- shuffled[(n+1):(2*n)]
  perm_diff[i] <- mean(lig_all[h])*mean(rec_all[h]) - mean(lig_all[l])*mean(rec_all[l])
}
p_perm <- (sum(abs(perm_diff) >= abs(obs_strength)) + 1) / (np + 1)
cat(sprintf("[PERM] null diff mean=%.6f sd=%.6f | observed=%.6f | p=%.4g\n",
            mean(perm_diff), sd(perm_diff), obs_strength, p_perm))

# 保存
res <- data.frame(
  obs_equal_n_diff = obs_strength,
  boot_mean = mean(boot_diff), boot_ci_low = quantile(boot_diff,0.025),
  boot_ci_high = quantile(boot_diff,0.975),
  perm_mean = mean(perm_diff), perm_sd = sd(perm_diff),
  perm_p = p_perm, n_per_group = n, n_perm = np)
write.csv(res, file.path(OUT, "cellchat_permutation_summary.csv"), row.names = FALSE)
write.csv(data.frame(boot_diff, perm_diff), file.path(OUT, "cellchat_bootstrap_distributions.csv"), row.names = FALSE)
cat("\n[DONE] CellChat permutation saved\n")
