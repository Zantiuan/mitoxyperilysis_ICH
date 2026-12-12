# ============================================================
# 26_method_validation_synthetic.R
# 用合成数据验证 method_reusable.R 的负对照框架能否区分三种情形：
#   A. tautology —— 12 个基因全是典型髓系标志（任何髓系高表达基因集都能复现）
#       期望框架判定 "tautology_risk"
#   B. robust    —— 5 个非免疫核心基因真实髓系高表达（超出髓系高表达零分布）
#       期望框架判定 "robust_signal"
#   C. noise     —— 基因集无髓系偏好（评分无富集）
#       期望框架判定 "no_enrichment"
# ground truth 由构造给出（myeloid_log2FC），不依赖任何真实数据。
# ============================================================
source("00_scripts/00_config.R")
source("00_scripts/method_reusable.R")
set.seed(20261212)
OUT <- "results/method_validation"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

immune_genes <- c("TLR2", "TLR4", "TLR7", "TLR8", "MYD88", "TNFRSF1A", "TNFRSF1B")
core_genes   <- setdiff(MOXY_GENES, immune_genes)
MYEL <- c("microglia", "macrophage")

# ---- 公共细胞设计：髓系 200 + 非髓系 530，约 60% 为 HS ----
make_cells <- function() {
  ct <- c(rep("microglia", 120), rep("macrophage", 80),
          rep("astrocyte", 150), rep("neuron", 200),
          rep("OPC", 100), rep("endothelial", 80))
  cnd <- ifelse(runif(length(ct)) < 0.6, "HS", "Sham")
  list(celltype = ct, condition = cnd)
}

# ---- 基因设计：12 目标 + 600 弱髓系高背景 + 填充 ----
n_weak <- 600
weak_genes   <- paste0("WEAK_GENE_", seq_len(n_weak))
filler_genes <- paste0("GENE_", seq_len(8000 - length(MOXY_GENES) - n_weak))
gene_names <- c(MOXY_GENES, weak_genes, filler_genes)

cases <- list(
  A_tautology = list(
    gene_lfc = c(setNames(runif(12, 0.55, 1.1), MOXY_GENES),
                 setNames(runif(n_weak, 0.55, 1.1), weak_genes)),
    expect = "tautology_risk",
    note = "12 基因与背景弱髓系高基因同分布（均 U(0.55,1.1)）：典型标志基因集，任何髓系高表达集均可复现"),
  B_robust = list(
    gene_lfc = c(setNames(rep(1.5, 7), immune_genes),
                 setNames(rep(2.2, 5), core_genes),
                 setNames(runif(n_weak, 0.55, 1.1), weak_genes)),
    expect = "robust_signal",
    note = "5 核心基因髓系 log2FC=2.2，显著超出背景弱髓系高基因：真实通路信号"),
  C_noise = list(
    gene_lfc = c(setNames(rnorm(12, 0, 0.25), MOXY_GENES),
                 setNames(runif(n_weak, 0.55, 1.1), weak_genes)),
    expect = "no_enrichment",
    note = "12 基因无髓系偏好：评分不应显示富集")
)

rows <- list()
gt_rows <- list()
for (cn in names(cases)) {
  cat("\n==================== CASE", cn, "====================\n")
  cells <- make_cells()
  sim <- simulate_sc_expression(gene_names, cells$celltype, cells$condition,
                                myeloid_types = MYEL,
                                gene_lfc = cases[[cn]]$gene_lfc, seed = 20261212)
  gt_rows[[cn]] <- data.frame(case = cn, gene = names(cases[[cn]]$gene_lfc),
                              myeloid_log2FC = as.numeric(cases[[cn]]$gene_lfc))

  res <- moxy_negative_control(sim$expr, cells$celltype, cells$condition,
                                gene_set = MOXY_GENES, myeloid_types = MYEL,
                                ref_condition = "HS",
                                remove_genes = immune_genes,
                                count_layer = sim$counts,
                                n_perm = 1000, verbose = TRUE)
  interp <- moxy_interpret(res)

  saveRDS(res, file.path(OUT, paste0(cn, "_res.rds")))
  write.csv(res$detection, file.path(OUT, paste0(cn, "_detection.csv")),
            row.names = FALSE)

  r_rm <- res$removal
  rows[[cn]] <- data.frame(
    case = cn, expect = cases[[cn]]$expect, verdict = interp$verdict,
    passed = (interp$verdict == cases[[cn]]$expect),
    observed_diff = round(res$observed$diff, 4),
    p_random = round(res$random_gene_null$p_value, 4),
    random_null_mean = round(res$random_gene_null$mean, 4),
    random_null_sd = round(res$random_gene_null$sd, 4),
    p_myeloid_high = round(res$myeloid_high_null$p_value, 4),
    myeloid_null_mean = round(res$myeloid_high_null$mean, 4),
    myeloid_null_sd = round(res$myeloid_high_null$sd, 4),
    myeloid_pool_size = res$myeloid_high_null$pool_size,
    removal_diff = if (is.null(r_rm)) NA_real_ else round(r_rm$diff, 4),
    removal_wilcox_p = if (is.null(r_rm)) NA_real_ else signif(r_rm$wilcox_p, 3),
    detail = interp$detail, stringsAsFactors = FALSE)

  cat("\n-- CASE", cn, "结果 --\n")
  print(rows[[cn]][, c("expect", "verdict", "passed")])
  cat(sprintf("observed_diff=%.4f | p_random=%.4g | p_myeloid_high=%.4g | pool=%d\n",
              rows[[cn]]$observed_diff, rows[[cn]]$p_random,
              rows[[cn]]$p_myeloid_high, rows[[cn]]$myeloid_pool_size))
  cat(sprintf("removal_diff=%.4f | removal_wilcox_p=%.3g\n",
              rows[[cn]]$removal_diff, rows[[cn]]$removal_wilcox_p))
  cat("detail:", rows[[cn]]$detail, "\n")
}

verdict_df <- do.call(rbind, rows)
write.csv(verdict_df, file.path(OUT, "validation_verdicts.csv"), row.names = FALSE)
gt_df <- do.call(rbind, gt_rows)
write.csv(gt_df, file.path(OUT, "synthetic_ground_truth.csv"), row.names = FALSE)

cat("\n==================== 验证汇总 ====================\n")
print(verdict_df[, c("case", "expect", "verdict", "passed", "p_random", "p_myeloid_high",
                     "removal_wilcox_p")])
n_pass <- sum(verdict_df$passed)
cat(sprintf("\n[VALIDATION] %d/%d 个情形判定正确\n", n_pass, nrow(verdict_df)))
if (n_pass == nrow(verdict_df)) {
  cat("[VALIDATION] 框架通过合成数据验证：能区分 tautology / robust_signal / no_enrichment\n")
} else {
  cat("[VALIDATION] 存在判定错误，需要检查框架逻辑：\n")
  print(verdict_df[!verdict_df$passed, ])
}
cat("[DONE] 结果已保存至", OUT, "\n")
