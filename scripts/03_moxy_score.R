# ============================================================
# 03_moxy_score.R -- Bulk 样本 mitoxyperilysis 评分与相关分析
# 依赖 02 生成的 expr_log.rds；输出评分表、标志基因相关性、分组比较图
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(ggplot2)})

DATASETS <- c("GSE288102", "GSE266602", "GSE149317", "GSE290311", "GSE228222")

run_one <- function(gse_id) {
  f <- file.path(DATA_PROC, gse_id, "expr_log.rds")
  if (!file.exists(f)) { message("[SKIP] ", gse_id, ": 未找到 expr_log.rds"); return(NULL) }
  obj <- readRDS(f)
  expr <- obj$expr; grp <- obj$group
  score <- run_ssgsea(expr, MOXY_GENES)
  sc <- data.frame(sample = colnames(expr), moxy_score = as.numeric(score),
                   group = as.character(grp), stringsAsFactors = FALSE)
  sc$score_grp <- factor(ifelse(sc$moxy_score >= median(sc$moxy_score, na.rm = TRUE),
                                "High", "Low"), levels = c("High", "Low"))
  out_dir <- file.path(DATA_PROC, gse_id, "score"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(sc, file.path(out_dir, paste0(gse_id, "_moxy_score.csv")), row.names = FALSE)

  # 损伤组 vs 对照组评分差异
  gcmp <- data.frame(
    gse = gse_id,
    n_control = sum(grp == "Control"), n_injury = sum(grp == "Injury"),
    mean_control = mean(sc$moxy_score[grp == "Control"], na.rm = TRUE),
    mean_injury = mean(sc$moxy_score[grp == "Injury"], na.rm = TRUE),
    wilcox_p = wilcox_p(sc$moxy_score[grp == "Injury"], sc$moxy_score[grp == "Control"])
  )
  write.csv(gcmp, file.path(out_dir, paste0(gse_id, "_score_group_test.csv")), row.names = FALSE)

  # 评分与标志基因 panel 的相关性（修复原脚本 panel 命名 bug）
  cor_rows <- list()
  for (nm in names(SIGNATURE_PANELS)) {
    genes <- intersect(SIGNATURE_PANELS[[nm]], rownames(expr))
    for (g in genes) cor_rows[[length(cor_rows) + 1]] <- data.frame(
      gse = gse_id, panel = nm, gene = g,
      cor = safe_cor(expr[g, ], sc$moxy_score),
      p = safe_p(expr[g, ], sc$moxy_score))
  }
  for (g in intersect(MOXY_GENES, rownames(expr))) cor_rows[[length(cor_rows) + 1]] <- data.frame(
    gse = gse_id, panel = "core_gene", gene = g,
    cor = safe_cor(expr[g, ], sc$moxy_score), p = safe_p(expr[g, ], sc$moxy_score))
  cor_df <- do.call(rbind, cor_rows)
  write.csv(cor_df, file.path(out_dir, paste0(gse_id, "_marker_correlation.csv")), row.names = FALSE)

  # 箱线图
  p <- ggplot(sc, aes(x = group, y = moxy_score, fill = group)) +
    geom_boxplot(alpha = .7, outlier.size = .7) +
    geom_jitter(width = .12, size = 1, alpha = .6) +
    theme_bw(base_size = 11) + labs(title = paste0(gse_id, " moxy score"), x = NULL) +
    scale_fill_manual(values = c(Control = "#4C78A8", Injury = "#D62728"))
  ggsave(file.path(FIGURES, paste0(gse_id, "_moxy_score.png")), p, width = 5.5, height = 4, dpi = 150)
  message("[OK] ", gse_id, ": 评分范围 ", round(min(sc$moxy_score), 3), " ~ ",
          round(max(sc$moxy_score), 3), "；损伤 vs 对照 p=", signif(gcmp$wilcox_p, 3))
  invisible(sc)
}

all_sc <- lapply(DATASETS, run_one)
names(all_sc) <- DATASETS
all_sc <- Filter(Negate(is.null), all_sc)
if (length(all_sc) > 0) {
  sm <- do.call(rbind, lapply(names(all_sc), function(g) {
    x <- all_sc[[g]]; data.frame(gse = g, n = nrow(x), mean_score = mean(x$moxy_score))
  }))
  write.csv(sm, file.path(RESULTS, "score_summary_all_cohorts.csv"), row.names = FALSE)
}
