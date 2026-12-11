# ============================================================
# 04_immune_infiltration.R -- 免疫微环境 / 极化 / 氧化应激签名分析
# 说明：不依赖 CIBERSORTx 网页工具，使用 GSVA::ssgsea 计算
#       M1/M2、小胶质细胞、巨噬细胞、氧化应激、膜裂解签名评分。
#       人源数据可另用已安装的 CIBERSORT + LM22 做补充（见注释）。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(ggplot2)})

DATASETS <- c("GSE288102", "GSE266602", "GSE149317", "GSE290311", "GSE228222")

run_one <- function(gse_id) {
  objf <- file.path(DATA_PROC, gse_id, "expr_log.rds")
  scf <- file.path(DATA_PROC, gse_id, "score", paste0(gse_id, "_moxy_score.csv"))
  if (!file.exists(objf) || !file.exists(scf)) { message("[SKIP] ", gse_id); return(NULL) }
  expr <- readRDS(objf)$expr
  sc <- read.csv(scf, row.names = NULL)
  sc <- sc[match(colnames(expr), sc$sample), ]
  scores <- sapply(SIGNATURE_PANELS, function(gs) {
    tryCatch(run_ssgsea(expr, gs), error = function(e) rep(NA_real_, ncol(expr)))
  })
  infil <- data.frame(sample = colnames(expr), scores, check.names = FALSE,
                      group = sc$group, score_grp = sc$score_grp, stringsAsFactors = FALSE)
  infil$moxy_score <- sc$moxy_score
  cols <- setdiff(names(SIGNATURE_PANELS), NULL)
  cmp <- do.call(rbind, lapply(cols, function(c) data.frame(
    gse = gse_id, signature = c,
    mean_high = mean(infil[[c]][infil$score_grp == "High"], na.rm = TRUE),
    mean_low = mean(infil[[c]][infil$score_grp == "Low"], na.rm = TRUE),
    wilcox_p = wilcox_p(infil[[c]][infil$score_grp == "High"],
                        infil[[c]][infil$score_grp == "Low"]),
    cor_moxy = safe_cor(infil[[c]], infil$moxy_score))))
  out_dir <- file.path(DATA_PROC, gse_id, "infiltration"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(infil, file.path(out_dir, paste0(gse_id, "_infiltration.csv")), row.names = FALSE)
  write.csv(cmp, file.path(out_dir, paste0(gse_id, "_high_low_comparison.csv")), row.names = FALSE)

  p <- ggplot(cmp, aes(x = signature, y = -log10(pmax(wilcox_p, 1e-10)))) +
    geom_col(fill = "#4C78A8") + coord_flip() + theme_bw(base_size = 11) +
    labs(title = paste0(gse_id, " : 高/低评分组签名差异"), x = NULL, y = "-log10 P")
  ggsave(file.path(FIGURES, paste0(gse_id, "_infiltration_bar.png")), p, width = 6, height = 4, dpi = 150)
  message("[OK] ", gse_id, " 免疫签名分析完成")
  invisible(cmp)
}

res <- lapply(DATASETS, run_one)
names(res) <- DATASETS
res <- Filter(Negate(is.null), res)
if (length(res) > 0) write.csv(do.call(rbind, res), file.path(RESULTS, "immune_signature_summary.csv"), row.names = FALSE)

# 人源数据可选 CIBERSORT（需 LM22 矩阵）：
#   library(CIBERSORT); data(LM22)  # 若可用
#   cib <- CIBERSORT(LM22, expr_human, perm = 1000, QN = FALSE)
# 鼠源数据建议使用同物种 signature（如 xCell mouse 或自定 panel），避免跨物种错配。
