# ============================================================
# 02_bulk_diff.R -- Bulk 差异表达分析（ICH/TBI vs 对照）
# 输入：01 下载的 GEO 对象
# 输出：data/processed/{GSE}/expr_log.rds（标准化表达，供后续所有模块复用）
#       data/processed/{GSE}/DEG/*.csv + results/figures/*_volcano.png
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(limma); library(ggplot2)})

# 每个数据集可手工覆盖分组；NA 表示用 infer_group() 自动推断
BULK_RUN <- data.frame(
  gse = c("GSE288102", "GSE266602", "GSE149317", "GSE290311", "GSE228222"),
  group_col = NA_character_,
  stringsAsFactors = FALSE
)

run_one <- function(gse_id, group_col = NA) {
  rawf <- file.path(DATA_PROC, gse_id, "expr_raw.rds")
  gse <- load_gse(gse_id, "bulk")
  if (!file.exists(rawf) && is.null(gse)) { message("[SKIP] ", gse_id, " 未下载"); return(NULL) }
  if (file.exists(rawf)) {
    obj <- readRDS(rawf)
    expr <- obj$expr; meta <- obj$meta
  } else {
    meta <- gse_meta(gse)
    expr <- gse_expr(gse)[, rownames(meta), drop = FALSE]
    expr <- map_symbols(expr, gse_id, gse)
  }
  grp <- if (!is.na(group_col) && group_col %in% colnames(meta)) meta[[group_col]] else infer_group(meta)
  grp <- as.character(grp)
  keep <- grp %in% c("Control", "Injury")
  if (sum(grp == "Control", na.rm = TRUE) < 2 || sum(grp == "Injury", na.rm = TRUE) < 2) {
    message("[SKIP] ", gse_id, " 分组不可用（Control=",
            sum(grp == "Control", na.rm = TRUE), ", Injury=",
            sum(grp == "Injury", na.rm = TRUE), "）")
    return(NULL)
  }
  meta <- meta[keep, , drop = FALSE]
  meta$group <- grp[keep]
  expr <- normalize_expr(expr[, rownames(meta), drop = FALSE])
  grp2 <- factor(meta$group, levels = c("Control", "Injury"))

  out_dir <- file.path(DATA_PROC, gse_id); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(expr = expr, group = grp2, meta = meta), file.path(out_dir, "expr_log.rds"))
  write.csv(data.frame(sample = colnames(expr), group = grp2),
            file.path(out_dir, "sample_info.csv"), row.names = FALSE)

  design <- model.matrix(~ grp2)
  fit <- eBayes(lmFit(expr, design, trend = TRUE), robust = TRUE)
  coef <- setdiff(colnames(fit$coefficients), "(Intercept)")[1]
  deg <- data.frame(
    gene = rownames(fit$coefficients), logFC = fit$coefficients[, coef],
    AveExpr = fit$Amean, t = fit$t[, coef],
    P.Value = fit$p.value[, coef],
    adj.P.Val = p.adjust(fit$p.value[, coef], method = "BH"),
    stringsAsFactors = FALSE
  )
  deg$sig <- ifelse(deg$adj.P.Val < DEG_CUTOFF_P & abs(deg$logFC) > DEG_CUTOFF_FC, "UP",
                    ifelse(deg$adj.P.Val < DEG_CUTOFF_P &
                             abs(deg$logFC) <= DEG_CUTOFF_FC, "DOWN_SIG", "NS"))
  deg_dir <- file.path(out_dir, "DEG"); dir.create(deg_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(deg, file.path(deg_dir, paste0(gse_id, "_DEG_full.csv")), row.names = FALSE)
  write.csv(deg[deg$sig != "NS", ], file.path(deg_dir, paste0(gse_id, "_DEG_sig.csv")), row.names = FALSE)

  p <- ggplot(deg, aes(x = logFC, y = -log10(P.Value + 1e-300), colour = sig)) +
    geom_point(size = 1.2, alpha = .7) +
    scale_colour_manual(values = c(UP = "#D62728", DOWN_SIG = "#2CA02C", NS = "grey75")) +
    geom_vline(xintercept = c(-DEG_CUTOFF_FC, DEG_CUTOFF_FC), lty = 2, colour = "grey40") +
    theme_bw(base_size = 11) + labs(title = paste0(gse_id, " : Injury vs Control"),
                                    x = "log2FC", y = "-log10 P")
  ggsave(file.path(FIGURES, paste0(gse_id, "_volcano.png")), p, width = 6, height = 4.5, dpi = 150)
  message("[OK] ", gse_id, "：", nrow(deg), " 基因，差异 ",
          sum(deg$sig != "NS"), " 个（对照 ", sum(grp2 == "Control"),
          " / 损伤 ", sum(grp2 == "Injury"), "）")
  invisible(deg)
}

res <- lapply(seq_len(nrow(BULK_RUN)), function(i)
  run_one(BULK_RUN$gse[i], BULK_RUN$group_col[i]))
names(res) <- BULK_RUN$gse

# ---- 跨数据集 DEG 交集（至少 2 个数据集中出现）----
sig_sets <- lapply(res, function(d) if (is.null(d)) character(0) else d$gene[d$sig != "NS"])
sig_sets <- Filter(length, sig_sets)
if (length(sig_sets) >= 2) {
  cnt <- table(unlist(sig_sets))
  common <- names(cnt[cnt >= 2])
  write.csv(data.frame(gene = common, n_cohorts = as.integer(cnt[common])),
            file.path(RESULTS, "common_DEGs.csv"), row.names = FALSE)
  message("[OK] 跨-data集重复 DEG：", length(common), " 个")
}
