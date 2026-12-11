# ============================================================
# 08_multi_cohort_validation.R -- 跨队列/跨物种重复验证
# 以公开数据重复代替湿实验重复：评分分布、损伤 vs 对照、关键基因方向一致性
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(ggplot2)})

DATASETS <- c("GSE288102", "GSE266602", "GSE149317", "GSE290311", "GSE228222")

sc_list <- list()
for (g in DATASETS) {
  f <- file.path(DATA_PROC, g, "score", paste0(g, "_moxy_score.csv"))
  if (file.exists(f)) { x <- read.csv(f); x$cohort <- g; sc_list[[g]] <- x }
}
if (!length(sc_list)) stop("未找到评分结果，请先运行 03_moxy_score.R")
sc_all <- do.call(rbind, sc_list)

p1 <- ggplot(sc_all, aes(x = cohort, y = moxy_score, fill = cohort)) +
  geom_violin(alpha = .6, scale = "width") + geom_boxplot(width = .15, alpha = .8) +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Mitoxyperilysis 评分跨队列分布", x = NULL, y = "ssGSEA score")
ggsave(file.path(FIGURES, "score_all_cohorts_violin.png"), p1, width = 8, height = 4.5, dpi = 150)

p2 <- ggplot(sc_all[sc_all$group %in% c("Control", "Injury"), ],
             aes(x = group, y = moxy_score, fill = group)) +
  geom_boxplot(alpha = .7) + facet_wrap(~cohort, scales = "free_y") +
  theme_bw(base_size = 10) + labs(title = "损伤 vs 对照：评分跨队列比较", x = NULL)
ggsave(file.path(FIGURES, "score_all_cohorts_group.png"), p2, width = 9, height = 6, dpi = 150)

# ---- 关键基因方向一致性 ----
key_files <- list.files(DATA_PROC, pattern = "key_genes\\.csv$", recursive = TRUE, full.names = TRUE)
key_genes <- if (length(key_files)) unique(read.csv(key_files[1])$gene) else MOXY_GENES
cons <- list()
for (g in DATASETS) {
  objf <- file.path(DATA_PROC, g, "expr_log.rds")
  if (!file.exists(objf)) next
  expr <- readRDS(objf)$expr
  sc <- sc_list[[g]]
  if (is.null(sc)) next
  for (kg in intersect(key_genes, rownames(expr))) {
    cons[[length(cons) + 1]] <- data.frame(
      cohort = g, gene = kg,
      cor_with_score = safe_cor(expr[kg, ], sc$moxy_score[match(colnames(expr), sc$sample)]),
      stringsAsFactors = FALSE)
  }
}
if (length(cons)) {
  cons <- do.call(rbind, cons)
  write.csv(cons, file.path(RESULTS, "key_gene_cross_cohort_consistency.csv"), row.names = FALSE)
  # 一致方向：在 >=2 个队列中同号
  summ <- lapply(split(cons, cons$gene), function(d) {
    d <- d[!is.na(d$cor_with_score), ]
    if (nrow(d) < 2) return(NULL)
    data.frame(gene = d$gene[1], n_cohorts = nrow(d),
               n_positive = sum(d$cor_with_score > 0),
               n_negative = sum(d$cor_with_score < 0),
               concordant = max(sum(d$cor_with_score > 0), sum(d$cor_with_score < 0)) == nrow(d))
  })
  summ <- Filter(Negate(is.null), summ)
  if (length(summ)) write.csv(do.call(rbind, summ), file.path(RESULTS, "key_gene_concordance_summary.csv"), row.names = FALSE)
}
message("[OK] 跨队列验证图表已输出至 ", FIGURES)
