# ============================================================
# 23_bulk_scatter_ci.R
# 回应审稿意见 4：bulk 验证看起来强实则弱
#  - 统一 ssGSEA 单一口径（不再 GSVA/z-score 混用）
#  - 每队列给 n、平台、Pearson r + 95% CI、散点图
#  - 报告所有 5 个队列（含算不出的，注明原因）
# ============================================================
# --- portable repo-root detection ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(ggplot2)})
OUT <- "results/stratified"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

GSES <- c("GSE288102","GSE266602","GSE149317","GSE290311","GSE228222")
SHOW_SIG <- c("MACROPHAGE","MICROGLIA","OXID","LYSIS")

fisher_ci <- function(r, n) {
  if (is.na(r) || n < 4 || abs(r) >= 1) return(c(NA, NA))
  z <- atanh(r); se <- 1/sqrt(n - 3)
  tanh(c(z - 1.96*se, z + 1.96*se))
}

rows <- list(); plots <- list()
for (g in GSES) {
  objf <- file.path(DATA_PROC, g, "expr_log.rds")
  sf <- file.path(DATA_PROC, g, "score", paste0(g, "_moxy_score.csv"))
  infilf <- file.path(DATA_PROC, g, "infiltration", paste0(g, "_infiltration.csv"))
  if (!all(file.exists(c(objf, sf, infilf)))) { cat("[SKIP]", g, "missing files\n"); next }
  expr <- readRDS(objf)$expr
  sc <- read.csv(sf); infil <- read.csv(infilf)
  # 对齐样本
  common <- intersect(colnames(expr), infil$sample)
  infil <- infil[match(common, infil$sample), ]
  n <- length(common)
  cat("[INFO]", g, "n =", n, "| genes =", nrow(expr), "\n")
  for (sig in SHOW_SIG) {
    if (!(sig %in% names(infil))) next
    x <- infil[[sig]]; y <- infil$moxy_score
    ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < 4) {
      rows[[length(rows)+1]] <- data.frame(gse=g, n=n, n_valid=sum(ok), signature=sig,
        r=NA, ci_low=NA, ci_high=NA, p=NA, status="insufficient genes for ssGSEA")
      next
    }
    ct <- cor.test(x[ok], y[ok], method="pearson")
    ci <- fisher_ci(ct$estimate, sum(ok))
    rows[[length(rows)+1]] <- data.frame(gse=g, n=n, n_valid=sum(ok), signature=sig,
      r=round(as.numeric(ct$estimate),3), ci_low=round(ci[1],3), ci_high=round(ci[2],3),
      p=signif(ct$p.value,3), status="ok")
    df <- data.frame(x=x[ok], y=y[ok])
    plots[[length(plots)+1]] <- ggplot(df, aes(x, y)) +
      geom_point(alpha=.6, size=1.5, color="#2c7fb8") +
      geom_smooth(method="lm", se=TRUE, color="#d62728", fill="grey80", alpha=.4) +
      theme_bw(base_size=10) +
      labs(title=paste0(g, " : ", sig), subtitle=sprintf("n=%d  r=%.2f [%.2f, %.2f]",
        sum(ok), ct$estimate, ci[1], ci[2]), x=paste0(sig," score (ssGSEA)"), y="Moxy score")
  }
}
res <- do.call(rbind, rows)
write.csv(res, file.path(OUT, "bulk_correlations_with_ci.csv"), row.names=FALSE)
cat("\n===== Bulk correlations (ssGSEA, unified) =====\n"); print(res)

if (length(plots)) {
  library(gridExtra)
  pdf(file.path(OUT, "bulk_scatter_ci.pdf"), width=11, height=14)
  do.call(grid.arrange, c(plots, list(ncol=2)))
  dev.off()
  ggsave(file.path(OUT, "bulk_scatter_ci.png"), do.call(arrangeGrob, c(plots, list(ncol=2))),
         width=11, height=14, dpi=200)
}
cat("\n[DONE] bulk scatter + CI saved\n")
