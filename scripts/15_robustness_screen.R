# ============================================================
# 15_robustness_screen.R -- 14 基因稳健性批量筛选（增量落盘版）
#
# 改进：每完成一个基因立即追加落盘，避免长任务中断丢失全部结果。
# 阈值精简为 2 个关键水平：p<5e-6（3 SNP，原始）与 p<5e-4（9 SNP，效能强化），
#   二者对比即可判断赢家诅咒/效应稳定性（中间 5e-5 信息量有限，略去）。
# 队列：欧洲发现 + 东亚 + FinnGen + FinnGen EXNONE + 缺血卒中阴性对照
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
source("scripts/ich_outcome_ids.R")

if (!nzchar(ieugwasr::get_opengwas_jwt())) { message("[SKIP] 无 OPENGWAS_JWT"); quit(status = 0) }
suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr); library(org.Hs.eg.db)})

GENES <- c("BAK1", "BAX", "BID", "MYD88", "TLR2", "TLR4", "TNFRSF1A", "TNFRSF1B",
           "ANXA1", "XAF1", "GLIPR2", "RIN2", "KLHL6", "STK10")
THRESHOLDS <- c(5e-6, 5e-4)
PANELS <- do.call(rbind, list(
  data.frame(id = "ebi-a-GCST90018870", label = "European ICH (discovery)", role = "discovery"),
  data.frame(id = "ebi-a-GCST90018650", label = "East Asian ICH", role = "replication"),
  data.frame(id = "finn-b-I9_ICH", label = "FinnGen ICH", role = "replication"),
  data.frame(id = "finn-b-I9_ICH_EXNONE", label = "FinnGen ICH (EXNONE)", role = "sensitivity"),
  data.frame(id = "ebi-a-GCST90018864", label = "Ischemic stroke", role = "negative_control")
))
rownames(PANELS) <- NULL

OUT_ALL <- file.path(RESULTS, "screen_all_genes_MR_all.csv")
PROGRESS <- file.path(RESULTS, "screen_progress.txt")

ens <- suppressWarnings(AnnotationDbi::select(org.Hs.eg.db, keys = GENES,
        columns = "ENSEMBL", keytype = "SYMBOL")$ENSEMBL)
names(ens) <- GENES

# 断点续跑：读取已完成的基因
done <- if (file.exists(PROGRESS)) readLines(PROGRESS) else character(0)
cat("已完成基因（断点续跑）:", paste(done, collapse = ","), "\n")

all_rows <- list()
if (file.exists(OUT_ALL)) {
  old <- read.csv(OUT_ALL, stringsAsFactors = FALSE)
  all_rows[[1]] <- old
  cat("已加载历史结果:", nrow(old), " 行\n")
}

for (g in GENES) {
  if (g %in% done) { cat("[SKIP] ", g, " 已完成\n", sep = ""); next }
  eid <- ens[[g]]
  if (is.na(eid) || is.null(eid)) { cat("[SKIP] ", g, " 无 Ensembl ID\n", sep = ""); write(g, PROGRESS, append = TRUE); next }
  eqtl <- paste0("eqtl-a-", eid)
  cat("\n===== ", g, " (", eqtl, ") =====\n", sep = "")
  g_rows <- list()

  for (p in THRESHOLDS) {
    # 带指数退避重试，避免 API 限流导致的假"无 eQTL"
    ivs <- NULL
    for (attempt in 1:4) {
      ivs <- tryCatch(extract_instruments(outcomes = eqtl, p1 = p, clump = TRUE, r2 = 0.001, kb = 10000),
                      error = function(e) NULL)
      if (!is.null(ivs) && nrow(ivs) >= 2) break
      Sys.sleep(3 * attempt)
    }
    if (is.null(ivs) || nrow(ivs) < 2) {
      cat("[WARN] ", g, " 阈值 ", p, " 工具变量获取失败（重试后）\n", sep = "")
      next
    }
    fstat <- (ivs$beta.exposure / ivs$se.exposure)^2

    for (i in seq_len(nrow(PANELS))) {
      oid <- PANELS$id[i]; lab <- PANELS$label[i]; role <- PANELS$role[i]
      out <- NULL
      for (attempt in 1:3) {
        out <- tryCatch(extract_outcome_data(snps = ivs$SNP, outcomes = oid), error = function(e) NULL)
        if (!is.null(out) && nrow(out) > 0) break
        Sys.sleep(2 * attempt)
      }
      if (is.null(out) || nrow(out) == 0) next
      dat <- harmonise_data(ivs, out)
      dat <- dat[!is.na(dat$beta.outcome) & !is.na(dat$beta.exposure), ]
      n_used <- nrow(dat)
      if (n_used < 2) next
      methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
      if (n_used >= 3) methods <- c(methods, "mr_simple_mode")
      mr <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
      if (is.null(mr)) next
      het <- tryCatch(mr_heterogeneity(dat, method_list = c("mr_ivw", "mr_egger_regression")), error = function(e) NULL)
      ple <- if (n_used >= 3) tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL) else NULL
      het_ivw <- if (!is.null(het)) het[het$method == "Inverse variance weighted", ] else NULL

      for (m in seq_len(nrow(mr))) {
        g_rows[[length(g_rows) + 1]] <- data.frame(
          gene = g, eqtl_id = eqtl, threshold = p, n_iv = nrow(ivs),
          iv_F_median = median(fstat), iv_weak = sum(fstat < 10),
          dataset = lab, outcome_id = oid, role = role, n_snp_used = n_used,
          method = mr$method[m], b = mr$b[m], se = mr$se[m], pval = mr$pval[m],
          Q_pval = if (!is.null(het_ivw) && nrow(het_ivw)) het_ivw$Q_pval[1] else NA_real_,
          egger_intercept_p = if (!is.null(ple)) ple$pval[1] else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(g_rows)) all_rows[[length(all_rows) + 1]] <- do.call(rbind, g_rows)
  # 增量落盘
  cur <- do.call(rbind, all_rows)
  write.csv(cur, OUT_ALL, row.names = FALSE)
  write(g, PROGRESS, append = TRUE)
  cat("[OK] ", g, " 已保存，累计 ", nrow(cur), " 行\n", sep = "")
}

cat("\n[DONE] 全部完成\n")
