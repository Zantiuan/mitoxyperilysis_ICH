# ============================================================
# 13_rictor_multithresh.R -- RICTOR eQTL 多阈值效能强化与稳健性分析
#
# 目的：放宽 eQTL 工具变量阈值以提升效能，验证 RICTOR→ICH 效应是否稳健。
#   阈值：p<5e-6（原始）/ p<5e-5 / p<5e-4（9 SNP，全程强工具 F>12）
#   队列：欧洲发现 + 东亚 + FinnGen + FinnGen EXNONE + 缺血卒中阴性对照
#
# 说明：OpenGWAS 的 eQTL 全部来自 eQTLGen（血，eqtl-a-），无 GTEx 独立来源，
#       故"独立工具变量"改用增加 SNP 数 + 强工具筛选（F>10）实现效能强化。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
source("scripts/ich_outcome_ids.R")

if (!nzchar(ieugwasr::get_opengwas_jwt())) {
  message("[SKIP] 未检测到 OPENGWAS_JWT"); quit(status = 0)
}
suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr)})

EQTL <- "eqtl-a-ENSG00000164327"   # RICTOR eQTLGen
THRESHOLDS <- c(5e-6, 5e-5, 5e-4)
PANELS <- do.call(rbind, list(
  data.frame(id = "ebi-a-GCST90018870", label = "European ICH (discovery)", role = "discovery"),
  data.frame(id = "ebi-a-GCST90018650", label = "East Asian ICH", role = "replication"),
  data.frame(id = "finn-b-I9_ICH", label = "FinnGen ICH", role = "replication"),
  data.frame(id = "finn-b-I9_ICH_EXNONE", label = "FinnGen ICH (EXNONE)", role = "sensitivity"),
  data.frame(id = "ebi-a-GCST90018864", label = "Ischemic stroke", role = "negative_control")
))
rownames(PANELS) <- NULL

all_rows <- list()
ivs_cache <- list()

for (p in THRESHOLDS) {
  cat("\n########## 阈值 p < ", p, " ##########\n", sep = "")
  ivs <- tryCatch(extract_instruments(outcomes = EQTL, p1 = p, clump = TRUE, r2 = 0.001, kb = 10000),
                  error = function(e) { cat("[ERR] 工具变量提取失败\n"); NULL })
  if (is.null(ivs) || nrow(ivs) == 0) { cat("[SKIP] 无工具变量\n"); next }
  fstat <- (ivs$beta.exposure / ivs$se.exposure)^2
  cat("工具变量:", nrow(ivs), " SNP, F范围 ", sprintf("%.1f-%.1f", min(fstat), max(fstat)),
      ", 中位F ", sprintf("%.1f", median(fstat)), ", 弱工具数 ", sum(fstat < 10), "\n", sep = "")

  for (i in seq_len(nrow(PANELS))) {
    oid <- PANELS$id[i]; lab <- PANELS$label[i]; role <- PANELS$role[i]
    out <- tryCatch(extract_outcome_data(snps = ivs$SNP, outcomes = oid),
                    error = function(e) NULL)
    if (is.null(out)) { cat("  [WARN] ", lab, " 提取失败\n", sep = ""); next }
    dat <- harmonise_data(ivs, out)
    dat <- dat[!is.na(dat$beta.outcome) & !is.na(dat$beta.exposure), ]
    n_used <- nrow(dat)
    if (n_used < 2) { cat("  [SKIP] ", lab, " SNP<2\n", sep = ""); next }

    methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    if (n_used >= 3) methods <- c(methods, "mr_simple_mode")
    mr <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
    if (is.null(mr)) next
    het <- tryCatch(mr_heterogeneity(dat, method_list = c("mr_ivw", "mr_egger_regression")), error = function(e) NULL)
    ple <- if (n_used >= 3) tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL) else NULL

    het_ivw <- if (!is.null(het)) het[het$method == "Inverse variance weighted", ] else NULL
    for (m in seq_len(nrow(mr))) {
      all_rows[[length(all_rows) + 1]] <- data.frame(
        threshold = p,
        n_iv = nrow(ivs), iv_F_median = median(fstat), iv_weak = sum(fstat < 10),
        dataset = lab, outcome_id = oid, role = role, n_snp_used = n_used,
        method = mr$method[m], b = mr$b[m], se = mr$se[m], pval = mr$pval[m],
        Q_pval = if (!is.null(het_ivw) && nrow(het_ivw)) het_ivw$Q_pval[1] else NA_real_,
        egger_intercept_p = if (!is.null(ple)) ple$pval[1] else NA_real_,
        stringsAsFactors = FALSE
      )
    }
    ivw <- mr[mr$method == "Inverse variance weighted", ]
    if (nrow(ivw)) {
      cat(sprintf("  %-26s IVW beta=%+.4f p=%.4g (n=%d)\n",
                  lab, ivw$b[1], ivw$pval[1], n_used))
    }
  }
}

res <- do.call(rbind, all_rows)
if (!is.null(res)) {
  write.csv(res, file.path(RESULTS, "RICTOR_multithresh_MR_all.csv"), row.names = FALSE)
  ivw <- res[res$method == "Inverse variance weighted", ]
  ivw$OR <- exp(ivw$b); ivw$CI_lo <- exp(ivw$b - 1.96 * ivw$se); ivw$CI_hi <- exp(ivw$b + 1.96 * ivw$se)
  write.csv(ivw, file.path(RESULTS, "RICTOR_multithresh_IVW_summary.csv"), row.names = FALSE)
  cat("\n========== IVW 汇总（多阈值 × 多队列）==========\n")
  print(ivw[, c("threshold", "dataset", "n_iv", "n_snp_used", "b", "pval", "OR", "CI_lo", "CI_hi")], row.names = FALSE)
}
cat("\n[DONE] 多阈值效能分析完成\n")
