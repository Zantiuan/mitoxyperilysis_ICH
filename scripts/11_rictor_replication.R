# ============================================================
# 11_rictor_replication.R -- RICTOR eQTL → ICH 跨队列 replication 敏感性分析
#
# 主发现：欧洲 ICH (ebi-a-GCST90018870) 中 RICTOR IVW beta=-0.505, p=0.0148
# 本脚本用独立 ICH 队列 replication，并用缺血性卒中作阴性对照（检验结局特异性）。
#
# 队列：
#   1. 欧洲 ICH        ebi-a-GCST90018870   （主发现，作为参照）
#   2. 东亚 ICH        ebi-a-GCST90018650   （不同人群）
#   3. FinnGen ICH     finn-b-I9_ICH        （独立 cohort）
#   4. FinnGen ICH 宽松 finn-b-I9_ICH_EXNONE （敏感性：对照定义）
#   5. 缺血性卒中       ebi-a-GCST90018864   （阴性对照，预期无效应）
#
# 暴露统一为 RICTOR eQTL：eqtl-a-ENSG00000164327
# 前提是 ~/.Renviron 已配置 OPENGWAS_JWT（本项目已配置）。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
source("scripts/ich_outcome_ids.R")

if (!nzchar(ieugwasr::get_opengwas_jwt())) {
  message("[SKIP] 未检测到 OPENGWAS_JWT，请在 ~/.Renviron 配置后重启 R 会话。")
  quit(status = 0)
}
suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr)})

EQTL <- "eqtl-a-ENSG00000164327"   # RICTOR
PANELS <- do.call(rbind, list(
  data.frame(id = "ebi-a-GCST90018870", label = "European ICH (discovery)", role = "discovery"),
  data.frame(id = "ebi-a-GCST90018650", label = "East Asian ICH", role = "replication"),
  data.frame(id = "finn-b-I9_ICH", label = "FinnGen ICH", role = "replication"),
  data.frame(id = "finn-b-I9_ICH_EXNONE", label = "FinnGen ICH (EXNONE)", role = "sensitivity"),
  data.frame(id = "ebi-a-GCST90018864", label = "Ischemic stroke", role = "negative_control")
))
rownames(PANELS) <- NULL

cat("=== 提取 RICTOR eQTL 工具变量 (p<5e-6) ===\n")
expo <- extract_instruments(outcomes = EQTL, p1 = 5e-6, clump = TRUE, r2 = 0.001, kb = 10000)
cat("工具变量数:", nrow(expo), " SNPs:", paste(expo$SNP, collapse = ", "), "\n")

all_res <- list()
hetero_res <- list()
pleio_res <- list()

for (i in seq_len(nrow(PANELS))) {
  oid <- PANELS$id[i]; lab <- PANELS$label[i]; role <- PANELS$role[i]
  cat("\n--- ", lab, " (", oid, ") ---\n", sep = "")
  out <- tryCatch(extract_outcome_data(snps = expo$SNP, outcomes = oid),
                  error = function(e) { cat("[WARN] 提取失败: ", conditionMessage(e), "\n"); NULL })
  if (is.null(out) || nrow(out) == 0) { cat("[SKIP] 无匹配 SNP\n"); next }
  dat <- harmonise_data(expo, out)
  dat <- dat[!is.na(dat$beta.outcome) & !is.na(dat$beta.exposure), ]
  n_snp <- nrow(dat)
  cat("协调后 SNP 数:", n_snp, "\n")
  if (n_snp < 2) { cat("[SKIP] SNP < 2，无法做 MR\n"); next }

  methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
  if (n_snp >= 3) methods <- c(methods, "mr_simple_mode")
  mr <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(mr)) { cat("[WARN] MR 计算失败\n"); next }
  mr$dataset <- lab; mr$outcome_id <- oid; mr$role <- role; mr$n_snp_used <- n_snp

  het <- if (n_snp >= 2) tryCatch(mr_heterogeneity(dat, method_list = c("mr_ivw", "mr_egger_regression")), error = function(e) NULL) else NULL
  ple <- if (n_snp >= 3) tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL) else NULL
  if (!is.null(het)) { het$dataset <- lab; het$outcome_id <- oid }
  if (!is.null(ple)) { ple$dataset <- lab; ple$outcome_id <- oid }

  all_res[[lab]] <- mr
  if (!is.null(het)) hetero_res[[lab]] <- het
  if (!is.null(ple)) pleio_res[[lab]] <- ple

  ivw <- mr[mr$method == "Inverse variance weighted", ]
  if (nrow(ivw)) {
    cat(sprintf("  IVW: beta=%.4f (SE=%.4f), p=%.4g, OR=%.3f\n",
                ivw$b[1], ivw$se[1], ivw$pval[1], exp(ivw$b[1])))
  }
  if (!is.null(ple)) cat(sprintf("  MR-Egger intercept p=%.4g\n", ple$pval[1]))
}

# ---- 落盘 ----
if (length(all_res)) {
  mr_all <- do.call(rbind, all_res)
  write.csv(mr_all, file.path(RESULTS, "RICTOR_replication_MR_all.csv"), row.names = FALSE)
  # IVW 主表
  ivw_tab <- mr_all[mr_all$method == "Inverse variance weighted",
                    c("dataset", "outcome_id", "role", "n_snp_used", "b", "se", "pval", "nsnp")]
  ivw_tab$OR <- exp(ivw_tab$b)
  ivw_tab$CI_lo <- exp(ivw_tab$b - 1.96 * ivw_tab$se)
  ivw_tab$CI_hi <- exp(ivw_tab$b + 1.96 * ivw_tab$se)
  write.csv(ivw_tab, file.path(RESULTS, "RICTOR_replication_IVW_summary.csv"), row.names = FALSE)
  cat("\n=== IVW 汇总 ===\n"); print(ivw_tab, row.names = FALSE)
}
if (length(hetero_res)) write.csv(do.call(rbind, hetero_res), file.path(RESULTS, "RICTOR_replication_heterogeneity.csv"), row.names = FALSE)
if (length(pleio_res)) write.csv(do.call(rbind, pleio_res), file.path(RESULTS, "RICTOR_replication_pleiotropy.csv"), row.names = FALSE)

# ---- 跨队列方向/显著性判定 ----
if (length(all_res)) {
  ivw_tab <- read.csv(file.path(RESULTS, "RICTOR_replication_IVW_summary.csv"), stringsAsFactors = FALSE)
  disc <- ivw_tab[ivw_tab$role == "discovery", ]
  repl <- ivw_tab[ivw_tab$role == "replication", ]
  negc <- ivw_tab[ivw_tab$role == "negative_control", ]
  cat("\n=== Replication 判定 ===\n")
  if (nrow(disc) && nrow(repl)) {
    same_dir <- all(sign(repl$b) == sign(disc$b[1]))
    sig_repl <- sum(repl$pval < 0.05)
    cat("方向与发现队列一致:", same_dir, "\n")
    cat("replication 队列显著数:", sig_repl, "/", nrow(repl), "\n")
  }
  if (nrow(negc)) {
    cat("阴性对照(缺血卒中) p =", signif(negc$pval[1], 3),
        ifelse(negc$pval[1] >= 0.05, "(不显著，支持 ICH 特异性)", "(显著，提示可能存在泛卒中效应)"), "\n")
  }
}
cat("\n[DONE] RICTOR replication 分析完成\n")
