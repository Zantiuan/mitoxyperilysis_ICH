# ============================================================
# 07_mr_validation.R -- 关键基因的孟德尔随机化因果验证（纯生信）
# 复用 OpenGWAS / TwoSampleMR；不依赖动物或临床数据。
#
# 结局 ID 已从 OpenGWAS 实测核实并内置在 ich_outcome_ids.R：
#   默认 ICH_PRIMARY = "ebi-a-GCST90018870"（欧洲 ICH，1935 例 / 471578 对照）
#   可用环境变量 ICH_OUTCOME_ID 覆盖为其他候选结局。
# 前提：~/.Renviron 中已配置 OPENGWAS_JWT（本项目已配置且验证通过）。
# 可选：EQTL_ID_MAP 手工指定基因对应的 OpenGWAS eQTL id，
#       默认用 org.Hs.eg.db 将 SYMBOL 转 Ensembl 后拼 "eqtl-a-ENSG..."。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
source("scripts/ich_outcome_ids.R")

ICH_OUTCOME_ID <- Sys.getenv("ICH_OUTCOME_ID", ICH_PRIMARY)
EQTL_ID_MAP    <- c()   # 例：c(ANXA1 = "eqtl-a-ENSG00000135046")
MR_P1          <- 5e-6
MR_CLUMP_R2    <- 0.001
MR_CLUMP_KB    <- 10000

if (!nzchar(ICH_OUTCOME_ID)) {
  message("[SKIP] 未设置 ICH_OUTCOME_ID -- MR 模块暂不运行。")
} else if (!nzchar(ieugwasr::get_opengwas_jwt())) {
  message("[SKIP] 未检测到 OPENGWAS_JWT -- 请在 ~/.Renviron 配置后重启 R 会话。")
  message("        申请地址：https://api.opengwas.io/profile/  -> Generate a token")
} else if (!ensure_pkg("TwoSampleMR") || !ensure_pkg("ieugwasr")) {
  message("[SKIP] 缺少 TwoSampleMR / ieugwasr")
} else {
  suppressPackageStartupMessages({library(TwoSampleMR); library(ieugwasr); library(org.Hs.eg.db)})
  key_files <- list.files(DATA_PROC, pattern = "key_genes\\.csv$", recursive = TRUE, full.names = TRUE)
  # 候选基因 = WGCNA 关键基因（跨队列） ∪ 核心 mitoxyperilysis 基因
  wgcna_genes <- if (length(key_files)) {
    unlist(lapply(key_files, function(f) as.character(read.csv(f)$gene)), use.names = FALSE)
  } else character(0)
  genes_all <- unique(toupper(c(wgcna_genes, MOXY_GENES, "ANXA1")))
  # 数量控制：核心集全保留 + 每个队列 top N 关键基因，避免 MR 跑太久
  TOP_N <- as.integer(Sys.getenv("MR_TOP_N", "8"))
  top_wgcna <- if (length(key_files)) {
    unlist(lapply(key_files, function(f) {
      d <- read.csv(f); head(as.character(d$gene)[order(-d$abs_gs)], TOP_N)
    }), use.names = FALSE)
  } else character(0)
  genes <- unique(toupper(c(MOXY_GENES, "ANXA1", top_wgcna)))
  # eQTL MR 用人类同源基因；动物基因名多为大写 Symbol，org.Hs.eg.db 能映射的即保留
  message("[INFO] MR 候选基因数：", length(genes), "（核心集 ", length(MOXY_GENES),
          " + WGCNA top", TOP_N, "，总候选 ", length(genes_all), "）")
  message("[INFO] 候选基因：", paste(genes, collapse = ", "))

  results <- list()
  for (gene in genes) {
    eqtl <- if (gene %in% names(EQTL_ID_MAP)) EQTL_ID_MAP[[gene]] else {
      ens <- tryCatch(AnnotationDbi::select(get("org.Hs.eg.db"), keys = gene,
                      columns = "ENSEMBL", keytype = "SYMBOL")$ENSEMBL[1], error = function(e) NA)
      if (is.na(ens)) { message("[SKIP] ", gene, ": 无法找到 Ensembl ID"); next }
      paste0("eqtl-a-", ens)
    }
    info <- tryCatch(ieugwasr::gwasinfo(eqtl), error = function(e) NULL)
    if (is.null(info) || nrow(info) == 0) { message("[SKIP] ", gene, ": OpenGWAS 无 ", eqtl); next }
    expo <- tryCatch(TwoSampleMR::extract_instruments(outcomes = eqtl, p1 = MR_P1,
                     clump = TRUE, r2 = MR_CLUMP_R2, kb = MR_CLUMP_KB),
                     error = function(e) { message("[WARN] ", gene, ": ", conditionMessage(e)); NULL })
    if (is.null(expo) || nrow(expo) == 0) { message("[SKIP] ", gene, ": 无有效工具变量"); next }
    out <- tryCatch(TwoSampleMR::extract_outcome_data(snps = expo$SNP, outcomes = ICH_OUTCOME_ID),
                    error = function(e) { message("[WARN] ", gene, " outcome: ", conditionMessage(e)); NULL })
    if (is.null(out) || nrow(out) == 0) { message("[SKIP] ", gene, ": outcome 无匹配 SNP"); next }
    dat <- TwoSampleMR::harmonise_data(expo, out)
    if (nrow(dat) < 3) { message("[SKIP] ", gene, ": 协调后 SNP < 3"); next }
    mrres <- TwoSampleMR::mr(dat, method_list = c("mr_ivw", "mr_egger_regression",
                                                  "mr_weighted_median"))
    het <- tryCatch(TwoSampleMR::mr_heterogeneity(dat), error = function(e) NULL)
    ple <- tryCatch(TwoSampleMR::mr_pleiotropy_test(dat), error = function(e) NULL)
    mrres$gene <- gene; mrres$eqtl_id <- eqtl; mrres$n_snp <- nrow(dat)
    results[[gene]] <- mrres
    write.csv(mrres, file.path(DATA_PROC, paste0("MR_", gene, ".csv")), row.names = FALSE)
    if (!is.null(het)) write.csv(het, file.path(DATA_PROC, paste0("MR_", gene, "_heterogeneity.csv")), row.names = FALSE)
    if (!is.null(ple)) write.csv(ple, file.path(DATA_PROC, paste0("MR_", gene, "_pleiotropy.csv")), row.names = FALSE)
    # TwoSampleMR mr() 的列名是 b，方法名是 "Inverse variance weighted"
    ivw <- suppressWarnings(as.numeric(mrres$b[grepl("Inverse variance", mrres$method, ignore.case = TRUE)]))
    ivw_p <- suppressWarnings(as.numeric(mrres$pval[grepl("Inverse variance", mrres$method, ignore.case = TRUE)]))
    if (length(ivw) && !is.na(ivw[1])) {
      message("[OK] ", gene, " MR 完成，IVW beta = ", signif(ivw[1], 3),
              ", p = ", signif(ivw_p[1], 3))
    } else {
      message("[OK] ", gene, " MR 完成（IVW 不可用）")
    }
  }
  if (length(results)) {
    write.csv(do.call(rbind, results), file.path(RESULTS, "MR_summary.csv"), row.names = FALSE)
  }
}

# ---- 虚拟敲除说明（不伪造结果）----
# 如需补充"干实验功能验证"，可查询公开 CRISPR 筛选资源（DepMap、Project Score、
# GenomeCRISPR）中目标基因的细胞活力/炎症相关表型；该步骤需单独配置数据源，
# 本骨架不生成占位数据。
