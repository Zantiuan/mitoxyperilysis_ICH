# ============================================================
# 06_key_genes.R -- WGCNA 模块 + DEG 交叉筛选关键基因（纯生信）
# 输出：module-trait 相关性表、hub 基因排序表、GO 富集（有人/鼠 OrgDb 时）
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(WGCNA); library(dplyr)})

run_one <- function(gse_id, species = c("mouse", "human", "rat")) {
  species <- match.arg(species)
  objf <- file.path(DATA_PROC, gse_id, "expr_log.rds")
  scf <- file.path(DATA_PROC, gse_id, "score", paste0(gse_id, "_moxy_score.csv"))
  degf <- file.path(DATA_PROC, gse_id, "DEG", paste0(gse_id, "_DEG_sig.csv"))
  if (!file.exists(objf) || !file.exists(scf)) { message("[SKIP] ", gse_id); return(NULL) }
  obj <- readRDS(objf); expr <- obj$expr
  sc <- read.csv(scf); sc <- sc[match(colnames(expr), sc$sample), ]
  pheno <- sc$moxy_score
  names(pheno) <- colnames(expr)

  # 取方差最高的基因建模，避免全基因矩阵过慢
  if (nrow(expr) > 3000) {
    rv <- apply(expr, 1, var, na.rm = TRUE)
    expr <- expr[order(rv, decreasing = TRUE)[1:3000], , drop = FALSE]
  }
  dat <- t(expr)
  gsg <- WGCNA::goodSamplesGenes(dat, verbose = 0)
  if (!gsg$allOK) dat <- dat[gsg$goodSamples, gsg$goodGenes]
  pheno <- pheno[rownames(dat)]   # dat 的行是样本，列是基因

  message("[INFO] ", gse_id, " 选择软阈值 ...")
  sft <- WGCNA::pickSoftThreshold(dat, powerVector = 1:12, verbose = 0)
  pw <- if (!is.null(sft$powerEstimate) && is.finite(sft$powerEstimate)) sft$powerEstimate else {
    fit <- sft$fitIndices; fit$Power[which.max(fit$SFT.R.sq)]
  }
  net <- WGCNA::blockwiseModules(dat, power = pw, TOMType = "unsigned",
                                 minModuleSize = 30, mergeCutHeight = 0.25,
                                 numericLabels = FALSE, verbose = 0,
                                 saveTOMs = FALSE)
  colors <- net$colors; names(colors) <- colnames(dat)   # dat = 样本 x 基因
  MEs <- net$MEs
  mods <- sort(unique(colors[colors != "grey"]))
  if (!length(mods)) { message("[WARN] ", gse_id, " 未得到非灰模块"); return(NULL) }

  mod_cor <- data.frame(module = mods,
    cor_moxy = sapply(mods, function(m) safe_cor(MEs[, paste0("ME", m)], pheno)),
    p_moxy = sapply(mods, function(m) safe_p(MEs[, paste0("ME", m)], pheno)),
    cor_group = sapply(mods, function(m) safe_cor(MEs[, paste0("ME", m)], as.numeric(obj$group == "Injury"))))
  mod_cor$abs_cor <- abs(mod_cor$cor_moxy)
  mod_cor <- arrange(mod_cor, desc(abs_cor))
  out_dir <- file.path(DATA_PROC, gse_id); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(mod_cor, file.path(out_dir, "wgcna_module_trait.csv"), row.names = FALSE)

  top <- mod_cor$module[1]
  mod_genes <- names(colors)[colors == top]
  deg_sig <- if (file.exists(degf)) read.csv(degf)$gene else character(0)
  # 模块成员度 MM 与基因-性状相关性 GS
  genes_mm <- intersect(mod_genes, colnames(dat))
  mm <- setNames(vapply(genes_mm, function(g)
    abs(safe_cor(dat[, g], MEs[, paste0("ME", top)])), numeric(1)), genes_mm)
  genes_gs <- intersect(mod_genes, rownames(expr))
  gs <- setNames(vapply(genes_gs, function(g)
    abs(safe_cor(expr[g, ], pheno)), numeric(1)), genes_gs)
  cand <- data.frame(gene = union(mod_genes, deg_sig),
                     in_module = union(mod_genes, deg_sig) %in% mod_genes,
                     in_deg = union(mod_genes, deg_sig) %in% deg_sig,
                     row.names = NULL)
  cand$abs_gs <- sapply(cand$gene, function(g) if (g %in% names(gs)) gs[[g]] else NA_real_)
  cand$abs_mm <- sapply(cand$gene, function(g) if (g %in% names(mm)) mm[[g]] else NA_real_)
  cand <- filter(cand, in_module & in_deg) %>% arrange(desc(abs_gs))
  write.csv(cand, file.path(out_dir, "key_genes.csv"), row.names = FALSE)
  message("[OK] ", gse_id, "：软阈值 power=", pw, "，top 模块 ", top,
          "，模块×DEG 关键基因 ", nrow(cand), " 个")

  # ---- GO 富集（需要对应物种 OrgDb；大鼠无 org.Rn.eg.db 时跳过）----
  orgdb <- switch(species, human = "org.Hs.eg.db", mouse = "org.Mm.eg.db", rat = NULL)
  if (!is.null(orgdb) && requireNamespace(orgdb, quietly = TRUE) && nrow(cand) > 0 &&
      requireNamespace("clusterProfiler", quietly = TRUE)) {
    suppressPackageStartupMessages(library(orgdb, character.only = TRUE))
    db <- get(orgdb)
    id <- tryCatch(AnnotationDbi::select(db, keys = cand$gene,
                                         columns = "ENTREZID", keytype = "SYMBOL")$ENTREZID,
                   error = function(e) NULL)
    if (!is.null(id) && length(id) > 5) {
      ego <- tryCatch(clusterProfiler::enrichGO(gene = id, OrgDb = db, ont = "BP",
                                                pAdjustMethod = "BH", qvalueCutoff = 0.05),
                      error = function(e) NULL)
      if (!is.null(ego)) write.csv(as.data.frame(ego), file.path(out_dir, "key_genes_GO_BP.csv"), row.names = FALSE)
    }
  }
  invisible(cand)
}

res <- run_one("GSE288102", "rat")
res2 <- run_one("GSE266602", "mouse")
# 其余数据集可继续：run_one("GSE228222","mouse"); run_one("GSE149317","rat")
