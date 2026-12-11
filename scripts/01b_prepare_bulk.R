# ============================================================
# 01b_prepare_bulk.R -- 从 GEO supplementary files 构建 bulk 表达矩阵
# RNA-seq 数据集的 series matrix 通常没有表达值（0 行），本脚本读取：
#   GSE288102 : RAW.tar 内每样本 2 列 readcount
#   GSE266602 : gene_count_matrix.txt.gz
#   GSE149317 : expressed_gene_reads.txt.gz（含 Symbol 列）
#   GSE290311 : FPKM xlsx（gene_name + FPKM.* 列）
#   GSE228222 : FPKM xlsx（gene_name + FPKM.* 列）
# 输出 data/processed/{GSE}/expr_raw.rds : list(expr=基因x样本, meta=样本注释)
# 列名为 GSM 号，便于与 GEO 元数据对齐。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages(library(readxl))

meta_with_gsm <- function(gse_id) {
  g <- load_gse(gse_id, "bulk")
  m <- gse_meta(g)
  m$gsm <- rownames(m)
  rownames(m) <- m$gsm
  m
}

map_cols_to_gsm <- function(cols, titles, meta, tr_col, tr_title = tr_col) {
  key <- tr_col(cols)
  idx <- match(key, tr_title(titles))
  if (all(is.na(idx))) stop("样本列与元数据标题无法匹配: ", paste(key, collapse = ","))
  meta$gsm[idx]
}

# ---- GSE288102: tar 内 9 个 2 列 counts ----
prep_288102 <- function() {
  gse_id <- "GSE288102"
  meta <- meta_with_gsm(gse_id)
  tarf <- file.path(DATA_RAW, "bulk", gse_id, "suppl", paste0(gse_id, "_RAW.tar"))
  out_dir <- file.path(dirname(tarf), "extracted"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  untar(tarf, exdir = out_dir)
  fs <- list.files(out_dir, pattern = "readcount\\.txt\\.gz$", full.names = TRUE)
  mats <- lapply(fs, function(f) {
    d <- read.table(gzfile(f), header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    colnames(d)[2] <- sub("_.*", "", basename(f))   # GSM
    d
  })
  expr <- Reduce(function(a, b) merge(a, b, by = colnames(a)[1], all = TRUE), mats)
  rownames(expr) <- expr[[1]]; expr <- expr[, -1, drop = FALSE]
  # Ensembl rat ID -> Symbol
  if (requireNamespace("org.Rn.eg.db", quietly = TRUE)) {
    library(org.Rn.eg.db)
    mp <- AnnotationDbi::select(org.Rn.eg.db, keys = rownames(expr),
                                columns = "SYMBOL", keytype = "ENSEMBL")
    mp <- mp[!duplicated(mp$ENSEMBL), ]
    mapped <- as.character(mp$SYMBOL[match(rownames(expr), mp$ENSEMBL)])
    rn <- ifelse(!is.na(mapped) & nzchar(mapped), mapped, rownames(expr))
    rn[is.na(rn) | !nzchar(rn)] <- paste0("GENE_", seq_along(rn))[is.na(rn) | !nzchar(rn)]
    rownames(expr) <- make.unique(toupper(rn))
  }
  rownames(expr) <- make.unique(toupper(rownames(expr)))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  dir.create(file.path(DATA_PROC, gse_id), showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(expr = as.matrix(expr), meta = meta),
          file.path(DATA_PROC, gse_id, "expr_raw.rds"))
  message("[OK] GSE288102 表达矩阵: ", nrow(expr), " 基因 x ", ncol(expr), " 样本")
}

# ---- GSE266602: 基因 x 样本 count 矩阵 ----
prep_266602 <- function() {
  gse_id <- "GSE266602"; meta <- meta_with_gsm(gse_id)
  f <- file.path(DATA_RAW, "bulk", gse_id, "suppl", "GSE266602_gene_count_matrix.txt.gz")
  d <- read.table(gzfile(f), header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
  tr <- function(x) {
    x <- gsub("^microglia,", "", x)
    x <- gsub(",Day([0-9]+)_", "_\\1d", x)
    gsub("_7d(?=[0-9])", "", x, perl = TRUE)
  }
  gsms <- map_cols_to_gsm(colnames(d), meta$title, meta, tr)
  colnames(d) <- gsms
  library(org.Mm.eg.db)
  mp <- AnnotationDbi::select(org.Mm.eg.db, keys = rownames(d), columns = "SYMBOL", keytype = "ENSEMBL")
  mp <- mp[!duplicated(mp$ENSEMBL), ]
  mapped <- as.character(mp$SYMBOL[match(rownames(d), mp$ENSEMBL)])
  rn <- ifelse(!is.na(mapped) & nzchar(mapped), mapped, rownames(d))
  rn[is.na(rn) | !nzchar(rn)] <- paste0("GENE_", seq_along(rn))[is.na(rn) | !nzchar(rn)]
  rownames(d) <- make.unique(toupper(rn))
  d <- d[!duplicated(rownames(d)), , drop = FALSE]
  dir.create(file.path(DATA_PROC, gse_id), showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(expr = as.matrix(d), meta = meta), file.path(DATA_PROC, gse_id, "expr_raw.rds"))
  message("[OK] GSE266602 表达矩阵: ", nrow(d), " 基因 x ", ncol(d), " 样本")
}

# ---- GSE149317: 含 Symbol 列的 reads 矩阵 ----
prep_149317 <- function() {
  gse_id <- "GSE149317"; meta <- meta_with_gsm(gse_id)
  f <- file.path(DATA_RAW, "bulk", gse_id, "suppl", "GSE149317_expressed_gene_reads.txt.gz")
  ln <- readLines(gzfile(f), warn = FALSE)
  hdr <- strsplit(ln[1], "\t", fixed = TRUE)[[1]]
  rows <- strsplit(ln[-1], "\t", fixed = TRUE)
  nc <- max(max(lengths(rows)), length(hdr))
  rows <- lapply(rows, function(r) c(r, rep("", nc - length(r))))
  d <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  colnames(d) <- c(hdr, paste0("extra", seq_len(nc - length(hdr))))[seq_len(nc)]
  sym <- d$Symbol; d <- d[, !(colnames(d) %in% c("Symbol", "Chr", "GeneType", "Description")), drop = FALSE]
  tr <- function(x) gsub("^Brain,\\s*", "", x)
  gsms <- map_cols_to_gsm(colnames(d), meta$title, meta, tr)
  d <- d[, !is.na(gsms), drop = FALSE]; colnames(d) <- gsms[!is.na(gsms)]
  rownames(d) <- make.unique(toupper(as.character(sym)))
  d <- d[!is.na(rownames(d)) & rownames(d) != "", , drop = FALSE]
  d <- d[!duplicated(rownames(d)), , drop = FALSE]
  dir.create(file.path(DATA_PROC, gse_id), showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(expr = as.matrix(d), meta = meta), file.path(DATA_PROC, gse_id, "expr_raw.rds"))
  message("[OK] GSE149317 表达矩阵: ", nrow(d), " 基因 x ", ncol(d), " 样本")
}

# ---- GSE290311 / GSE228222: FPKM xlsx ----
prep_xlsx <- function(gse_id, file, tr_col, tr_title) {
  meta <- meta_with_gsm(gse_id)
  d <- as.data.frame(readxl::read_excel(file), check.names = FALSE)
  gn <- if ("gene_name" %in% colnames(d)) d$gene_name else d[[1]]
  d <- d[, grepl("^FPKM\\.", colnames(d)), drop = FALSE]
  gsms <- map_cols_to_gsm(colnames(d), meta$title, meta, tr_col, tr_title)
  colnames(d) <- gsms; rownames(d) <- make.unique(toupper(as.character(gn)))
  d <- d[!is.na(rownames(d)) & nzchar(rownames(d)), , drop = FALSE]
  d <- d[!duplicated(rownames(d)), , drop = FALSE]
  dir.create(file.path(DATA_PROC, gse_id), showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(expr = as.matrix(d), meta = meta), file.path(DATA_PROC, gse_id, "expr_raw.rds"))
  message("[OK] ", gse_id, " 表达矩阵: ", nrow(d), " 基因 x ", ncol(d), " 样本")
}

prep_288102()
prep_266602()
prep_149317()
prep_xlsx("GSE290311", file.path(DATA_RAW, "bulk/GSE290311/suppl/GSE290311_1_genes_fpkm_expression.xlsx"),
          function(x) gsub("^FPKM\\.", "", x),
          function(x) sub("\\.$", "", sub(".* ", "", x)))
prep_xlsx("GSE228222", file.path(DATA_RAW, "bulk/GSE228222/suppl/GSE228222_genes_fpkm_expression.xlsx"),
          function(x) gsub("^FPKM\\.", "", x),
          function(x) trimws(sub(".*,", "", x)))
