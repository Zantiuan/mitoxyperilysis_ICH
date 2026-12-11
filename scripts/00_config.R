# ============================================================
# 00_config.R -- ICH/TBI mitoxyperilysis 纯生信项目全局配置
# R 4.3.3 / Windows (Git Bash)
# 所有脚本第一行统一 source 本文件；本文件负责 setwd 到项目根目录。
# ============================================================

# --- portable repo-root detection (no manual editing needed after cloning) ---
# The repository root is the directory that contains README.md. Walk up from
# the current working directory until it is found; fall back to "." if absent.
find.repo.root <- function(start = getwd()) {
  d <- start
  while (!file.exists(file.path(d, "README.md")) && dirname(d) != d) d <- dirname(d)
  if (file.exists(file.path(d, "README.md"))) d else start
}
PROJECT_DIR <- find.repo.root()
rm(find.repo.root)
setwd(PROJECT_DIR)
DATA_RAW  <- file.path(PROJECT_DIR, "data/raw")
DATA_PROC <- file.path(PROJECT_DIR, "data/processed")
RESULTS   <- file.path(PROJECT_DIR, "results")
FIGURES   <- file.path(RESULTS, "figures")
DOCS      <- file.path(PROJECT_DIR, "docs")
for (d in c(DATA_RAW, DATA_PROC, RESULTS, FIGURES, DOCS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- Mitoxyperilysis 核心基因集 (Wang et al., Cell 2025) ----
MOXY_GENES <- c("BAK1", "BAX", "BID", "MYD88", "RHOA", "RICTOR",
                "TLR2", "TLR4", "TLR7", "TLR8", "TNFRSF1A", "TNFRSF1B")

# ---- 标志基因 panel（用于相关性/富集，注意 NOS2 而非 INOS2）----
M1_MARKERS     <- c("NOS2", "TNF", "IL1B", "CXCL9", "CXCL10")
M2_MARKERS     <- c("CD163", "MRC1", "ARG1", "IL10", "MS4A7")
OXID_STRESS    <- c("GPX1", "SOD1", "SOD2", "CAT", "NQO1", "HMOX1")
MEMBRANE_LYSIS <- c("HMGB1", "LDHA", "GSDMD", "NINJ1", "CAPN1")
MICROGLIA      <- c("P2RY12", "CX3CR1", "TMEM119", "AIF1", "CSF1R")
MACROPHAGE     <- c("CD14", "LYZ", "FCGR3A", "S100A8", "S100A9")

SIGNATURE_PANELS <- list(M1 = M1_MARKERS, M2 = M2_MARKERS,
                         OXID = OXID_STRESS, LYSIS = MEMBRANE_LYSIS,
                         MICROGLIA = MICROGLIA, MACROPHAGE = MACROPHAGE)

DEG_CUTOFF_P  <- 0.05
DEG_CUTOFF_FC <- 1.0
SEED_VAL      <- 42
set.seed(SEED_VAL)

# ---- 包管理：注意 Bioconductor 包名大小写 ----
ensure_pkg <- function(pkg, warn = TRUE) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok && warn) message("[WARN] 缺少 R 包: ", pkg)
  ok
}
for (p in c("GEOquery", "limma", "edgeR", "dplyr", "ggplot2", "GSVA",
            "WGCNA", "clusterProfiler", "Seurat", "CellChat")) ensure_pkg(p, warn = FALSE)

# ---- GEO 对象与元数据 ----
load_gse <- function(gse_id, kind = "bulk") {
  f <- file.path(DATA_RAW, kind, gse_id, paste0(gse_id, "_GEO_object.rds"))
  if (!file.exists(f)) return(NULL)
  readRDS(f)
}
gse_meta <- function(gse) as.data.frame(Biobase::pData(gse[[1]]))
gse_expr <- function(gse) Biobase::exprs(gse[[1]])

# ---- 表达矩阵标准化：判断 count / 已 log ----
normalize_expr <- function(expr) {
  expr <- as.matrix(expr)
  storage.mode(expr) <- "double"
  if (max(expr, na.rm = TRUE) > 100 || min(expr, na.rm = TRUE) >= 0) {
    # count-like -> log2 CPM
    if (requireNamespace("edgeR", quietly = TRUE)) {
      keep <- rowSums(expr > 5) >= min(3, ncol(expr))
      expr <- expr[keep, , drop = FALSE]
      expr <- edgeR::cpm(expr, log = TRUE, prior.count = 1)
    } else {
      expr <- log2(expr + 1)
    }
  } else {
    expr <- log2(expr + 1)
  }
  expr[is.finite(expr)] <- expr[is.finite(expr)]
  expr
}

# ---- 探针 -> 基因符号映射（RNA-seq 数据通常已是 symbol）----
map_symbols <- function(expr, gse_id, gset = NULL) {
  if (length(intersect(MOXY_GENES, rownames(expr))) >= 3) return(expr)
  ann_dir <- file.path(DATA_PROC, "annotation"); dir.create(ann_dir, showWarnings = FALSE, recursive = TRUE)
  ann_file <- file.path(ann_dir, paste0(gse_id, "_symbol_map.rds"))
  mp <- if (file.exists(ann_file)) readRDS(ann_file) else NULL
  if (is.null(mp) && !is.null(gset)) {
    gpl_id <- unique(Biobase::annotation(gset[[1]]))
    if (length(gpl_id) == 1 && nzchar(gpl_id)) {
      message("[INFO] 从平台 ", gpl_id, " 读取基因符号注释 ...")
      gpl <- tryCatch(GEOquery::getGEO(gpl_id, GSEMatrix = FALSE), error = function(e) NULL)
      if (!is.null(gpl)) {
        tbl <- Biobase::Table(gpl)
        col <- grep("symbol|gene.title|GENE_SYMBOL", colnames(tbl), value = TRUE, ignore.case = TRUE)
        idcol <- grep("^ID$|probe|id", colnames(tbl), value = TRUE, ignore.case = TRUE)
        if (length(col) && length(idcol)) {
          mp <- setNames(as.character(tbl[[col[1]]]), as.character(tbl[[idcol[1]]]))
          saveRDS(mp, ann_file)
        }
      }
    }
  }
  if (!is.null(mp) && any(rownames(expr) %in% names(mp))) {
    rownames(expr) <- ifelse(rownames(expr) %in% names(mp), mp[rownames(expr)], rownames(expr))
  }
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  expr
}

# ---- 从样本元数据自动推断分组 ----
infer_group <- function(meta) {
  cols <- intersect(c("title", "source_name_ch1", "description",
                      "characteristics_ch1", "characteristics_ch2"), colnames(meta))
  txt <- if (length(cols)) apply(meta[, cols, drop = FALSE], 1, function(x) paste(x, collapse = " ")) else rep("", nrow(meta))
  lo <- tolower(txt)
  grp <- rep(NA_character_, nrow(meta))
  # 注意顺序：治疗组优先，其次对照，再次损伤
  grp[grepl("edaravone|edb|fer-?1|treatment|intervention|drug|pft-?alpha|pte|干预|给药", lo)] <- "Treatment"
  grp[is.na(grp) & grepl("sham|control|contralateral|naive|normal|vehicle|from blood|cont[0-9]|假手术|对照", lo)] <- "Control"
  grp[is.na(grp) & grepl("ipsilateral|\\bipsi[0-9]|hematoma|ich|intracerebral|hemorrhage|hemorrhagic|experimental group|injur|stbi|tbi|cci|出血|损伤|model", lo)] <- "Injury"
  grp
}

# ---- ssGSEA 统一封装（GSVA 包名为 GSVA，不是 gsva）----
run_ssgsea <- function(expr, genes) {
  g <- intersect(genes, rownames(expr))
  if (length(g) < 2) stop("基因集中匹配到表达矩阵的基因少于 2 个")
  if (ensure_pkg("GSVA", warn = FALSE)) {
    out <- tryCatch({
      as.numeric(GSVA::ssgsea(as.matrix(expr[g, , drop = FALSE]),
                              list(moxy = g), verbose = FALSE)[1, ])
    }, error = function(e) NULL)
    if (!is.null(out)) return(out)
  }
  # 降级：按样本内 z-score 的基因集均值
  z <- t(scale(t(expr[g, , drop = FALSE])))
  as.numeric(colMeans(z, na.rm = TRUE))
}

safe_cor <- function(x, y, method = "pearson") {
  x <- as.numeric(x); y <- as.numeric(y)
  if (length(x) < 3 || length(y) < 3 || length(x) != length(y)) return(NA_real_)
  sdx <- sd(x, na.rm = TRUE); sdy <- sd(y, na.rm = TRUE)
  if (is.na(sdx) || is.na(sdy) || sdx == 0 || sdy == 0) return(NA_real_)
  tryCatch(as.numeric(cor.test(x, y, method = method)$estimate), error = function(e) NA_real_)
}
safe_p <- function(x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  if (length(x) < 3 || length(y) < 3 || length(x) != length(y)) return(NA_real_)
  sdx <- sd(x, na.rm = TRUE); sdy <- sd(y, na.rm = TRUE)
  if (is.na(sdx) || is.na(sdy) || sdx == 0 || sdy == 0) return(NA_real_)
  tryCatch(as.numeric(cor.test(x, y)$p.value), error = function(e) NA_real_)
}
wilcox_p <- function(x, y) {
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  tryCatch(as.numeric(wilcox.test(x, y)$p.value), error = function(e) NA_real_)
}

message("[OK] 配置已加载：", PROJECT_DIR)
