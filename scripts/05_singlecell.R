# ============================================================
# 05_singlecell.R -- 单细胞分析（QC → 聚类 → 注释 → 每细胞 moxy 评分 → CellChat）
# 输入：data/raw/sc/{GSE}/ 下的 10x 补充文件（需 01 脚本设 DOWNLOAD_SUPP <- TRUE
#       或手动下载 GSE*_RAW.tar 解压）。仅有 series matrix 时脚本会明确跳过。
# 输出：data/processed/{GSE}/*_seurat.rds、*_cellchat_*.rds、细胞统计表、UMAP 图
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(Seurat); library(CellChat); library(ggplot2)})

CELL_MARKERS <- list(
  microglia   = c("P2RY12", "CX3CR1", "TMEM119", "AIF1", "CSF1R", "C1QA"),
  macrophage  = c("CD14", "LYZ", "FCGR3A", "S100A8", "S100A9", "CD68"),
  astrocyte   = c("GFAP", "AQP4", "SLC1A2", "S100B"),
  oligodendr  = c("MBP", "MOBP", "PLP1", "OLIG1", "OLIG2"),
  OPC         = c("PDGFRA", "CSPG4", "SOX10"),
  neuron      = c("RBFOX3", "SYT1", "SLC17A7", "CAMK2A", "GAD1"),
  endothelial = c("CLDN5", "PECAM1", "VWF", "ENG"),
  pericyte    = c("PDGFRB", "RGS5", "DCN", "LUM")
)

match_gene_case <- function(genes, rown) {
  idx <- match(toupper(genes), toupper(rown))
  rown[idx[!is.na(idx)]]
}

find_counts <- function(gse_id) {
  base <- file.path(DATA_RAW, "sc", gse_id)
  if (!dir.exists(base)) return(NULL)
  h5 <- list.files(base, pattern = "\\.h5$", recursive = TRUE, full.names = TRUE)
  if (length(h5)) return(list(type = "h5", path = h5[1]))
  mtx <- list.files(base, pattern = "matrix\\.mtx(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  if (length(mtx)) {
    d <- dirname(mtx[1])
    if (all(file.exists(file.path(d, c("features.tsv.gz", "barcodes.tsv.gz")))) ||
        all(file.exists(file.path(d, c("genes.tsv", "barcodes.tsv")))))
      return(list(type = "mtx", path = d))
  }
  NULL
}

process_sc <- function(gse_id, species = c("mouse", "human")) {
  species <- match.arg(species)
  cnt <- find_counts(gse_id)
  if (is.null(cnt)) {
    message("[SKIP] ", gse_id, "：未找到 10x count 矩阵（h5 或 matrix.mtx）。",
            "请下载 GEO supplementary files 并解压到 data/raw/sc/", gse_id, "/")
    return(NULL)
  }
  message("[INFO] ", gse_id, " 读取 ", cnt$type, " : ", cnt$path)
  raw <- if (cnt$type == "h5") Seurat::Read10X_h5(cnt$path) else Seurat::Read10X(cnt$path)
  if (is.list(raw)) raw <- raw[[1]]
  sc <- Seurat::CreateSeuratObject(counts = raw, project = gse_id, min.cells = 3, min.features = 200)
  debug_n <- as.integer(Sys.getenv("SC_DEBUG_N", "0"))
  if (debug_n > 0 && ncol(sc) > debug_n) sc <- subset(sc, cells = sample(colnames(sc), debug_n))

  mt <- if (species == "human") "^MT-" else "^mt-"
  sc[["percent.mt"]] <- Seurat::PercentageFeatureSet(sc, pattern = mt)
  sc <- subset(sc, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)

  sc <- Seurat::NormalizeData(sc, verbose = FALSE) %>%
    Seurat::FindVariableFeatures(verbose = FALSE) %>%
    Seurat::ScaleData(verbose = FALSE) %>%
    Seurat::RunPCA(npcs = 30, verbose = FALSE)
  sc <- Seurat::FindNeighbors(sc, dims = 1:20, verbose = FALSE) %>%
    Seurat::FindClusters(resolution = 0.6, verbose = FALSE) %>%
    Seurat::RunUMAP(dims = 1:20, verbose = FALSE)

  # ---- 细胞类型注释：每簇 module score 最大值 ----
  message("[DBG] celltype module scores start, cells=", ncol(sc))
  feat <- lapply(CELL_MARKERS, function(g) unique(match_gene_case(g, rownames(sc))))
  feat <- Filter(length, feat)
  mg <- unique(match_gene_case(MOXY_GENES, rownames(sc)))
  # 用 normalized data 的基因内 z-score 计算模块评分（不依赖 AddModuleScore）
  use_genes <- unique(c(unlist(feat), mg))
  mat <- as.matrix(Seurat::GetAssayData(sc, layer = "data")[use_genes, , drop = FALSE])
  zmat <- t(scale(t(mat)))
  ct_scores <- sapply(feat, function(gs) as.numeric(colMeans(zmat[gs, , drop = FALSE])))
  if (is.null(dim(ct_scores))) ct_scores <- matrix(ct_scores, ncol = length(feat),
                                                   dimnames = list(NULL, names(feat)))
  cluster_ids <- levels(sc$seurat_clusters)
  score_mat <- t(sapply(cluster_ids, function(cl)
    colMeans(ct_scores[as.character(sc$seurat_clusters) == cl, , drop = FALSE])))
  lab <- colnames(score_mat)[apply(score_mat, 1, which.max)]
  weak <- apply(score_mat, 1, max) < 0.05
  lab[weak] <- "Unknown"
  names(lab) <- cluster_ids
  sc$celltype <- factor(unname(lab[as.character(sc$seurat_clusters)]))

  # ---- 每细胞 moxy 评分 ----
  message("[DBG] moxy score start")
  sc$moxy_score <- as.numeric(colMeans(zmat[mg, , drop = FALSE]))
  sc$score_grp <- factor(ifelse(sc$moxy_score >= median(sc$moxy_score, na.rm = TRUE), "High", "Low"),
                         levels = c("High", "Low"))

  message("[DBG] saving results start")
  out_dir <- file.path(DATA_PROC, gse_id); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(sc, file.path(out_dir, paste0(gse_id, "_seurat.rds")))
  ct_tab <- as.data.frame(table(celltype = sc$celltype))
  write.csv(ct_tab, file.path(out_dir, paste0(gse_id, "_celltype_counts.csv")), row.names = FALSE)
  ms <- data.frame(celltype = sc$celltype, moxy_score = sc$moxy_score)
  ct_moxy <- do.call(rbind, lapply(levels(droplevels(ms$celltype)), function(nm) {
    x <- ms$moxy_score[ms$celltype == nm]
    data.frame(celltype = nm, mean_moxy = mean(x), median_moxy = median(x))
  }))
  write.csv(ct_moxy, file.path(out_dir, paste0(gse_id, "_moxy_by_celltype.csv")), row.names = FALSE)

  p1 <- Seurat::DimPlot(sc, reduction = "umap", group.by = "celltype", label = TRUE, pt.size = .4) +
    theme_bw(base_size = 11) + labs(title = paste0(gse_id, " cell types"))
  p2 <- Seurat::DimPlot(sc, reduction = "umap", group.by = "score_grp", pt.size = .3) +
    theme_bw(base_size = 11) + labs(title = paste0(gse_id, " moxy High/Low"))
  ggsave(file.path(FIGURES, paste0(gse_id, "_umap_celltype.png")), p1, width = 6.5, height = 5, dpi = 150)
  ggsave(file.path(FIGURES, paste0(gse_id, "_umap_score.png")), p2, width = 6, height = 4.5, dpi = 150)

  # ---- CellChat：髓系细胞 High vs Low 分别建网 ----
  myel <- subset(sc, celltype %in% c("microglia", "macrophage"))
  if (ncol(myel) >= 50) {
    for (grp in c("High", "Low")) {
      sub <- subset(myel, score_grp == grp)
      if (ncol(sub) < 20) next
      idents <- droplevels(sub$celltype)
      if (nlevels(idents) < 2) { message("[WARN] ", grp, " 组细胞类型不足 2 类，跳过 CellChat"); next }
      sub$celltype <- idents
      Seurat::Idents(sub) <- idents
      cc <- tryCatch({
        x <- CellChat::createCellChat(object = sub, group.by = "celltype", assay = "RNA")
        x@DB <- if (species == "human") CellChat::CellChatDB.human else CellChat::CellChatDB.mouse
        x <- CellChat::subsetData(x)
        x <- CellChat::identifyOverExpressedGenes(x)
        x <- CellChat::identifyOverExpressedInteractions(x)
        x <- CellChat::computeCommunProb(x)
        x <- CellChat::filterCommunication(x, min.cells = 10)
        x <- CellChat::computeCommunProbPathway(x)
        x <- CellChat::aggregateNet(x)
        x
      }, error = function(e) { message("[WARN] CellChat ", grp, " 失败: ", conditionMessage(e)); NULL })
      if (!is.null(cc)) {
        saveRDS(cc, file.path(out_dir, paste0(gse_id, "_cellchat_", grp, ".rds")))
        net <- cc@net$count
        if (!is.null(net)) write.csv(as.data.frame(net),
          file.path(out_dir, paste0(gse_id, "_cellchat_", grp, "_network.csv")))
      }
    }
  }
  message("[OK] ", gse_id, "：", ncol(sc), " 细胞，", length(unique(sc$celltype)), " 类细胞")
  invisible(sc)
}

# 人 ICH 优先：GSE266873（血肿周边水肿，多时间点）
# 鼠 ICH：GSE167593（control / IS / HS）
process_sc("GSE266873", "human")
process_sc("GSE167593", "mouse")
# TBI 扩展（需下载补充文件后取消注释）：
# process_sc("GSE277487", "mouse"); process_sc("GSE175430", "mouse")
