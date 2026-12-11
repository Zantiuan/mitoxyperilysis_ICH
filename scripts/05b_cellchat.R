# ============================================================
# 05b_cellchat.R -- 从已保存的 Seurat 对象补跑 CellChat（High vs Low）
# 避免重复耗时的 QC/聚类步骤。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(Seurat); library(CellChat)})

gse_id <- "GSE167593"
species <- "mouse"
out_dir <- file.path(DATA_PROC, gse_id)
sc <- readRDS(file.path(out_dir, paste0(gse_id, "_seurat.rds")))
myel <- subset(sc, celltype %in% c("microglia", "macrophage"))
message("[INFO] 髓系细胞数：", ncol(myel))

for (grp in c("High", "Low")) {
  sub <- subset(myel, score_grp == grp)
  if (ncol(sub) < 20) { message("[SKIP] ", grp, " 细胞数不足"); next }
  idents <- droplevels(sub$celltype)
  if (nlevels(idents) < 2) { message("[SKIP] ", grp, " 细胞类型不足 2 类"); next }
  sub$celltype <- idents
  Seurat::Idents(sub) <- idents
  cc <- tryCatch({
    message("[DBG] ", grp, " create")
    x <- CellChat::createCellChat(object = sub, group.by = "celltype", assay = "RNA")
    x@DB <- if (species == "human") CellChat::CellChatDB.human else CellChat::CellChatDB.mouse
    message("[DBG] ", grp, " subsetData")
    x <- CellChat::subsetData(x)
    message("[DBG] ", grp, " overExpressedGenes")
    x <- CellChat::identifyOverExpressedGenes(x)
    message("[DBG] ", grp, " overExpressedInteractions")
    x <- CellChat::identifyOverExpressedInteractions(x)
    message("[DBG] ", grp, " computeCommunProb")
    x <- CellChat::computeCommunProb(x)
    message("[DBG] ", grp, " filterCommunication")
    x <- CellChat::filterCommunication(x, min.cells = 10)
    message("[DBG] ", grp, " pathway")
    x <- CellChat::computeCommunProbPathway(x)
    x <- CellChat::aggregateNet(x)
    x
  }, error = function(e) { message("[WARN] CellChat ", grp, " 失败: ", conditionMessage(e)); NULL })
  if (!is.null(cc)) {
    saveRDS(cc, file.path(out_dir, paste0(gse_id, "_cellchat_", grp, ".rds")))
    net <- cc@net$count
    if (!is.null(net)) write.csv(as.data.frame(net),
      file.path(out_dir, paste0(gse_id, "_cellchat_", grp, "_network.csv")))
    message("[OK] CellChat ", grp, " 完成，细胞类型：", paste(levels(idents), collapse = ","))
  }
}
