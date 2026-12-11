# ============================================================
# 01_download_data.R -- 从 NCBI GEO 下载公开数据（bulk + sc）
# 输出：data/raw/{bulk,sc}/{GSE}/{GSE}_GEO_object.rds + metadata.csv
# 注：单细胞的 count 矩阵通常在 supplementary files 中；本脚本默认
#     只抓 series matrix（含样本注释）。需要真实 count 时设
#     DOWNLOAD_SUPP <- TRUE，会把补充文件下载到同目录（可能很大）。
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")
suppressPackageStartupMessages(library(GEOquery))

BULK_DATASETS <- c("GSE288102", "GSE266602", "GSE149317", "GSE290311", "GSE228222")
SC_DATASETS   <- c("GSE266873", "GSE333172", "GSE167593",
                   "GSE277487", "GSE175430", "GSE129927")
DOWNLOAD_SUPP <- FALSE

download_one <- function(gse_id, out_dir, supp = FALSE) {
  dest <- file.path(out_dir, gse_id)
  dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  obj_path <- file.path(dest, paste0(gse_id, "_GEO_object.rds"))
  if (file.exists(obj_path)) {
    message("[SKIP] ", gse_id, " 已存在")
    return(invisible(TRUE))
  }
  message("[DOWNLOAD] ", gse_id)
  gse <- tryCatch(GEOquery::getGEO(gse_id, destdir = dest, GSEMatrix = TRUE,
                                   getGPL = FALSE, parseCharacteristics = TRUE),
                  error = function(e) { message("[FAIL] ", gse_id, ": ", conditionMessage(e)); NULL })
  if (is.null(gse) || length(gse) == 0) return(invisible(FALSE))
  saveRDS(gse, obj_path)
  meta <- Biobase::pData(gse[[1]])
  write.csv(meta, file.path(dest, paste0(gse_id, "_metadata.csv")), row.names = FALSE)
  message("[OK] ", gse_id, " -- ", nrow(meta), " 个样本, ",
          length(gse), " 个平台对象")
  if (supp) {
    message("[INFO] 下载 ", gse_id, " 补充文件（可能较大）...")
    tryCatch(GEOquery::getGEOSuppFiles(gse_id, baseDir = dest, fetch_files = TRUE),
             error = function(e) message("[WARN] 补充文件下载失败: ", conditionMessage(e)))
  }
  invisible(TRUE)
}

message("==== Bulk 数据集 ====")
for (g in BULK_DATASETS) download_one(g, file.path(DATA_RAW, "bulk"))
message("==== 单细胞数据集 ====")
for (g in SC_DATASETS) download_one(g, file.path(DATA_RAW, "sc"), supp = DOWNLOAD_SUPP)
message("[DONE] 下载结束，检查 data/raw/ 下各目录。")
