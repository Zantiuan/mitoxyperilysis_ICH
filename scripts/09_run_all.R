# ============================================================
# 09_run_all.R -- 主运行器
# 用法：Rscript scripts/09_run_all.R
#       Rscript scripts/09_run_all.R 02,03,04   # 只跑指定步骤
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
source("scripts/00_config.R")

STEPS <- c("01_download_data.R", "02_bulk_diff.R", "03_moxy_score.R",
           "04_immune_infiltration.R", "05_singlecell.R",
           "06_key_genes.R", "08_multi_cohort_validation.R")

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- strsplit(Sys.getenv("PIPELINE_STEPS"), ",")[[1]]
if (length(args) > 0 && nzchar(args[1])) {
  picked <- unlist(strsplit(args[1], ","))
  nums <- sub("^([0-9]+).*", "\\1", basename(STEPS))
  STEPS <- STEPS[picked %in% nums | picked %in% basename(STEPS) |
                   picked %in% sub("\\.R$", "", basename(STEPS))]
}

message("===== ICH/TBI mitoxyperilysis 纯生信流程 =====")
for (s in STEPS) {
  message("\n>>> ", s)
  t0 <- Sys.time()
  ok <- tryCatch({ source(file.path("00_scripts", s)); TRUE },
                 error = function(e) { message("[FAIL] ", conditionMessage(e)); FALSE })
  message(if (ok) "[DONE] " else "[ERROR] ", s, " 用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒")
}
message("\n全部步骤结束。MR 步骤（07）在设置有效 ICH_OUTCOME_ID 后单独运行。")
