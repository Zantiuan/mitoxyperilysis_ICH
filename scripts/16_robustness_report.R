# ============================================================
# 16_robustness_report.R -- 14 基因稳健性评分与排名
# 输入 results/screen_all_genes_IVW.csv
# 输出 results/gene_robustness_score.csv + 控制台摘要
# ============================================================
# --- portable repo-root detection (edit-free after cloning) ---
repo_root <- getwd()
while (!file.exists(file.path(repo_root, "README.md")) && dirname(repo_root) != repo_root) repo_root <- dirname(repo_root)
setwd(repo_root); rm(repo_root)
RESULTS <- "results"
suppressPackageStartupMessages({library(dplyr)})
f <- "results/screen_all_genes_MR_all.csv"
if (!file.exists(f)) { message("[SKIP] 无筛选结果"); quit(status = 0) }
d <- read.csv(f, stringsAsFactors = FALSE)
# 只保留 IVW 主估计（长表中每个基因×阈值×队列含 IVW/Egger/加权中位数等多方法行）
d <- d[d$method == "Inverse variance weighted", ]
for (cc in c("b", "se", "pval", "threshold", "n_iv", "iv_F_median", "iv_weak",
             "Q_pval", "egger_intercept_p")) d[[cc]] <- suppressWarnings(as.numeric(d[[cc]]))

genes <- unique(d$gene)
rows <- list()

# 严格判据（吸取 RICTOR 教训）：
#  S1 发现队列两个阈值都显著（避免只在宽松阈值才 p<0.05 的假象）
#  S2 效应量阈值稳定：两阈值 beta 同号且幅度差 < 50%（防赢家诅咒）
#  S3 跨 ICH 队列方向一致（含发现+2 独立 replication，一致性>=0.75）
#  S4 阴性对照两个阈值都不显著（防 GLIPR2 型：低阈值阴性对照显著）
#  S5 工具强度：两阈值中位 F 都>10 且无弱工具
#  S6 全队列全阈值无定向多效性（Egger intercept p 均>=0.05，防 MYD88 型）
for (g in genes) {
  dg <- d[d$gene == g, ]
  disc <- dg[dg$role == "discovery", ]
  ich_all <- dg[dg$role %in% c("discovery", "replication", "sensitivity"), ]
  negc <- dg[dg$role == "negative_control", ]
  if (!nrow(disc)) next

  thrs <- sort(unique(disc$threshold))
  dm_strict <- disc[disc$threshold == max(thrs), ]   # 主阈值=最宽松( SNP 最全 )
  b_main <- dm_strict$b[1]; p_main <- dm_strict$pval[1]

  # S1 发现队列两阈值均显著
  p_disc_all <- disc$pval[1:length(thrs)]
  s1 <- as.integer(length(thrs) >= 2 && all(!is.na(p_disc_all)) && all(p_disc_all < 0.05))

  # S2 效应量跨阈值稳定：同号 且 幅度差<50%
  b_by_thr <- vapply(thrs, function(t) disc$b[disc$threshold == t][1], numeric(1))
  b_by_thr <- b_by_thr[!is.na(b_by_thr)]
  if (length(b_by_thr) >= 2) {
    same_sign <- all(b_by_thr > 0) || all(b_by_thr < 0)
    rel_change <- max(abs(b_by_thr)) / max(min(abs(b_by_thr)), 1e-6)
    s2 <- as.integer(same_sign && rel_change < 1.5)
  } else s2 <- 0

  # S3 跨 ICH 队列方向一致（主阈值）
  ich_m <- ich_all[ich_all$threshold == max(thrs) & !is.na(ich_all$b), ]
  if (nrow(ich_m) >= 2) {
    consistent <- max(sum(ich_m$b > 0), sum(ich_m$b < 0)) / nrow(ich_m)
    s3 <- as.integer(consistent >= 0.75)
  } else s3 <- 0
  n_sig_repl <- sum(ich_m$pval < 0.05 & ich_m$role %in% c("replication", "sensitivity"), na.rm = TRUE)

  # S4 阴性对照所有阈值均不显著
  p_neg_all <- if (nrow(negc)) vapply(unique(negc$threshold), function(t)
                    negc$pval[negc$threshold == t][1], numeric(1)) else numeric(0)
  s4 <- as.integer(length(p_neg_all) > 0 && all(!is.na(p_neg_all)) && all(p_neg_all >= 0.05))

  # S5 工具强度：所有阈值中位 F>10 且无弱工具
  f_ok <- all(vapply(unique(disc$threshold), function(t) {
    row <- disc[disc$threshold == t, ][1, ]
    !is.na(row$iv_F_median) && row$iv_F_median > 10 && (is.na(row$iv_weak) || row$iv_weak == 0)
  }, logical(1)))
  s5 <- as.integer(f_ok)

  # S6 全队列全阈值 Egger intercept p 均 >= 0.05
  eg_all <- d$egger_intercept_p[!is.na(d$egger_intercept_p) & d$gene == g]
  s6 <- as.integer(length(eg_all) > 0 && all(eg_all >= 0.05))

  score <- s1 + s2 + s3 + s4 + s5 + s6
  rows[[g]] <- data.frame(
    gene = g, n_iv = dm_strict$n_iv[1], n_ich_cohorts = nrow(ich_m),
    beta_discovery = b_main, p_discovery = p_main,
    n_sig_replication = n_sig_repl,
    discovery_both_sig = s1, effect_stable = s2, dir_consistent_cohorts = s3,
    negative_control_pass = s4, instrument_strong = s5, no_pleiotropy = s6,
    score = score, stringsAsFactors = FALSE
  )
}

sc <- do.call(rbind, rows)
sc <- sc[order(-sc$score, sc$p_discovery), ]
rownames(sc) <- NULL
write.csv(sc, file.path(RESULTS, "gene_robustness_score.csv"), row.names = FALSE)

cat("========== 严格稳健性评分排名（满分6）==========\n")
print(sc[, c("gene", "score", "n_iv", "beta_discovery", "p_discovery",
             "n_sig_replication", "discovery_both_sig", "effect_stable",
             "dir_consistent_cohorts", "negative_control_pass",
             "instrument_strong", "no_pleiotropy")], row.names = FALSE)
cat("\n评分说明：1=发现两阈值均显著 2=效应跨阈值稳定 3=队列方向一致 4=阴性对照两阈值均不显著 5=工具强 6=全队列无多效性\n")
