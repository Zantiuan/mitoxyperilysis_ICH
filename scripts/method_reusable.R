# ============================================================
# method_reusable.R
# 可复用的"moxy 评分负对照"框架。
# 与 21_negative_controls.R / 24_reviewer_extra_checks.R 逻辑同源，
# 但参数化、可跨数据集调用：供合成数据验证（26 号脚本）与
# 第二数据集重跑（任务 B/A+B）使用。
#
# 包含三个函数：
#   moxy_negative_control()  —— 五项负对照一次跑完：
#        1) observed            观测评分（参照条件内 z-score，髓系 vs 非髓系均值差）
#        2) random_gene_null    表达量匹配的随机基因集置换检验
#        3) myeloid_high_null   髓系高表达基因零分布（真正的竞争假设）
#        4) removal             剔除先天免疫基因后的剩余基因重算
#        5) detection           各基因在各细胞类型的检出率
#   moxy_interpret()         —— 预先注册的决策规则，输出结论标签
#   simulate_sc_expression() —— 带已知 ground truth 的合成单细胞数据生成器
# ============================================================

#' 运行整套负对照框架。
#'
#' @param expr 表达矩阵（基因 × 细胞），log 尺度；dense matrix 或 sparseMatrix 均可
#' @param celltype 长度为 ncol(expr) 的细胞类型向量
#' @param condition 长度为 ncol(expr) 的条件向量
#' @param gene_set 目标基因集（如 MOXY_GENES）
#' @param myeloid_types 髓系细胞类型（如 c("microglia", "macrophage")）
#' @param ref_condition 在该条件内做 z-score（NULL = 全部细胞；关键：z-score 必须在
#'   参照条件整体上做，不能在髓系内部单独 scale，否则均值恒为 0）
#' @param remove_genes 剔除实验要移除的基因（如先天免疫基因）；NULL = 跳过剔除实验
#' @param count_layer 计数层矩阵（用于检出率判定 counts>0）；NULL 则用 expr>0
#' @param n_perm 置换次数
#' @param n_bins 表达量分箱数（随机/髓系高零分布的表达量匹配维度）
#' @param lfc_cut 髓系高表达基因池的 log2FC 阈值
#' @param seed 随机种子
#' @param verbose 是否打印进度
#' @return 列表（class "moxy_negative_control"），含 observed / random_gene_null /
#'   myeloid_high_null / removal / detection / meta
moxy_negative_control <- function(expr, celltype, condition, gene_set, myeloid_types,
                                  ref_condition = NULL, remove_genes = NULL,
                                  count_layer = NULL, n_perm = 1000, n_bins = 50,
                                  lfc_cut = 0.5, seed = 42, verbose = TRUE) {
  set.seed(seed)
  if (!is(expr, "matrix") && !is(expr, "sparseMatrix")) expr <- as.matrix(expr)
  genes_up <- toupper(rownames(expr))
  n_cells <- ncol(expr)
  stopifnot(length(celltype) == n_cells, length(condition) == n_cells)

  gidx <- match(toupper(gene_set), genes_up)
  gene_matched <- gene_set[!is.na(gidx)]
  gidx <- gidx[!is.na(gidx)]
  if (length(gidx) < 2) stop("基因集在表达矩阵中匹配不足 2 个基因")
  if (verbose && length(gene_set) - length(gene_matched) > 0) {
    message("[WARN] 未匹配基因: ",
            paste(gene_set[is.na(match(toupper(gene_set), genes_up))], collapse = ", "))
  }

  is_my <- celltype %in% myeloid_types
  if (is.null(ref_condition)) {
    ref_idx <- seq_len(n_cells); ref_label <- "ALL"
  } else {
    ref_idx <- which(condition == ref_condition); ref_label <- ref_condition
  }
  if (length(ref_idx) < 20) stop("参照条件细胞数过少")
  ref_my <- ref_idx[is_my[ref_idx]]
  ref_nonmy <- ref_idx[!is_my[ref_idx]]
  if (length(ref_my) < 5 || length(ref_nonmy) < 5) {
    stop("参照条件内髓系/非髓系细胞数不足（各需 >= 5）")
  }
  nm_my <- colnames(expr)[ref_my]
  nm_nonmy <- colnames(expr)[ref_nonmy]
  if (verbose) {
    message(sprintf("[INFO] ref=%s | cells=%d | myeloid=%d | nonmyeloid=%d | genes matched=%d",
                    ref_label, length(ref_idx), length(ref_my), length(ref_nonmy), length(gidx)))
  }

  # ---- 评分函数：在参照条件细胞内对基因 z-score，取每个细胞的基因集均值 ----
  score_cells <- function(g_ids) {
    m <- as.matrix(expr[g_ids, ref_idx, drop = FALSE])
    zm <- t(scale(t(m)))
    zm[is.na(zm)] <- 0
    v <- colMeans(zm)
    names(v) <- colnames(expr)[ref_idx]
    v
  }

  # ---- 1) 观测 ----
  obs_v <- score_cells(gidx)
  obs_my <- mean(obs_v[nm_my]); obs_nonmy <- mean(obs_v[nm_nonmy])
  obs_diff <- obs_my - obs_nonmy
  if (verbose) {
    message(sprintf("[OBS] myeloid=%.4f | nonmyeloid=%.4f | diff=%.4f",
                    obs_my, obs_nonmy, obs_diff))
  }

  gene_mean_ref <- Matrix::rowMeans(expr[, ref_idx, drop = FALSE])
  bins <- cut(rank(gene_mean_ref), breaks = n_bins, labels = FALSE)
  obs_bins <- bins[gidx]
  n_genes <- length(gene_mean_ref)
  excl <- unique(gidx)

  # ---- 2) 表达量匹配的随机基因集零分布 ----
  perm_rand <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    samp <- integer(length(gidx))
    for (j in seq_along(gidx)) {
      b <- obs_bins[j]
      pool <- which(bins == b & !(seq_len(n_genes) %in% excl))
      if (!length(pool)) pool <- which(!(seq_len(n_genes) %in% excl))
      samp[j] <- sample(pool, 1)
    }
    v <- score_cells(unique(samp))
    perm_rand[i] <- mean(v[nm_my]) - mean(v[nm_nonmy])
    if (verbose && i %% 250 == 0) message("[PERM-RAND] ", i, "/", n_perm)
  }
  p_rand <- (sum(perm_rand >= obs_diff) + 1) / (n_perm + 1)

  # ---- 3) 髓系高表达基因零分布（真正的竞争假设）----
  my_mean <- Matrix::rowMeans(expr[, ref_my, drop = FALSE])
  nonmy_mean <- Matrix::rowMeans(expr[, ref_nonmy, drop = FALSE])
  lfc <- log2((my_mean + 0.01) / (nonmy_mean + 0.01))
  myeloid_hi <- which(gene_mean_ref > 0.01 & lfc > lfc_cut)
  perm_myel <- NULL; p_myel <- NA_real_
  if (length(myeloid_hi) >= 20) {
    perm_myel <- numeric(n_perm)
    for (i in seq_len(n_perm)) {
      samp <- integer(length(gidx))
      for (j in seq_along(gidx)) {
        b <- obs_bins[j]
        pool <- myeloid_hi[bins[myeloid_hi] == b]
        if (!length(pool)) pool <- myeloid_hi
        samp[j] <- sample(pool, 1)
      }
      v <- score_cells(unique(samp))
      perm_myel[i] <- mean(v[nm_my]) - mean(v[nm_nonmy])
      if (verbose && i %% 250 == 0) message("[PERM-MYEL] ", i, "/", n_perm)
    }
    p_myel <- (sum(perm_myel >= obs_diff) + 1) / (n_perm + 1)
  }
  if (verbose) {
    message(sprintf("[NULL-RAND] mean=%.4f sd=%.4f | observed=%.4f | p=%.4g",
                    mean(perm_rand), sd(perm_rand), obs_diff, p_rand))
    if (!is.null(perm_myel)) {
      message(sprintf("[NULL-MYEL] mean=%.4f sd=%.4f | observed=%.4f | p=%.4g (pool=%d)",
                      mean(perm_myel), sd(perm_myel), obs_diff, p_myel, length(myeloid_hi)))
    } else {
      message("[NULL-MYEL] 髓系高表达基因池不足 20，跳过")
    }
  }

  # ---- 4) 剔除先天免疫基因后的剩余基因重算 ----
  removal <- NULL
  if (!is.null(remove_genes)) {
    keep_genes <- setdiff(gene_matched, remove_genes)
    g_keep <- match(toupper(keep_genes), genes_up); g_keep <- g_keep[!is.na(g_keep)]
    if (length(g_keep) >= 2) {
      rv <- score_cells(g_keep)
      r_my <- mean(rv[nm_my]); r_nonmy <- mean(rv[nm_nonmy])
      r_p <- tryCatch(as.numeric(wilcox.test(rv[nm_my], rv[nm_nonmy])$p.value),
                      error = function(e) NA_real_)
      removal <- list(genes_kept = keep_genes, n_genes = length(g_keep),
                      myeloid_mean = r_my, nonmyeloid_mean = r_nonmy,
                      diff = r_my - r_nonmy, wilcox_p = r_p)
      if (verbose) {
        message(sprintf("[REMOVAL] kept=%d | diff=%.4f | wilcox_p=%.3g",
                        length(g_keep), r_my - r_nonmy, r_p))
      }
    }
  }

  # ---- 5) 检出率（各基因 × 细胞类型，参照条件内）----
  detected <- if (!is.null(count_layer)) (count_layer > 0) else (expr > 0)
  ct_ref <- factor(celltype[ref_idx])
  det_list <- lapply(gene_matched, function(g) {
    gi <- match(toupper(g), genes_up)
    d <- as.numeric(as.matrix(detected[gi, ref_idx]))
    v <- as.numeric(as.matrix(expr[gi, ref_idx]))
    rows <- lapply(levels(ct_ref), function(ct) {
      ix <- which(ct_ref == ct)
      if (!length(ix)) return(NULL)
      data.frame(gene = g, celltype = ct, n = length(ix),
                 pct_expressing = round(100 * mean(d[ix]), 2),
                 mean_log_expr = round(mean(v[ix]), 4))
    })
    do.call(rbind, Filter(Negate(is.null), rows))
  })
  detection <- do.call(rbind, det_list)

  res <- list(
    observed = list(myeloid_mean = obs_my, nonmyeloid_mean = obs_nonmy,
                    diff = obs_diff, gene_set_matched = gene_matched),
    random_gene_null = list(diffs = perm_rand, mean = mean(perm_rand), sd = sd(perm_rand),
                            p_value = p_rand, n_perm = n_perm),
    myeloid_high_null = list(diffs = perm_myel,
                             mean = if (is.null(perm_myel)) NA_real_ else mean(perm_myel),
                             sd = if (is.null(perm_myel)) NA_real_ else sd(perm_myel),
                             p_value = p_myel, pool_size = length(myeloid_hi),
                             lfc_cut = lfc_cut),
    removal = removal,
    detection = detection,
    meta = list(ref_condition = ref_label, n_ref_cells = length(ref_idx),
                n_myeloid = length(ref_my), n_nonmyeloid = length(ref_nonmy),
                myeloid_types = myeloid_types, seed = seed))
  class(res) <- "moxy_negative_control"
  res
}

#' Seurat 对象的便捷封装：直接从 assay 的 data/counts 层取数后调用
#' moxy_negative_control()。要求对象含 celltype / condition 元数据列。
moxy_run_on_seurat <- function(seurat_obj, gene_set = NULL,
                               myeloid_types = c("microglia", "macrophage"),
                               ref_condition = "HS", remove_genes = NULL,
                               assay = "RNA", n_perm = 1000, ...) {
  suppressPackageStartupMessages(library(Seurat))
  if (is.null(gene_set)) gene_set <- MOXY_GENES
  dat <- GetAssayData(seurat_obj, assay = assay, layer = "data")
  counts <- tryCatch(GetAssayData(seurat_obj, assay = assay, layer = "counts"),
                     error = function(e) NULL)
  moxy_negative_control(expr = dat, celltype = seurat_obj$celltype,
                        condition = seurat_obj$condition,
                        gene_set = gene_set, myeloid_types = myeloid_types,
                        ref_condition = ref_condition, remove_genes = remove_genes,
                        count_layer = counts, n_perm = n_perm, ...)
}

#' 预先注册的决策规则：把五项负对照压缩成一个结论标签。
#' 判定顺序（先排除最基础的情况）：
#'   1. 随机基因零分布 p >= alpha  -> "no_enrichment"（评分无目标细胞类型富集）
#'   2. 髓系高表达零分布 p >= alpha -> "tautology_risk"（任何髓系高表达基因集都能复现）
#'   3. 剔除后信号保留（diff > 0 且 wilcox p < alpha）-> "robust_signal"
#'      否则 -> "immune_dependent"（富集存在但依赖被剔除的先天免疫基因）
#' @param res moxy_negative_control() 的返回值
#' @param alpha 显著性阈值
moxy_interpret <- function(res, alpha = 0.05) {
  p_rand <- res$random_gene_null$p_value
  p_myel <- res$myeloid_high_null$p_value
  removal <- res$removal

  if (!is.na(p_rand) && p_rand >= alpha) {
    verdict <- "no_enrichment"
    detail <- sprintf("随机基因零分布不显著 (p=%.3g)：评分未显示目标细胞类型富集", p_rand)
  } else if (is.na(p_myel)) {
    verdict <- "unclassified"
    detail <- "髓系高表达零分布不可计算（基因池不足），无法完成决定性判定"
  } else if (p_myel >= alpha) {
    verdict <- "tautology_risk"
    detail <- sprintf("评分差异与髓系高表达基因零分布不可区分 (p=%.3g)：任何髓系高表达基因集均可复现",
                      p_myel)
  } else if (!is.null(removal) && removal$diff > 0 &&
             !is.na(removal$wilcox_p) && removal$wilcox_p < alpha) {
    verdict <- "robust_signal"
    detail <- sprintf("评分差异超出髓系高表达零分布 (p=%.3g)，且剔除先天免疫基因后信号保留 (wilcox p=%.3g)",
                      p_myel, removal$wilcox_p)
  } else {
    verdict <- "immune_dependent"
    detail <- sprintf("评分差异超出髓系高表达零分布 (p=%.3g)，但剔除先天免疫基因后信号不保留：结论依赖免疫基因",
                      p_myel)
  }
  list(verdict = verdict, detail = detail, alpha = alpha)
}

#' 带已知 ground truth 的合成单细胞数据生成器。
#' 表达 = 基因基线 + 细胞类型基因效应 + 髓系 log2FC 效应，计数为负二项，
#' 再做 log-CPM 得到"expr"层。myeloid_log2FC 是构造的真实值，可直接与
#' 框架输出对照。
#'
#' @param gene_names 基因名向量
#' @param celltype 每个细胞的细胞类型
#' @param condition 每个细胞的条件
#' @param myeloid_types 髓系细胞类型
#' @param gene_lfc 命名数值向量：各基因的髓系 vs 非髓系 log2FC；未列出的基因取
#'   rnorm(0, 0.2) 弱噪声
#' @param seed 随机种子
#' @param base_mean / base_sd 基因基线表达的均值/标准差（log2 尺度）
#' @param ct_gene_sd 细胞类型特异基因效应的标准差
#' @param nb_size 负二项离散参数
#' @return list(expr = log-CPM 矩阵, counts = 计数矩阵,
#'   ground_truth = 各基因真实 myeloid_log2FC)
simulate_sc_expression <- function(gene_names, celltype, condition, myeloid_types,
                                   gene_lfc = NULL, seed = 42,
                                   base_mean = 2.0, base_sd = 1.2,
                                   ct_gene_sd = 0.4, nb_size = 2) {
  set.seed(seed)
  G <- length(gene_names); C <- length(celltype)
  is_my <- celltype %in% myeloid_types
  ct_levels <- unique(celltype)

  base <- rnorm(G, base_mean, base_sd)
  ct_gene_eff <- matrix(rnorm(G * length(ct_levels), 0, ct_gene_sd),
                        nrow = G, dimnames = list(gene_names, ct_levels))

  lfc_vec <- rep(0, G); names(lfc_vec) <- gene_names
  if (!is.null(gene_lfc)) {
    stopifnot(all(names(gene_lfc) %in% gene_names))
    lfc_vec[names(gene_lfc)] <- as.numeric(gene_lfc)
  }
  noise_ix <- setdiff(gene_names, names(gene_lfc))
  if (length(noise_ix)) lfc_vec[noise_ix] <- rnorm(length(noise_ix), 0, 0.2)

  lin <- matrix(0, G, C)
  for (j in seq_len(C)) {
    lin[, j] <- base + ct_gene_eff[, celltype[j]] + if (is_my[j]) lfc_vec else 0
  }
  mu <- 2^lin
  counts <- matrix(0, G, C)
  counts[] <- rnbinom(G * C, mu = mu, size = nb_size)
  rownames(counts) <- gene_names
  colnames(counts) <- paste0("cell", seq_len(C))

  # log-CPM（与 Seurat log-normalized 口径一致：log2(CPM + 1)，不加 prior.count，
  # 避免小计数矩阵下先验计数占比过大、压缩 fold-change 动态范围）
  lib <- colSums(counts)
  expr <- log2(counts / rep(lib, each = G) * 1e4 + 1)
  list(expr = expr, counts = counts,
       ground_truth = data.frame(gene = gene_names, myeloid_log2FC = lfc_vec))
}
