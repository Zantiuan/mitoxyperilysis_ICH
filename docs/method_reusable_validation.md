# 可复用负对照框架：合成数据验证报告

日期：2026-12-12
脚本：`00_scripts/method_reusable.R`（框架函数）、`00_scripts/26_method_validation_synthetic.R`（验证）
结果目录：`results/method_validation/`

## 1. 目标

把此前针对 GSE167593 单数据集、手写在 `21_negative_controls.R` / `24_reviewer_extra_checks.R`
里的负对照逻辑，抽象成可跨数据集调用的通用框架 `moxy_negative_control()`，并在应用到
真实第二数据集之前，先用**已知 ground truth 的合成数据**验证框架的判别能力，避免把
框架自身的缺陷带入跨数据集结论。

## 2. 框架接口

```r
moxy_negative_control(
  expr, celltype, condition, gene_set, myeloid_types,
  ref_condition = NULL,   # z-score 的参照条件（NULL = 全部细胞）
  remove_genes = NULL,    # 剔除实验要移除的基因（如先天免疫基因）
  count_layer = NULL,     # 计数层（检出率判定 counts>0）
  n_perm = 1000, n_bins = 50, lfc_cut = 0.5, seed = 42, verbose = TRUE
)
```

返回五项负对照：

| 项 | 内容 |
|---|---|
| observed | 观测评分：参照条件内 z-score，髓系 vs 非髓系均值差 |
| random_gene_null | 表达量匹配的随机基因集置换检验（1000 次） |
| myeloid_high_null | 髓系高表达基因零分布（真正的竞争假设，1000 次） |
| removal | 剔除先天免疫基因后的剩余基因重算（Wilcoxon） |
| detection | 各基因 × 细胞类型的检出率 |

配套：
- `moxy_interpret()`：预先注册的决策规则，把五项负对照压缩为结论标签
  （`no_enrichment` / `tautology_risk` / `robust_signal` / `immune_dependent` / `unclassified`）。
- `moxy_run_on_seurat()`：Seurat 对象便捷封装。
- `simulate_sc_expression()`：带已知 ground truth 的合成数据生成器。

## 3. 合成数据设计（ground truth 由构造给出）

- 8000 基因 × 730 细胞；6 种细胞类型（髓系 200：microglia 120 + macrophage 80；
  非髓系 530：astrocyte/neuron/OPC/endothelial）。
- 表达 = 基因基线 + 细胞类型基因效应 + 髓系 log2FC 效应，负二项计数，log-CPM。
- 背景中设 600 个"弱髓系高表达"基因（log2FC ~ U(0.55, 1.1)），构成髓系高表达基因池，
  使 myeloid_high_null 可计算（真实数据中池大小 ~数百，符合）。

三种情形：

| 情形 | 构造 | 期望判定 |
|---|---|---|
| A tautology | 12 目标基因与背景弱髓系高基因**同分布**（log2FC ~ U(0.55,1.1)） | tautology_risk |
| B robust | 7 免疫基因 log2FC=1.5，5 核心基因 log2FC=2.2（显著超出背景） | robust_signal |
| C noise | 12 目标基因无髓系偏好（log2FC ~ N(0, 0.25)） | no_enrichment |

## 4. 验证结果（3/3 通过）

| 情形 | 期望 | 判定 | 通过 | observed_diff | p_random | p_myeloid_high | removal_wilcox_p |
|---|---|---|---|---|---|---|---|
| A tautology | tautology_risk | tautology_risk | ✅ | 0.772 | 0.001 | **0.958** | 1.5e-26 |
| B robust | robust_signal | robust_signal | ✅ | 1.311 | 0.001 | **0.001** | 8.6e-58 |
| C noise | no_enrichment | no_enrichment | ✅ | 0.013 | 0.397 | 1.000 | 0.002 |

关键判别点（髓系高表达零分布 p_myeloid_high）：
- **情形 A**：观测差异 0.772 与髓系高表达零分布（均值 0.843 ± 0.044）不可区分，p=0.958
  → 正确标记为 tautology_risk：任何髓系高表达基因集都能复现该富集。
- **情形 B**：观测差异 1.311 显著超出零分布（均值 0.929），p=0.001，且剔除先天免疫基因后
  5 核心基因信号保留（wilcox p=8.6e-58）→ 正确标记为 robust_signal。
- **情形 C**：观测差异 0.013，随机基因零分布不显著（p=0.397）→ 正确标记为 no_enrichment。

## 5. 调试过程中修复的两个问题

1. **`as.numeric(gene_lfc)[names(gene_lfc)]` 产生全 NA**：`as.numeric()` 剥离名字后按字符名
   索引全部落空。改为 `lfc_vec[names(gene_lfc)] <- as.numeric(gene_lfc)`（按位置赋值）。
2. **`edgeR::cpm(prior.count=1)` 压缩 fold-change**：对小计数矩阵（均值 ~6、文库 ~48000），
   先验计数 1 占比过大，把零计数基因抬到 log-CPM ~9.5，导致 lfc 严重衰减（真值 1.2 算出 ~0.2）、
   髓系高表达基因池塌缩为 0。改用与 Seurat 口径一致的 `log2(CPM + 1)`（不加 prior.count）后
   动态范围恢复，池大小恢复至 ~530–547。

## 6. 结论

框架在合成数据上能正确区分 tautology / robust_signal / no_enrichment 三种情形，
决策规则稳定，可安全应用于真实第二数据集的重跑（任务 B / A+B）。
