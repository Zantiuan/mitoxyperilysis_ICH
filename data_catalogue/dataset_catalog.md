# ICH/TBI 公开数据集清单（mitoxyperilysis 项目）

> 核实日期：2026-12-11
> 核实方式：NCBI GEO `esummary` 接口 + 各 GSE 官方 `series_matrix` 的 `!Sample_*` 行逐样本解析。
> 机器可读明细：`docs/geo_catalog_verified.tsv`（逐样本标题、来源、特征、物种、平台）。
> 说明：本清单只涉及公开转录组数据，不涉及动物实验或新增临床数据收集。

## 一、Bulk 转录组（用于评分、差异分析、跨队列验证）

| GSE | 物种 | 组织/细胞 | 样本量 | 实际分组（已核实） | 用途 |
|---|---|---|---|---|---|
| **GSE288102** | 大鼠 | 纹状体 | 9 | Sham 3 / ICH 3 / 艾地苯醌-右旋冰片(EDB)治疗 3 | 主队列；ICH vs Sham，治疗组做参照 |
| **GSE266602** | 小鼠 | 分选小胶质细胞 | 27 | SPF-ICH Day3/Day7 各 3、GF-ICH Day3/Day7 各 3、ABX-ICH Day3/Day7 各 3；对应 SPF/GF/ABX Sham Day7 各 3 | 效应细胞最对口；可做 ICH vs Sham 及菌群干预维度 |
| **GSE228222** | 小鼠 | 脑组织 | 9 | WT sham 3 / WT ICH 3 / ICH+PTE 治疗 3 | 独立队列；治疗组做干预参照 |
| **GSE290311** | 小鼠 | 脑组织（出血侧） | 9 | control 3 / experimental(ICH) 3 / intervention(miR-124 纳米材料治疗) 3 | 胶原酶 ICH 模型；独立验证队列 |
| **GSE149317** | 大鼠 | 脑组织 | 12 | 损伤同侧 Ipsi13/Ipsi21 共 6 / 对侧 Cont13/Cont21 共 6 | 同侧 vs 对侧；注意月龄分层 |
| GSE163256 | 人 | CD14+ 单核/巨噬细胞（血肿 vs 外周血） | **399**（非此前所写 15） | 同一患者多天、血肿与血液配对，纵向追踪 | 人源髓系细胞；做"区室/时间动态"分析，不适合简单 ICH-vs-对照 |
| GSE162526 | 小鼠 | BV2 小胶质细胞 | 12 | PU.1 敲低 3 + 对照 3；PU.1 过表达 3 + 对照 3 | 干实验"干预敏感性"参照，非 ICH 模型 |

## 二、单细胞 / 单核（用于细胞分群、每细胞评分、CellChat）

| GSE | 物种 | 组织 | 样本量 | 实际分组（已核实） | 备注 |
|---|---|---|---|---|---|
| **GSE266873** | 人 | 血肿周边水肿组织（手术切除） | 9 | ICH 后 2h/3h/12h/26h/28h/32h 多时间点，每时间点 3 例 | J Neuroinflammation 2024；无独立对照组，按时间动态分析 |
| **GSE333172** | 人 | 血肿 + 外周血（配对） | 20（10 例患者 × 血/血肿） | 10 例患者配对 Blood vs Hematoma | 2026 年；TNF 驱动的髓系时间图谱，与 TLR/TNF 轴高度相关 |
| **GSE167593** | 小鼠 | 脑（纹状体） | 3 | control 1 / 缺血性卒中 IS 1 / 出血性卒中 HS 1 | 仅 1 例/组，作为小鼠 ICH 方向的探索性证据 |
| **GSE277487** | 小鼠 | 皮层（snRNA-seq） | 12 | control 3 / CCI 后 6h 3 / 2d 3 / 4d 3 | TBI 主推单核数据；多时间点，适合动态分析 |
| **GSE175430** | 小鼠 | TBI 后 d4 同侧脑白细胞 | 11 | WT TBI 3 / CCR2-KO TBI 3 / WT normal 3 / CCR2-KO normal 2 | 髓系细胞（微胶质/单核巨噬）重点队列 |
| **GSE129927** | 小鼠 | 脑髓系细胞 | 13 | CCI 同侧 4 / CCI 对侧 4 / sham 对侧 3 / sham 同侧 2（d4） | CCR2 依赖巨噬细胞经典图谱 |
| GSE327284 | 小鼠 | 脑 | 2 | CCI 3d / CCI 28d（各 1） | 样本量过小，仅作时间极端点参照 |
| GSE300113 | 小鼠 | 脑血管细胞 | 59 | 混合队列：AD 模型（NLGF/Tg350/WT 多月龄）+ TBI 3d/7d 与 Sham 若干 | 仅 TBI 子集可用；不可整套当作 TBI 队列 |
| ~~GSE318960~~ | 小鼠 | 脑血管 | 6 | WT vs ArcSwe（AD 模型） | **不是 TBI 数据，已从清单剔除** |

## 三、推荐组合

1. **首发主分析（ICH）**：bulk = GSE288102 + GSE228222（ Sham vs ICH）+ GSE266602（小胶质细胞）；
   单细胞 = GSE266873（人）+ GSE167593（鼠，探索性）。
2. **人源机制补强**：GSE333172（血肿 vs 血液配对）与 GSE163256（399 例纵向）用于"髓系细胞 moxy 评分与区室/时间"分析。
3. **TBI 平行复现**：单细胞 = GSE277487（主）+ GSE175430/GSE129927（髓系验证）；bulk 子集从 GSE300113 中提取 TBI vs Sham。
4. **分组口径**：以 `docs/geo_catalog_verified.tsv` 为准；`00_config.R` 的 `infer_group()` 已按上述标签定制，治疗组（EDB/PTE/miR-124/intervention）单列为 Treatment，不混入损伤组。

## 四、已知限制

- 单细胞数据集中，GEO 的 series matrix 通常只含样本注释；真正的 count 矩阵在 supplementary files（10x h5 或 matrix.mtx）。运行 `05_singlecell.R` 前需下载并解压到 `data/raw/sc/{GSE}/`。
- GSE167593 每组仅 1 例，不能做统计推断，仅作定性参照。
- 人源 GSE266873 无对照，采用时间动态而非病例-对照设计。
- ssGSEA 评分基于 12 基因集；跨物种（人/鼠/大鼠）基因符号大小写不同，`map_symbols()` 与 `match_gene_case()` 已做不区分大小写匹配。
