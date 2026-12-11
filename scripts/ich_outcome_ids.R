# ============================================================
# ich_outcome_ids.R -- OpenGWAS 脑出血/卒中结局 ID 候选清单
# 数据来源：TwoSampleMR::available_outcomes() 于 2026-12-11 实测
# 全部 ID 均通过 ieugwasr::gwasinfo() 验证存在，token 已配置可用。
# ============================================================

# 首选 ICH 结局（欧洲人群，Sakaue 2021 / Nat Genet, PMID 34594039）
# 1935 cases / 471578 controls，24,191,284 SNP，sample_size 473513
ICH_PRIMARY <- "ebi-a-GCST90018870"

# 备选 / 敏感性分析结局
ICH_OUTCOME_CANDIDATES <- list(
  # --- 主分析 ICH ---
  ebi_a_GCST90018870 = list(
    id = "ebi-a-GCST90018870", trait = "Intracerebral hemorrhage",
    population = "European", ncase = 1935, ncontrol = 471578,
    nsnp = 24191284, year = 2021, pmid = 34594039,
    note = "首选；欧洲人群大样本 ICH，Sakaue 2021"),
  # --- 东亚人群 ICH（可用于族群敏感性分析）---
  ebi_a_GCST90018650 = list(
    id = "ebi-a-GCST90018650", trait = "Intracerebral hemorrhage (East Asian)",
    population = "East Asian", ncase = 1456, ncontrol = 152022,
    nsnp = 12450836, year = 2021, pmid = 34594039,
    note = "东亚人群 ICH；可做族群敏感性分析"),
  # --- FinnGen ICH（ replication）---
  finn_b_I9_ICH = list(
    id = "finn-b-I9_ICH", trait = "Intracerebral hemorrhage (FinnGen)",
    population = "European", ncase = 1687, ncontrol = 201146,
    nsnp = 16380393, year = 2021,
    note = "FinnGen R12 ICH，可用于 replication"),
  finn_b_I9_ICH_EXNONE = list(
    id = "finn-b-I9_ICH_EXNONE", trait = "Intracerebral hemorrhage (no controls excluded)",
    population = "European", ncase = 1687, ncontrol = 217105,
    nsnp = 16380393, year = 2021,
    note = "FinnGen ICH 宽松对照定义，敏感性分析"),
  # --- 缺血性卒中（阴性对照结局）---
  ebi_a_GCST90018864 = list(
    id = "ebi-a-GCST90018864", trait = "Ischemic stroke",
    population = "European", ncase = 11929, ncontrol = 472192,
    nsnp = 24174314, year = 2021, pmid = 34594039,
    note = "缺血性卒中，作为 ICH 的阴性对照/特异性比较"),
  # --- 泛卒中（补充）---
  ebi_a_GCST90038613 = list(
    id = "ebi-a-GCST90038613", trait = "Stroke",
    population = "NA", ncase = 6925, ncontrol = 477673,
    nsnp = 9587836, year = 2021, pmid = 33959723,
    note = "泛卒中，补充分析")
)

# 便捷查询函数：返回可做 MR 主分析的 ICH ID 向量
ich_ids <- function() vapply(ICH_OUTCOME_CANDIDATES, function(x) x$id, character(1))

# 打印可读清单
print_ich_ids <- function() {
  d <- do.call(rbind, lapply(ICH_OUTCOME_CANDIDATES, function(x)
    data.frame(id = x$id, trait = x$trait, population = x$population,
               ncase = x$ncase, ncontrol = x$ncontrol, nsnp = x$nsnp,
               note = x$note, stringsAsFactors = FALSE)))
  rownames(d) <- NULL
  print(d, row.names = FALSE)
}
