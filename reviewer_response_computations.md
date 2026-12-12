# Reviewer-driven reanalysis: complete computational record

Date: 2026-12-12. All values recomputed from source objects; scripts `20_`–`23_` in `00_scripts/`, outputs in `results/stratified/`.

## Critical decision: is the result real in the hemorrhagic-only group? YES — and stronger

GSE167593 has three conditions (control / ischemic / hemorrhagic), one animal each. The original Seurat object had **no condition field**; condition was recovered from the 10x barcode suffix (`-1`=control, `-2`=IS, `-3`=HS), validated biologically: hemoglobin genes (Hbb-bs 0.207 in HS vs 0.053 IS / 0.089 control; Hba-a1 0.079 vs 0.015/0.029) are specifically elevated in the HS myeloid cells, confirming the mapping.

After QC: control 9,447 / IS 14,256 / HS 9,236 cells. Scores were recomputed **within each condition** (independent z-scoring), avoiding cross-condition scale contamination. Global vs stratified score correlation = 0.996 (robust).

Mean score by cell type (within-condition z):

| cell type | HS (hemorrhagic only) | IS | control |
|---|---|---|---|
| macrophage | **0.338** | 0.364 | 0.388 |
| microglia | **0.320** | 0.149 | 0.134 |
| endothelial | 0.020 | −0.009 | −0.038 |
| oligodendrocyte | −0.154 | −0.153 | −0.139 |
| neuron | −0.169 | −0.175 | −0.186 |
| astrocyte | −0.198 | −0.225 | −0.242 |

Myeloid vs non-myeloid (Wilcoxon): HS 0.321 vs −0.116, IS 0.159 vs −0.140, control 0.160 vs −0.130, all p<2.2e-16. **The myeloid enrichment holds, and is ~2× stronger in the hemorrhagic group than in control/IS** — a finding the pooled analysis masked. Conclusion: the paper is worth continuing.

## Reviewer point 2 — "myeloid enrichment is tautological": partially confirmed, must be honest

Three negative controls (`21_negative_controls.R`):

1. **Expression-matched random 12-gene permutation (1000×)**: observed HS myeloid−nonmyeloid difference = 0.4375; null mean −0.038, sd 0.122; **p = 0.000999**. The enrichment is not attributable to random gene sets of similar abundance. PASS.
2. **Remove myeloid/innate markers** (drop TLR2/4/7/8, MYD88, TNFRSF1A/B; keep BAK1/BAX/BID/RHOA/RICTOR): HS myeloid mean = 0.006 vs nonmyeloid −0.002 (p=0.00082, but effect ~50× smaller). By cell type the "pure" 5-gene core ranks OPC (0.150) and endothelial (0.134) ABOVE microglia (0.009) and macrophage (−0.014). **The strong signal is driven largely by the innate-immune genes in the signature** — exactly the reviewer's concern. Must be stated as a limitation; the score is an immune-coupled program score, not a clean mitochondrial-lysis score.
3. **Non-myeloid distribution within HS**: endothelial 0.020, OPC −0.058, pericyte −0.108, oligodendrocyte −0.154, neuron −0.169, astrocyte −0.198; no non-myeloid population approaches the myeloid 0.32. PASS.

## Reviewer point 3 — "53 vs 18 is not a result": the direction survives a fair test

Full CellChat is ~60–70 s per run even at 300 cells, so 200 permutations were infeasible. Instead, within HS myeloid cells only (n=2,451), High/Low split at median (1,226/1,225), a ligand–receptor expression-product communication-potential proxy (821 usable mouse LR pairs) was permuted 100× (`22_cellchat_permutation.R`):

- Equal-n (1,225/group) observed High−Low difference = 0.004806; bootstrap 95% CI [0.004800, 0.004817] (excludes 0).
- Label permutation: null mean 0.000075, sd 0.000327; **p = 0.0099**.

The High/Low communication difference is not an artifact of unequal cell numbers. Caveat: this is an LR-expression proxy, not a re-run of full CellChat; state this explicitly and retain the original CellChat network as descriptive.

## Reviewer point 4 — "bulk looks strong but is weak": CONFIRMED — must report all five cohorts

Unified on ssGSEA only (the implementation already used ssGSEA; the manuscript text wrongly said "GSVA or z-score averaging" — a text/implementation mismatch now corrected). Pearson r with 95% Fisher CI (`23_bulk_scatter_ci.R`):

| cohort | n | MACROPHAGE r [95% CI] | MICROGLIA r [95% CI] | OXID r | LYSIS r |
|---|---|---|---|---|---|
| GSE288102 | 6 | 0.981 [0.835, 0.998] | 0.958 [0.656, 0.996] | 0.942 | 0.988 |
| GSE266602 | **27** | **0.007 [−0.374, 0.386]** | **0.257 [−0.136, 0.580]** | 0.619 | 0.534 |
| GSE149317 | 12 | 0.967 [0.885, 0.991] | 0.952 [0.834, 0.987] | 0.927 | 0.965 |
| GSE290311 | 6 | NA (gene missing) | 0.994 [0.945, 0.999] | 0.802 | −0.421 |
| GSE228222 | 6 | 0.988 [0.889, 0.999] | 0.973 [0.766, 0.997] | 0.992 | 0.980 |

Key: the **largest cohort (n=27) shows NO macrophage/microglia correlation** (r=0.007/0.257); the r≈0.97–0.99 values come from n=6 cohorts with very wide CIs. This is consistent with collinearity among the same genes and small-sample instability. The claim "correlates strongly in two largest cohorts" in the original abstract is **not supported** and must be removed.

## Other hard checks

- All five bulk accessions verified via NCBI GDS as real ICH bulk RNA-seq (mouse/rat, collagenase or autologous blood models); see `docs/bulk_cohort_verification.md`. GEO IDs are correct.
- Zenodo DOI 10.5281/zenodo.25108075 verified live and publicly accessible (record 25108075, revision 4, creator Yongjie Zou).
- Mouse sex: GSE167593 metadata states strain C56BL6, age 10 weeks; **sex not reported in the GEO metadata**. Must be stated as "not reported" in methods, not invented.

## Bottom line for the editor

The core single-cell observation (myeloid enrichment of the score) is real, survives stratification to hemorrhagic-only cells, and survives an expression-matched permutation test. However: (i) the signal is substantially driven by the innate-immune genes in the 12-gene set, (ii) the communication result needs the permutation framing, and (iii) the bulk "validation" does not hold in the largest cohort. The honest framing is a **descriptive, hypothesis-generating single-cell resource with a stratified primary analysis**, targeted at IBRO Neuroscience Reports / Brain Research / Journal of Neuroimmunology — not a mechanism paper and not BBI/J Neuroinflammation without wet-lab validation.
