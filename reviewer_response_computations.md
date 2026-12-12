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

---

# SECOND ROUND — full point-by-point response (2026-12-12)

A critical appraisal argued the title was contradicted by the data and demanded further computation. All seven required items were addressed. New script `24_reviewer_extra_checks.R` (computation) and `25_reviewer_extra_figures.R` (figures); all outputs in `results/stratified/` and `results/figures_submission/`.

## Item 1 (core) — title contradicted by results: ACCEPTED, paper reframed

The appraisal is correct. A score built from 12 genes of which 7 are canonical innate-immune/myeloid markers cannot yield a novel finding when it comes out highest in myeloid cells; the removal experiment had already shown this. The manuscript was therefore reframed from a positive mechanism claim to a **negative-control / methodological caution**:
- Old title: "…is concentrated in myeloid cells: a stratified single-cell analysis"
- New title: "**A pathway-derived scoring signature is dominated by its innate-immune components: reinterpreting mitoxyperilysis scoring in a murine intracerebral hemorrhage single-cell dataset**"
- Abstract, Highlights, Results 3.2, Discussion and Conclusions all rewritten to state that the score measures innate immune activation, not mitochondrial membrane lysis. No overclaim remains.

## Item 2 — wrong null hypothesis: ACCEPTED, correct null computed; result is decisive

Added the missing competitive null: 1,000 expression-matched random 12-gene sets drawn **only from myeloid-highly-expressed genes** (myeloid/non-myeloid log2FC > 0.5; pool n=2,347 genes), `myeloid_high_null_distribution.csv`:

- Observed HS myeloid−non-myeloid difference = **0.4375**
- Myeloid-gene null mean = **0.5855**, SD = 0.0967 (95% of null ≈ 0.397–0.774)
- **p = 0.9351**

The observed enrichment is *smaller* than what generic myeloid-expressed genes produce. The reviewer's prediction ("null will give 0.3–0.4, so p will not be significant") is confirmed, and in fact the null is even higher than expected. The whole-transcriptome expression-matched null (mean −0.038, p=0.000999) only excludes "any gene set", not "any myeloid gene set". **Evidence order reversed** in the abstract: removal experiment (the strong test) now precedes both permutation tests, and the myeloid-gene null is named as the appropriate benchmark. New Fig. 2C visualizes this null (`Fig2C_myeloid_null.*`).

## Item 3 — pseudo-replicated p<2.2e-16: ACCEPTED, removed

With one animal and 9,236 cells, cell-level Wilcoxon p-values are uninformative. All three occurrences (Abstract, Highlights, Results 3.2) were deleted and replaced by effect sizes only (0.321 vs −0.116; per-cell-type means retained). Section 2.6 now explicitly de-emphasizes p-values in favour of effect sizes.

## Item 4 — missing detection-rate control for the 5-gene score: ACCEPTED, computed

`gene_detection_by_celltype_HS.csv` and `gene_detection_overall_HS.csv` (HS cells, % expressing and mean log expression):

| gene | group | % HS cells expressing | mean log expr |
|---|---|---|---|
| RHOA | core_5 | 86.55 | 1.628 |
| BAX | core_5 | 51.18 | 0.584 |
| RICTOR | core_5 | 23.43 | 0.234 |
| BAK1 | core_5 | 7.31 | 0.060 |
| BID | core_5 | 4.27 | 0.039 |
| TNFRSF1A | immune_7 | 22.31 | 0.246 |
| MYD88 | immune_7 | 15.40 | 0.155 |

Interpretation: the two well-detected core genes (RHOA, BAX) are broadly expressed across all cell types (RHOA 76–90% in every type; BAX 37–61%), whereas three core genes (BAK1, BID, RICTOR) are detected in <25% of cells, and RICTOR is actually detected *more* in OPC/endothelial cells than myeloid cells. Both competing explanations therefore have support, and neither can be excluded: the 5-gene score is dominated by two broadly expressed genes plus three weakly detected genes. **Core conclusion downgraded accordingly** — the manuscript now makes *no* claim about the cell-type distribution of the membrane-lysis program itself, stating only that the 12-gene signal is attributable to its innate-immune components. Detection heatmap saved as `FigS_detection_heatmap.*`.

## Item 5 — communication CI and p-value: ACCEPTED

Section 2.4 and Results 3.3 now state that p=0.0099 = 1/101 is **the minimum attainable with 100 permutations** and is reported as the design floor, not a precise probability; that the bootstrap CI (0.004800–0.004817) resamples cells from one animal and therefore reflects **cell-level precision only**, not biological uncertainty; and that with one animal per condition animal-level variance is not estimable. The result is explicitly framed as descriptive.

## Item 6 — condition identity: ACCEPTED, two additional independent validations

`24_reviewer_extra_checks.R` adds, beyond the original Hbb-bs check (`condition_mapping_verification.csv`):
1. **GEO metadata order**: GSM5111158/59/60 = control/IS/HS, matching barcode suffixes 1/2/3 (`geo_catalog_verified.tsv`).
2. **Multi-gene marker panels** (`condition_validation_panels.csv`): erythrocyte/heme genes highest in HS (Hbb-bs 0.207 vs 0.053 IS / 0.089 control; Hba-a1 0.079 vs 0.015/0.029; Alas2 0.002 vs 0.000/0.000); hypoxia genes highest in IS (Hif1a 0.717 vs 0.317 HS / 0.649 control; Ldha 0.756 vs 0.652/0.693).
3. **Cell-type composition** (`celltype_proportion_by_condition.csv`): the three conditions are biologically distinct libraries — endothelial 16.2% in HS vs 0.1–0.2% in control/IS; microglia 23.8% in HS vs 40.1–44.9% elsewhere; Unknown 0.8% in HS vs 17.8%/16.6% elsewhere.
Methods §2.1 and the Discussion limitation now state these, while conceding the mapping remains an inference from deposited data rather than an explicit label.

## Item 7 — housekeeping: ACCEPTED

Entire "Editorial notes" section (former lines 229–236, with status text, script paths and submission strategy) deleted from the manuscript. Former §3.1 "A single-cell atlas of the murine ICH brain" renamed "Cell-type composition of the condition-stratified single-cell data" to match the HS-subset content.

## Novelty statement

The contribution is now explicitly a **falsification + methodological caution**: a pathway score containing cell-type marker genes is shown, with matched negative controls, to report immune activation rather than the pathway. Value remains a single-dataset case report; the Discussion proposes applying the same gene-removal + myeloid-gene-null framework to other published ICH/stroke scores to convert it into a general methodological conclusion. Wet-lab validation (TLR4/Iba1 immunofluorescence) is discussed as a future step and deliberately not added now, per the author's decision.

## Revised bottom line

The title now matches the data. All p<2.2e-16 removed. Two new negative controls (gene removal + myeloid-gene null) plus a detection-rate control support the reframed conclusion. Communication claims are bounded by permutation design and single-animal limits. Condition identity has three independent lines of support. Suitable for IBRO Neuroscience Reports as a descriptive/methodological caution; not a mechanism paper.
