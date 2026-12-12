# Mitoxyperilysis scoring in murine intracerebral hemorrhage

Analysis code and figures for the manuscript *"A pathway-derived scoring signature is dominated by its innate-immune components: reinterpreting mitoxyperilysis scoring in a murine intracerebral hemorrhage single-cell dataset"* (IBRO Neuroscience Reports, submitted).

> **Interpretation note (revised).** The 12-gene score is highest in myeloid cells after hemorrhage, but this enrichment is **not** evidence that mitoxyperilysis is myeloid-specific. Removing the seven innate-immune genes abolishes the myeloid advantage, and an expression-matched null built from myeloid-highly-expressed genes fully accounts for the observed difference. The score therefore reports innate immune activation rather than mitochondrial membrane lysis in this dataset. See `reviewer_response_computations.md` and `docs/manuscript_IBRO_revised.md`.

This repository contains only **analysis scripts, curated gene sets, figure exports and data catalogues**. No raw or processed expression data are distributed here; all data are publicly available from GEO (accessions below). The study uses public data only and involves no new animal or human experiments.

## Contents

```
.
├── scripts/              # R analysis pipeline (00–19) + Python catalogue helper
│   ├── 00_config.R       # global config; defines paths and gene sets
│   ├── gene_sets.R       # standalone copy of all gene sets/signatures
│   ├── 05_singlecell.R   # QC, clustering, annotation, mitoxyperilysis scoring
│   ├── 05b_cellchat.R    # CellChat communication (High vs Low score)
│   ├── 18_article_figures.R          # article figures (working versions)
│   ├── 19_article_figures_submission.R  # submission-grade figures (PDF/TIFF/PNG)
│   └── ...               # bulk, MR, validation and robustness scripts
├── figures/              # submission figures, 3 formats each (PDF/TIFF/PNG)
│   ├── Fig2C_myeloid_null.*    # myeloid-gene null distribution (negative control)
│   └── FigS_detection_heatmap.*# per-gene detection rate by cell type
├── results_stratified/   # stratified stats, negative controls, permutation nulls, CIs
├── reviewer_response_computations.md  # point-by-point reviewer reanalysis record
├── docs/manuscript_IBRO_revised.md    # revised manuscript (text)
├── data_catalogue/       # verified GEO dataset catalogue (MD + machine-readable TSV)
├── LICENSE
└── CITATION.cff
```

## Negative-control analyses (revised manuscript)

Scripts `20_`–`25_` implement the stratified and negative-control reanalysis:
- `20_condition_stratified.R` — condition (control/IS/HS) recovered from barcode suffix, within-condition z-scoring, HS-only primary analysis.
- `21_negative_controls.R` — expression-matched random-gene permutation; removal of the 7 innate-immune genes; non-myeloid distributions.
- `22_cellchat_permutation.R` — equal-cell-number bootstrap + label permutation of the LR-expression proxy.
- `23_bulk_scatter_ci.R` — five bulk cohorts, Pearson r with Fisher 95% CI.
- `24_reviewer_extra_checks.R` — gene detection rates, the myeloid-gene null distribution (the decisive control), and independent validation of the condition mapping.
- `25_reviewer_extra_figures.R` — Figs 2C and S (detection heatmap).

Key result: the myeloid–non-myeloid score difference (observed 0.438) is **smaller** than the mean of 1,000 expression-matched myeloid-gene sets (0.586 ± 0.097; empirical p = 0.935). All numerical details are in `reviewer_response_computations.md`.

## Gene sets

The 12-gene mitoxyperilysis signature and all marker panels are defined in `scripts/gene_sets.R` (and mirrored in `scripts/00_config.R`). Source: Wang et al., *Cell* 2025 (DOI 10.1016/j.cell.2025.11.002). Note that the source paper uses "mitoxyperiosis" for the oxidative membrane-damage stage and "mitoxyperilysis" for terminal lysis; our score integrates both stages.

## Data sources (GEO accessions)

Single cell: **GSE167593**. Bulk validation: **GSE149317, GSE228222, GSE266602, GSE288102, GSE290311**. See `data_catalogue/dataset_catalog.md` and `geo_catalog_verified.tsv` for sample sizes and verified group assignments.

## Reproduction

1. Install R 4.3.x and the packages listed at the top of `scripts/00_config.R` (CRAN + Bioconductor).
2. Run scripts from the repository root (or from `scripts/`). Path detection is automatic: `00_config.R` finds the repo root by locating `README.md`, so no hard-coded paths need editing. Create the folders `data/raw`, `data/processed`, `results`, `docs` if absent (the config creates them automatically).
3. Download raw data with `01_download_data.R`; rebuild bulk matrices with `01b_prepare_bulk.R`.
4. Run modules in numeric order (`05_singlecell.R`, `05b_cellchat.R`, then the figure scripts). `09_run_all.R` chains the main steps.
5. Regenerate submission figures with `19_article_figures_submission.R` (requires the processed Seurat/CellChat RDS objects).
6. Reproduce the negative controls and revised figures with `24_reviewer_extra_checks.R` and `25_reviewer_extra_figures.R` (requires `results/stratified/GSE167593_condition_scored.rds` from `20_condition_stratified.R`).

Raw/processed data (hundreds of MB) are intentionally excluded and must be regenerated from GEO.

## Figures

`figures/` contains the six figure panels in three formats: vector **PDF** (unlimited resolution, for line art), **600 dpi LZW TIFF** (submission bitmap) and **600 dpi PNG** (document preview). In-image titles were removed and abbreviations moved into the manuscript captions, following journal style.

## Citation / DOI

Please cite the associated manuscript. A Zenodo DOI will be added here once the repository is archived (see `ZENODO_SUBMIT.md` if present in the source project). Metadata for citation is in `CITATION.cff`.

## License

MIT — see `LICENSE`.
