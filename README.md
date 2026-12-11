# Mitoxyperilysis scoring in murine intracerebral hemorrhage

Analysis code and figures for the manuscript *"A single-cell atlas of mitoxyperilysis scoring in murine intracerebral hemorrhage reveals myeloid cell enrichment and enhanced intercellular communication"* (IBRO Neuroscience Reports, submitted).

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
├── data_catalogue/       # verified GEO dataset catalogue (MD + machine-readable TSV)
├── LICENSE
└── CITATION.cff
```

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

Raw/processed data (hundreds of MB) are intentionally excluded and must be regenerated from GEO.

## Figures

`figures/` contains the six figure panels in three formats: vector **PDF** (unlimited resolution, for line art), **600 dpi LZW TIFF** (submission bitmap) and **600 dpi PNG** (document preview). In-image titles were removed and abbreviations moved into the manuscript captions, following journal style.

## Citation / DOI

Please cite the associated manuscript. A Zenodo DOI will be added here once the repository is archived (see `ZENODO_SUBMIT.md` if present in the source project). Metadata for citation is in `CITATION.cff`.

## License

MIT — see `LICENSE`.
