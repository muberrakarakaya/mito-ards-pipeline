# mito-ards-pipeline

Reproduction of the mitochondrial biomarker pipeline for acute respiratory distress syndrome (ARDS).

## Original paper

Hongyuan H, Mengchi C, Yingying L, et al. *Identification of mitochondria-related biomarkers for acute respiratory distress syndrome.* Scientific Reports, 2025. DOI: 10.1038/s41598-025-13448-8

## Status

- [x] Step 1: Data acquisition (GSE32707, 89 samples)
- [x] Step 2: Differential expression analysis (322 DEGs, logFC>0.5, p<0.10)
- [x] Step 3: MitoCarta3.0 + MSigDB intersection (36 MRG-DEGs, 10/20 paper overlap)
- [ ] Step 4: GO / KEGG enrichment
- [ ] Step 5: Single-cell RNA-seq analysis (Seurat)
- [ ] Step 6: LASSO feature selection (glmnet)
- [ ] Step 7: ANN model and ROC
- [ ] Step 8: Immune infiltration (CIBERSORT)

## Key results so far

| Step | Result | Paper | Overlap |
|------|--------|-------|---------|
| DEG | 322 | 343 | 94% |
| MRG-DEG | 36 | 20 |  |
| Paper gene overlap | 10/20 |  | 50% |
| IFI27 captured | yes | yes |  |

## Datasets

- GSE32707 (training, 58 non-ARDS + 31 ARDS)
- GSE66890 (validation, 28 non-ARDS + 29 ARDS)
- GSE151263 (single-cell, 4 non-ARDS + 3 ARDS)
- GSE69063 + GSE76293 (additional validation)

## Repository structure

    mito-ards-pipeline/
     R/                  # Analysis scripts
        functions_utils.R
     data/
        raw/            # Original GEO downloads (not tracked)
        processed/      # Cleaned intermediate data (not tracked)
        metadata/       # Sample sheets, mito gene list
     results/
        figures/        # Generated plots (not tracked)
        tables/         # Generated tables (not tracked)
     targets/            # targets pipeline definition
     _targets.R          # targets pipeline entry point
     notes.md            # Reproduction log with references
     renv.lock           # Reproducible package versions
     README.md

## Reproducibility notes

The paper's exact 343 DEGs could not be reproduced (best: 322 DEGs, 10/20 paper genes).
See `notes.md` for detailed threshold sensitivity analysis and 7 verified references
showing that published DEG counts for GSE32707 range from 242 to 863.

## How to run

    renv::restore()
    targets::tar_make()
