# mito-ards-pipeline

Reproduction of the mitochondrial biomarker pipeline for acute respiratory distress syndrome (ARDS).

## Original paper

Hongyuan H, Mengchi C, Yingying L, et al. *Identification of mitochondria-related biomarkers for acute respiratory distress syndrome.* Scientific Reports, 2025. DOI: 10.1038/s41598-025-13448-8

## Status

- [ ] Step 1: Data acquisition
- [ ] Step 2: Differential expression analysis (limma)
- [ ] Step 3: MitoCarta3.0 intersection
- [ ] Step 4: GO / KEGG enrichment
- [ ] Step 5: Single-cell RNA-seq analysis (Seurat)
- [ ] Step 6: LASSO feature selection (glmnet)
- [ ] Step 7: ANN model and ROC
- [ ] Step 8: Immune infiltration (CIBERSORT)

## Datasets

- GSE32707 (training)
- GSE66890 (validation)
- GSE151263 (single-cell)
- GSE69063 + GSE76293 (additional validation)

## Repository structure

    mito-ards-pipeline/
     R/                  # Analysis scripts
     data/
        raw/            # Original GEO downloads (not tracked)
        processed/      # Cleaned intermediate data (not tracked)
        metadata/       # Sample sheets, clinical info
     results/
        figures/        # Generated plots (not tracked)
        tables/         # Generated tables (not tracked)
     targets/            # targets pipeline definition
     notes.md            # Reproduction log
     renv.lock           # Reproducible package versions
     README.md

## How to run

    renv::restore()
    targets::tar_make()


