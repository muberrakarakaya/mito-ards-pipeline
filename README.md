# mito-ards-pipeline

Reproduction of the mitochondrial biomarker pipeline for acute respiratory distress syndrome (ARDS).

## Original paper

Hongyuan H, Mengchi C, Yingying L, et al. *Identification of mitochondria-related biomarkers for acute respiratory distress syndrome.* Scientific Reports, 2025. DOI: 10.1038/s41598-025-13448-8

## Status

- [x] Step 1: Data acquisition (GSE32707, 89 samples)
- [x] Step 2: Differential expression analysis (322 DEGs, logFC>0.5, p<0.10)
- [x] Step 3: MitoCarta3.0 + MSigDB intersection (36 MRG-DEGs, 10/20 paper overlap)
- [x] Step 4: GO / KEGG enrichment
- [x] Step 5: Single-cell RNA-seq analysis (Seurat)
- [x] Step 6: LASSO feature selection (glmnet)
- [x] Step 7: ANN model and ROC
- [x] Step 8: Immune infiltration (CIBERSORT)

## Key results so far

| Step | Result | Paper | Overlap |
|------|--------|-------|---------|
| DEG | 322 | 343 | 94% |
| MRG-DEG | 36 | 20 |  |
| Paper gene overlap | 10/20 |  | 50% |
| IFI27 captured | yes | yes |  |
| Single-cell QC | 24,341 cells | 24,102 | 99% |
| Cell types | 8 | 6 | 100% (superset) |
| **Key cell type (MRG)** | **CD14 Mono, p=1.8e-22** | **Mono** |  |
| **NKT** | **p=4.7e-16** | **NKT** |  |
| **T** | **p=1.6e-15** | **T** |  |
| **LASSO (lambda.min)** | 11 genes | 9 genes | 2/9 direct, IFI27  |
| CIBERSORT B naive (ARDSnon) | +0.003 () |  |  direction |
| CIBERSORT NK resting (ARDSnon) | 0.018 () |  |  direction |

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

## Figures

All figures are in `results/figures/`:

| Figure | File | Description |
|--------|------|-------------|
| 1 | `01_umap_before_after_harmony.png` | Batch effect before/after Harmony |
| 2 | `02_umap_cell_types_and_group.png` | 8 cell types + ARDS/Sepsis distribution |
| 3 | `03_vln_mrg_score_by_celltype.png` | MRG score violin by cell type  group |
| 4 | `04_featureplot_mrg_score.png` | Per-cell MRG score on UMAP |
| 5 | `05_dotplot_markers.png` | Canonical marker validation |
| 6 | `06_barplot_mrg_diff.png` | MRG score difference (ARDS  Sepsis) |

## Reproducibility notes

The paper's exact 343 DEGs could not be reproduced (best: 322 DEGs, 10/20 paper genes).
See `notes.md` for detailed threshold sensitivity analysis and 7 verified references
showing that published DEG counts for GSE32707 range from 242 to 863.

## How to run

    renv::restore()
    targets::tar_make()
