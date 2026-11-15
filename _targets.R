# _targets.R
# Pipeline definition for mito-ards-pipeline reproduction
library(targets)

tar_option_set(packages = c("GEOquery", "Biobase", "limma",
                            "illuminaHumanv4.db", "readxl", "msigdbr",
                            "clusterProfiler", "org.Hs.eg.db",
                            "Seurat", "data.table", "Matrix"))

tar_source("R/")

list(
  tar_target(gse32707_raw,      get_gse_data("GSE32707")),
  tar_target(gse32707_filtered, filter_gse32707(gse32707_raw)),
  tar_target(gse32707,          preprocess_gse32707(gse32707_filtered)),
  tar_target(deg_results,       run_limma_deg(gse32707)),
  tar_target(mito_genes,        get_mitocarta_genes()),
  tar_target(mrg_degs,          intersect_mitocarta(deg_results, mito_genes)),
  tar_target(enrichment,        run_enrichment(mrg_degs$symbol)),
  tar_target(sc_raw,            load_gse151263()),
  tar_target(sc_qc, qc_cluster_gse151263(sc_raw)),
  tar_target(sc_harmony, integrate_harmony(sc_qc)),
  tar_target(sc_annot, annotate_cell_types(sc_harmony)),
  tar_target(sc_scored, score_mrg_module(sc_annot, mrg_degs$symbol)),
  tar_target(lasso_input,  build_lasso_matrix(gse32707, mrg_degs$symbol)),
  tar_target(lasso_result, run_lasso(lasso_input)),
  tar_target(model_data,  build_model_data(gse32707, lasso_result$genes_min)),
  tar_target(lr_fit,      train_logistic(model_data)),
  tar_target(ann_fit,     train_ann(model_data)),
  tar_target(gse66890, get_gse66890()),
  tar_target(validation_result,
             validate_on_gse66890(model_data, lr_fit$model, ann_fit$model,
                                  gse66890, lasso_result$genes_min)),
  tar_target(model_comparison,
             compare_models(gse32707, gse66890,
                            genes_2 = c("IFI27", "NRGN"),
                            genes_11 = lasso_result$genes_min)),
  tar_target(combat_11, validate_with_combat(gse32707, gse66890, lasso_result$genes_min)),
  tar_target(combat_2,  validate_with_combat(gse32707, gse66890, c("IFI27", "NRGN"))),
  tar_target(cibersort_results, run_cibersort_analysis(gse32707, perm = 100))
  )