# _targets.R
# Pipeline definition for mito-ards-pipeline reproduction

library(targets)

tar_option_set(packages = c("GEOquery", "Biobase", "limma",
                            "illuminaHumanv4.db", "readxl", "msigdbr",
                            "clusterProfiler", "org.Hs.eg.db"))

tar_source("R/")

list(
  tar_target(gse32707_raw,      get_gse_data("GSE32707")),
  tar_target(gse32707_filtered, filter_gse32707(gse32707_raw)),
  tar_target(gse32707,          preprocess_gse32707(gse32707_filtered)),
  tar_target(deg_results,       run_limma_deg(gse32707)),
  tar_target(mito_genes,        get_mitocarta_genes()),
  tar_target(mrg_degs,          intersect_mitocarta(deg_results, mito_genes)),
  tar_target(enrichment,        run_enrichment(mrg_degs$symbol))
)