# R/functions_utils.R
# Utility functions for the mito-ards-pipeline


#' Download and load a GEO dataset
#'
#' @param gse_id GEO series accession (e.g., "GSE32707")
#' @return A GEOquery ExpressionSet object
get_gse_data <- function(gse_id) {
  message("Downloading ", gse_id, " ...")
  
  gse <- GEOquery::getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE)
  
  # GSEMatrix = TRUE returns a list if multiple platforms exist;
  # for GSE32707 there is only one (GPL10558)
  if (is.list(gse) && !methods::is(gse, "ExpressionSet")) {
    if (length(gse) > 1) {
      warning("Multiple platforms found for ", gse_id, "; returning first.")
    }
    gse <- gse[[1]]
  }
  
  return(gse)
}


#' Subset GSE32707 to sepsis and sepsis-ARDS samples only
#'
#' Drops SIRS and untreated samples; keeps Day 0 + Day 7 for both groups.
#' Final: 58 sepsis-non-ARDS + 31 sepsis-ARDS = 89 samples.
#'
#' @param gse A GEOquery ExpressionSet object for GSE32707
#' @return Filtered ExpressionSet with a `group` column in pData
filter_gse32707 <- function(gse, timepoints = c("Day 0", "Day 7")) {
  meta <- Biobase::pData(gse)
  
  keep_groups <- c(
    paste0("Sepsis ", timepoints),
    paste0("se/ARDS ", timepoints)
  )
  
  keep_idx <- meta$source_name_ch1 %in% keep_groups
  message("Keeping ", sum(keep_idx), " of ", nrow(meta), " samples")
  
  gse_sub <- gse[, keep_idx]
  
  meta_sub <- Biobase::pData(gse_sub)
  group <- ifelse(grepl("ARDS", meta_sub$source_name_ch1),
                  "sepsis_ARDS", "sepsis_non_ARDS")
  meta_sub$group <- factor(group, levels = c("sepsis_non_ARDS", "sepsis_ARDS"))
  Biobase::pData(gse_sub) <- meta_sub
  
  message("Group counts:")
  print(table(meta_sub$group))
  
  return(gse_sub)
}

#' Preprocess GSE32707: background correction + log2 + quantile + filter
#'
#' @param gse A filtered ExpressionSet (output of filter_gse32707)
#' @return Preprocessed ExpressionSet with filtered probes
preprocess_gse32707 <- function(gse) {
  library(limma)
  expr <- Biobase::exprs(gse)
  
  # 1) Background correction + log2 (Illumina standard)
  qx <- as.numeric(quantile(expr, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
  need_log2 <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (need_log2) {
    message("normexp background correction (max raw = ",
            round(max(expr, na.rm = TRUE), 1), ")")
    expr <- limma::backgroundCorrect(expr, method = "normexp", offset = 16)    
    expr <- log2(expr)
  } else {
    message("Data appears already log2-transformed; skipping background correction.")
  }
  
  # 2) Quantile normalization
  expr <- limma::normalizeBetweenArrays(expr, method = "quantile")
  message("After normalization: range = [",
          round(min(expr, na.rm = TRUE), 2), ", ",
          round(max(expr, na.rm = TRUE), 2), "]")
  
  # 3) Filter low-expression probes: keep probes with expr > 3 in >= 25% samples
  keep <- rowSums(expr > 5, na.rm = TRUE) >= ceiling(0.25 * ncol(expr))
  message("Keeping ", sum(keep), " of ", nrow(expr), " probes (",
          round(100 * sum(keep) / nrow(expr), 1), "%)")
  
  Biobase::exprs(gse) <- expr
  gse <- gse[keep, ]
  return(gse)
}


run_limma_deg <- function(gse, logfc_cutoff = 0.5, adjp_cutoff = 0.05) {
  library(limma)
  library(illuminaHumanv4.db)
  
  expr <- Biobase::exprs(gse)
  meta <- Biobase::pData(gse)
  group <- meta$group
  
  # Patient IDs from GEO metadata
  patient <- as.factor(meta$`subject id:ch1`)
  message("Samples: ", ncol(expr), " | unique patients: ", nlevels(patient))
  message("Group counts: ", paste(names(table(group)), table(group), sep = "=", collapse = ", "))
  
  # Probe -> gene collapse
  symbols <- suppressMessages(AnnotationDbi::mapIds(
    illuminaHumanv4.db, keys = rownames(expr), column = "SYMBOL",
    keytype = "PROBEID", multiVals = "first"
  ))
  valid <- !is.na(symbols)
  expr <- expr[valid, ]; symbols <- symbols[valid]
  gene_expr <- limma::avereps(expr, ID = symbols)
  message("Gene-level matrix: ", nrow(gene_expr), " genes x ", ncol(gene_expr), " samples")
  
  # Design
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  
  # Estimate patient correlation
  corfit <- duplicateCorrelation(gene_expr, design, block = patient)
  message("Consensus intra-patient correlation: ", round(corfit$consensus, 3))
  
  fit <- lmFit(gene_expr, design, block = patient, correlation = corfit$consensus)
  
  contrast <- makeContrasts(
    ARDS_vs_nonARDS = sepsis_ARDS - sepsis_non_ARDS,
    levels = design
  )
  fit2 <- contrasts.fit(fit, contrast)
  fit2 <- eBayes(fit2)
  
  res <- topTable(fit2, coef = "ARDS_vs_nonARDS", number = Inf, sort.by = "P")
  res$gene <- rownames(res); res$symbol <- rownames(res)
  
  # Pragmatic DEG call (nominal p, FDR not applicable here)
  deg_mask <- res$P.Value < adjp_cutoff & abs(res$logFC) > logfc_cutoff
  message("DEGs (nominal p < ", adjp_cutoff, " & |logFC| > ", logfc_cutoff, "): ",
          sum(deg_mask), " total (",
          sum(deg_mask & res$logFC > 0), " up, ",
          sum(deg_mask & res$logFC < 0), " down)")
  return(res)
}

#' Map GPL10558 probe IDs to gene symbols
#'
#' @param deg_df A data.frame from run_limma_deg (with ILMN_ probe IDs in `gene`)
#' @return A data.frame with a new `symbol` column
map_probes_to_symbols <- function(deg_df) {
  if (!requireNamespace("illuminaHumanv4.db", quietly = TRUE)) {
    stop("Install illuminaHumanv4.db first: renv::install('bioc::illuminaHumanv4.db')")
  }
  
  message("Mapping ", nrow(deg_df), " probes to gene symbols ...")
  symbols <- suppressMessages(
    AnnotationDbi::mapIds(
      illuminaHumanv4.db,
      keys = deg_df$gene,
      column = "SYMBOL",
      keytype = "PROBEID",
      multiVals = "first"
    )
  )
  
  deg_df$symbol <- symbols
  n_mapped <- sum(!is.na(deg_df$symbol))
  message("Mapped ", n_mapped, " of ", nrow(deg_df), " probes to symbols (",
          round(100 * n_mapped / nrow(deg_df), 1), "%)")
  
  return(deg_df)
}

#' Download MitoCarta3.0 human gene list and cache as text file
#'
#' @param cache_path Path to save the cached gene symbol list
#' @return Character vector of gene symbols
get_mitocarta_genes <- function(cache_path = "data/metadata/mito_genes_combined.txt") {
  if (file.exists(cache_path)) {
    message("Loading cached mitochondrial gene list from ", cache_path)
    return(readLines(cache_path))
  }
  
  # Source 1: MitoCarta3.0
  url <- "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls"
  tmp <- tempfile(fileext = ".xls")
  message("Downloading MitoCarta3.0 ...")
  utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
  df <- readxl::read_excel(tmp, sheet = "A Human MitoCarta3.0")
  mitocarta_symbols <- unique(na.omit(df$Symbol))
  message("MitoCarta3.0: ", length(mitocarta_symbols), " genes")
  
  # Source 2: MSigDB mitochondrial gene sets
  message("Fetching MSigDB mitochondrial gene sets ...")
  msig <- msigdbr::msigdbr(species = "Homo sapiens")
  
  mito_terms <- c(
    "GOCC_MITOCHONDRION",
    "GOCC_MITOCHONDRIAL_MEMBRANE",
    "GOCC_MITOCHONDRIAL_MATRIX",
    "GOCC_MITOCHONDRIAL_INNER_MEMBRANE",
    "GOCC_MITOCHONDRIAL_OUTER_MEMBRANE",
    "GOCC_MITOCHONDRIAL_RESPIRATORY_CHAIN",
    "GOCC_MITOCHONDRIAL_RESPIRATORY_CHAIN_COMPLEX",
    "GOCC_MITOCHONDRIAL_PROTEIN_CONTAINING_COMPLEX",
    "GOCC_MITOCHONDRIAL_RIBOSOME",
    "GOBP_OXIDATIVE_PHOSPHORYLATION",
    "GOBP_MITOCHONDRIAL_TRANSLATION",
    "GOBP_MITOCHONDRION_ORGANIZATION",
    "GOBP_MITOCHONDRIAL_GENE_EXPRESSION",
    "GOBP_MITOCHONDRIAL_DNA_REPLICATION",
    "REACTOME_MITOCHONDRIAL_BIOGENESIS",
    "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT",
    "REACTOME_TCA_CYCLE_AND_RESPIRATORY_ELECTRON_TRANSPORT",
    "REACTOME_MITOCHONDRIAL_PROTEIN_IMPORT",
    "KEGG_OXIDATIVE_PHOSPHORYLATION"
  )
  
  msig_mito <- msig[msig$gs_name %in% mito_terms, ]
  msig_symbols <- unique(msig_mito$gene_symbol)
  message("MSigDB mitochondrial sets: ", length(msig_symbols),
          " genes across ", length(unique(msig_mito$gs_name)), " gene sets")
  
  combined <- sort(unique(c(mitocarta_symbols, msig_symbols)))
  message("Combined mitochondrial gene list: ", length(combined), " genes")
  
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  writeLines(combined, cache_path)
  
  return(combined)
}

#' Intersect DEG list with mitochondrial gene list
#'
#' @param deg_df Output of run_limma_deg (has columns: symbol, logFC, P.Value, adj.P.Val)
#' @param mito_symbols Character vector of mitochondrial gene symbols
#' @param logfc_cutoff Minimum absolute logFC (default: 0.5)
#' @param pval_cutoff Max nominal p-value (default: 0.05)
#' @return data.frame of MRG-DEGs
intersect_mitocarta <- function(deg_df, mito_symbols,
                                logfc_cutoff = 0.5, pval_cutoff = 0.10) {
  deg_sig <- deg_df[deg_df$P.Value < pval_cutoff & abs(deg_df$logFC) > logfc_cutoff, ]
  
  hit <- deg_sig[deg_sig$symbol %in% mito_symbols, ]
  hit$direction <- ifelse(hit$logFC > 0, "up", "down")
  hit <- hit[order(hit$P.Value), c("symbol", "logFC", "P.Value", "adj.P.Val", "direction")]
  
  message("MRG-DEGs (intersection with mitochondrial gene list): ", nrow(hit),
          " total (", sum(hit$direction == "up"), " up, ",
          sum(hit$direction == "down"), " down)")
  
  return(hit)
}


#' Run GO and KEGG enrichment on a gene symbol list
#'
#' @param gene_symbols Character vector of gene symbols
#' @param pval_cutoff Adjusted p-value cutoff (default 0.05)
#' @return List with GO (BP/CC/MF) and KEGG results
run_enrichment <- function(gene_symbols, pval_cutoff = 0.05) {
  library(clusterProfiler)
  library(org.Hs.eg.db)
  
  # Convert symbols to ENTREZID
  entrez <- suppressMessages(
    AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys      = gene_symbols,
      column    = "ENTREZID",
      keytype   = "SYMBOL",
      multiVals = "first"
    )
  )
  entrez <- na.omit(entrez)
  message("Enrichment input: ", length(gene_symbols), " symbols -> ",
          length(entrez), " ENTREZIDs")
  
  go_bp <- enrichGO(entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                    pAdjustMethod = "BH", pvalueCutoff = pval_cutoff,
                    readable = TRUE)
  go_cc <- enrichGO(entrez, OrgDb = org.Hs.eg.db, ont = "CC",
                    pAdjustMethod = "BH", pvalueCutoff = pval_cutoff,
                    readable = TRUE)
  go_mf <- enrichGO(entrez, OrgDb = org.Hs.eg.db, ont = "MF",
                    pAdjustMethod = "BH", pvalueCutoff = pval_cutoff,
                    readable = TRUE)
  kegg  <- enrichKEGG(entrez, organism = "hsa",
                      pAdjustMethod = "BH", pvalueCutoff = pval_cutoff)
  
  message("GO-BP: ", nrow(as.data.frame(go_bp)), " terms")
  message("GO-CC: ", nrow(as.data.frame(go_cc)), " terms")
  message("GO-MF: ", nrow(as.data.frame(go_mf)), " terms")
  message("KEGG:  ", nrow(as.data.frame(kegg)), " pathways")
  
  return(list(go_bp = go_bp, go_cc = go_cc, go_mf = go_mf, kegg = kegg))
}

#' Download and extract GSE151263 raw files
#'
#' @param cache_dir Directory to cache the downloaded files
#' @return Character vector of extracted file paths 
get_gse151263 <- function(cache_dir = "data/raw/GSE151263") {
  options(download.file.method = "libcurl")   
  options(download.file.method.GEOquery = "libcurl")
  
    if (dir.exists(cache_dir) && length(list.files(cache_dir, pattern = "\\.gz$")) >= 3) {
    message("Loading cached GSE151263 files from ", cache_dir)
    return(list.files(cache_dir, full.names = TRUE))
  }
  
  message("Downloading GSE151263 supplementary files ...")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  
  url <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE151263&format=file"
  tar_file <- file.path(cache_dir, "GSE151263_RAW.tar")
  utils::download.file(url, tar_file, mode = "wb", quiet = TRUE)
  
  message("Extracting ...")
  utils::untar(tar_file, exdir = cache_dir)
  file.remove(tar_file)
  
  files <- list.files(cache_dir, full.names = TRUE)
  message("Files extracted: ", length(files))
  print(basename(files))
  
  return(files)
}


#' Load and merge GSE151263 single-cell samples into one Seurat object
#'
#' @param cache_dir Directory containing extracted .txt.gz files
#' @param min_cells Minimum cells per gene (default 3)
#' @param min_features Minimum genes per cell (default 200)
#' @return Merged Seurat object with $sample and $group metadata
load_gse151263 <- function(cache_dir = "data/raw/GSE151263",
                           min_cells = 3, min_features = 200) {
  library(data.table)
  library(Matrix)
  library(Seurat)
  
  files <- list.files(cache_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
  message("Found ", length(files), " sample files")
  
  samples <- list()
  
  for (f in files) {
    sample_name <- sub("_processed_UMI\\.txt\\.gz$", "", basename(f))
    sample_name <- sub("^GSM[0-9]+_", "", sample_name)
    message("\nReading ", sample_name, " ...")
    
    # Read TSV: first column = gene names, rest = cell barcodes
    dt <- data.table::fread(f, sep = "\t", header = TRUE,
                            data.table = FALSE, check.names = FALSE)
    colnames(dt)[1] <- "gene"
    genes  <- dt$gene
    counts <- as.matrix(dt[, -1, drop = FALSE])
    rownames(counts) <- make.unique(genes)
    rm(dt); invisible(gc())
    
    # Validate: integer counts?
    if (any(counts != round(counts), na.rm = TRUE)) {
      warning("Sample ", sample_name, " has non-integer values; check if data is raw UMI")
    }
    
    sparse <- Matrix::Matrix(counts, sparse = TRUE)
    rm(counts); invisible(gc())
    
    grp <- if (grepl("ARDS", sample_name, ignore.case = TRUE)) "ARDS" else "Sepsis"
    
    sobj <- CreateSeuratObject(
      counts       = sparse,
      project      = sample_name,
      min.cells    = min_cells,
      min.features = min_features
    )
    sobj$sample <- sample_name
    sobj$group  <- grp
    
    message("  ", ncol(sobj), " cells × ", nrow(sobj), " genes (post min.cells/min.features)")
    samples[[sample_name]] <- sobj
    rm(sparse, sobj); invisible(gc())
  }
  
  message("\nMerging ", length(samples), " samples ...")
  merged <- merge(samples[[1]], y = samples[-1],
                  add.cell.ids = names(samples),
                  project = "GSE151263")
  message("Total: ", ncol(merged), " cells × ", nrow(merged), " genes")
  
  return(merged)
}

#' QC + normalization + clustering for GSE151263
#'
#' @param sc Seurat object from load_gse151263
#' @param min_features Minimum genes per cell (default: 200)
#' @param max_features Maximum genes per cell (default: 3000)
#' @param max_mt Maximum mitochondrial percentage (default: 10)
#' @param n_variable_features Number of variable features (default: 2000)
#' @param n_pcs Number of PCs for clustering (default: 30)
#' @param resolution Clustering resolution (default: 0.4)
#' @return QC'd, normalized, clustered Seurat object
qc_cluster_gse151263 <- function(sc,
                                 min_features = 200,
                                 max_features = 3000,
                                 max_mt = 10,
                                 n_variable_features = 2000,
                                 n_pcs = 30,
                                 resolution = 0.4) {
  library(Seurat)
  
  message("Cells before QC: ", ncol(sc))
  
  # 1) Compute MT percentage
  sc[["percent.mt"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
  
  # 2) QC filtering
  sc <- subset(sc,
               subset = nFeature_RNA >= min_features &
                 nFeature_RNA <= max_features &
                 percent.mt < max_mt)
  
  message("Cells after QC: ", ncol(sc))
  message("Median genes/cell: ", median(sc$nFeature_RNA))
  message("Median MT%: ", round(median(sc$percent.mt), 2))
  
  # 3) Normalization
  sc <- NormalizeData(sc, normalization.method = "LogNormalize",
                      scale.factor = 10000, verbose = FALSE)
  
  # 4) Variable features
  sc <- FindVariableFeatures(sc, selection.method = "vst",
                             nfeatures = n_variable_features, verbose = FALSE)
  
  # 5) Scaling + PCA
  sc <- ScaleData(sc, verbose = FALSE)
  sc <- RunPCA(sc, npcs = n_pcs, verbose = FALSE)
  
  # 6) Clustering + UMAP
  sc <- FindNeighbors(sc, dims = 1:n_pcs, verbose = FALSE)
  sc <- FindClusters(sc, resolution = resolution, verbose = FALSE)
  sc <- RunUMAP(sc, dims = 1:n_pcs, verbose = FALSE)
  
  message("Clusters found: ", length(unique(sc$seurat_clusters)))
  
  return(sc)
}

#' Run Harmony integration on sample, then recluster
#'
#' @param sc Seurat object after qc_cluster_gse151263
#' @param n_pcs Number of PCs (default: 30)
#' @param resolution Clustering resolution (default: 0.4)
#' @return Harmonized + reclustered Seurat object
integrate_harmony <- function(sc, n_pcs = 30, resolution = 0.4) {
  library(Seurat)
  library(harmony)
  
  message("Running Harmony integration on 'sample' ...")
  sc <- RunHarmony(sc, group.by.vars = "sample",
                   dims.use = 1:n_pcs,
                   reduction.save = "harmony",
                   verbose = FALSE)
  
  message("Reclustering on Harmony embedding ...")
  sc <- FindNeighbors(sc, reduction = "harmony", dims = 1:n_pcs, verbose = FALSE)
  sc <- FindClusters(sc, resolution = resolution, verbose = FALSE)
  sc <- RunUMAP(sc, reduction = "harmony", dims = 1:n_pcs,
                reduction.name = "umap_harmony", verbose = FALSE)
  
  message("Clusters after Harmony: ", length(unique(sc$seurat_clusters)))
  return(sc)
}

#' Annotate cell types using hierarchical marker logic
#'
#' @param sc Seurat object after integrate_harmony
#' @return Seurat object with $cell_type metadata
annotate_cell_types <- function(sc) {
  library(Seurat)
  
  sc <- JoinLayers(sc)
  
  key_markers <- c("CD14", "FCGR3A", "MS4A7", "LYZ",
                   "CD3D", "CD3E", "CD79A", "MS4A1",
                   "NKG7", "GNLY", "KLRD1", "PPBP", "PF4")
  
  cm <- AverageExpression(
    sc, features = key_markers,
    group.by = "seurat_clusters",
    assays = "RNA", layer = "data"
  )$RNA
  colnames(cm) <- sub("^g", "", colnames(cm))
  
  cluster_to_type <- sapply(colnames(cm), function(cl) {
    cd14   <- cm["CD14",   cl]
    fcgr3a <- cm["FCGR3A", cl]
    ms4a7  <- cm["MS4A7",  cl]
    lyz    <- cm["LYZ",    cl]
    cd3d   <- cm["CD3D",   cl]
    cd79a  <- cm["CD79A",  cl]
    ms4a1  <- cm["MS4A1",  cl]
    nkg7   <- cm["NKG7",   cl]
    gnly   <- cm["GNLY",   cl]
    ppbp   <- cm["PPBP",   cl]
    pf4    <- cm["PF4",    cl]
    
    # Hierarchical rules (order matters)
    if (ppbp > 100 || pf4 > 100)          return("Mk")
    if (cd79a > 3 && ms4a1 > 3)           return("B")
    if (fcgr3a > 3 && cd14 < 2 && lyz > 5) return("CD16 Mono")
    if (cd14 > 2 || (lyz > 50 && fcgr3a < 3)) return("CD14 Mono")
    if (cd3d > 5 && nkg7 > 10)             return("NKT")
    if (cd3d > 3)                          return("T")
    if (nkg7 > 10 || gnly > 10)            return("NK")
    return("Unknown")
  })
  
  sc$cell_type <- unname(cluster_to_type[as.character(sc$seurat_clusters)])
  
  message("Cell type distribution:")
  print(table(sc$cell_type))
  message("\nCluster -> cell type mapping:")
  print(cluster_to_type)
  
  return(sc)
}

#' Score 36 MRG-DEGs per cell using AddModuleScore
#'
#' @param sc Annotated Seurat object
#' @param mrg_genes Character vector of MRG-DEG symbols
#' @return Seurat object with $mrg_score metadata
score_mrg_module <- function(sc, mrg_genes) {
  library(Seurat)
  
  # Validate: which genes are actually present?
  present <- intersect(mrg_genes, rownames(sc))
  missing <- setdiff(mrg_genes, rownames(sc))
  message("MRG genes in single-cell data: ", length(present), "/", length(mrg_genes))
  if (length(missing) > 0) {
    message("Missing: ", paste(missing, collapse = ", "))
  }
  
  sc <- AddModuleScore(sc, features = list(present),
                       name = "mrg_score", ctrl = 100, seed = 42)
  
  # AddModuleScore creates column "mrg_score1"
  sc$mrg_score <- sc$mrg_score1
  sc$mrg_score1 <- NULL
  
  message("mrg_score range: [", round(min(sc$mrg_score), 2), ", ",
          round(max(sc$mrg_score), 2), "]")
  message("mrg_score median: ", round(median(sc$mrg_score), 3))
  
  return(sc)
}


#' Build feature matrix for LASSO (samples x genes)
#'
#' @param gse Preprocessed ExpressionSet (probe-level, ILMN_* rownames)
#' @param mrg_genes Character vector of MRG-DEG symbols
#' @return List with X (samples x genes), y (binary), genes
build_lasso_matrix <- function(gse, mrg_genes) {
  library(illuminaHumanv4.db)
  library(limma)
  
  expr <- Biobase::exprs(gse)
  meta <- Biobase::pData(gse)
  
  # Step 1: Map probes to gene symbols
  symbols <- suppressMessages(AnnotationDbi::mapIds(
    illuminaHumanv4.db,
    keys      = rownames(expr),
    column    = "SYMBOL",
    keytype   = "PROBEID",
    multiVals = "first"
  ))
  valid   <- !is.na(symbols)
  expr    <- expr[valid, ]
  symbols <- symbols[valid]
  
  # Step 2: Collapse to gene-level matrix
  gene_expr <- limma::avereps(expr, ID = symbols)
  message("Gene-level matrix: ", nrow(gene_expr), " genes x ",
          ncol(gene_expr), " samples")
  
  # Step 3: Filter to MRG-DEGs
  genes_present <- intersect(mrg_genes, rownames(gene_expr))
  message("LASSO input: ", length(genes_present), " of ",
          length(mrg_genes), " genes present")
  
  if (length(genes_present) < 2) {
    stop("Too few MRG-DEG genes found in expression matrix: ",
         length(genes_present))
  }
  
  X <- t(gene_expr[genes_present, , drop = FALSE])
  y <- ifelse(meta$group == "sepsis_ARDS", 1, 0)
  names(y) <- rownames(meta)
  
  message("X: ", nrow(X), " samples x ", ncol(X), " genes")
  message("y: ", sum(y), " ARDS, ", sum(!y), " non-ARDS")
  
  return(list(X = X, y = y, genes = genes_present))
}

#' LASSO with k-fold cross-validation
#'
#' @param lasso_input Output of build_lasso_matrix
#' @param nfolds Number of CV folds (default: 5)
#' @param seed Random seed (default: 42)
#' @return List with cv_fit, selected genes at both lambdas
run_lasso <- function(lasso_input, nfolds = 5, seed = 42) {
  library(glmnet)
  set.seed(seed)
  
  X <- lasso_input$X
  y <- lasso_input$y
  
  message("Running LASSO with ", nfolds, "-fold CV ...")
  cv_fit <- cv.glmnet(X, y, family = "binomial",
                      alpha = 1, nfolds = nfolds,
                      type.measure = "deviance")
  
  get_selected <- function(lambda) {
    coefs <- as.matrix(coef(cv_fit, s = lambda))[-1, 1]
    names(coefs[coefs != 0])
  }
  
  genes_min <- get_selected("lambda.min")
  genes_1se <- get_selected("lambda.1se")
  
  message("lambda.min = ", round(cv_fit$lambda.min, 4),
          " | genes: ", length(genes_min))
  message("lambda.1se = ", round(cv_fit$lambda.1se, 4),
          " | genes: ", length(genes_1se))
  message("\nGenes at lambda.min: ", paste(genes_min, collapse = ", "))
  message("\nGenes at lambda.1se: ", paste(genes_1se, collapse = ", "))
  
  return(list(
    cv_fit     = cv_fit,
    genes_min  = genes_min,
    genes_1se  = genes_1se,
    lambda_min = cv_fit$lambda.min,
    lambda_1se = cv_fit$lambda.1se
  ))
}
