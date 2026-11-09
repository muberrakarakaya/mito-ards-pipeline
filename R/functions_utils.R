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



