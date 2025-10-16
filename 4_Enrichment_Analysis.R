library(Seurat)
library(Matrix)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)
library(enrichplot)
library(msigdbr)
library(ggplot2)
library(ggrepel)
library(MAST)

analyze_community_from_files <- function(
  metadata_path,
  expression_path,
  delete_community_ids,
  copy_neutral_community_ids,
  meta_col = "community",
  output_prefix = "analysis_output"
) {
  # --- Load metadata ---
  if (grepl("\\.tsv$", metadata_path, ignore.case = TRUE)) {
    metadata <- read.delim(metadata_path, header = TRUE, stringsAsFactors = FALSE)
  } else {
    metadata <- readRDS(metadata_path)
  }
  if (!"orig.cell" %in% colnames(metadata)) {
    stop("metadata must contain column 'orig.cell' used as barcode.")
  }
  metadata$barcode <- metadata$orig.cell

  # --- Load expression data (safe) ---
  expr <- Read10X(data.dir = expression_path)
  
  message('Creating Seurat object')
  seurat_obj <- CreateSeuratObject(counts = expr)

  # --- Attach metadata (matching barcodes) ---
  matched_meta <- metadata[match(colnames(seurat_obj), metadata$barcode), , drop = FALSE]
  # safety: if matching failed, warn
  if (nrow(matched_meta) != ncol(seurat_obj) || any(is.na(matched_meta$barcode))) {
    warning("Some cells could not be matched to metadata by barcode. Check metadata and barcodes.")
  }
  rownames(matched_meta) <- colnames(seurat_obj)
  seurat_obj <- AddMetaData(seurat_obj, matched_meta)

  message('Normalize data and set identities')
  seurat_obj <- NormalizeData(seurat_obj)

  if (!meta_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste0("meta_col '", meta_col, "' not found in metadata of Seurat object."))
  }

  seurat_obj$comparison_group <- ifelse(
    seurat_obj@meta.data[[meta_col]] %in% delete_community_ids, "deletes",
    ifelse(seurat_obj@meta.data[[meta_col]] %in% copy_neutral_community_ids, "copy_neutral", "others")
  )
  Idents(seurat_obj) <- "comparison_group"

  message('Differential expression (FindMarkers)')
  degs <- 
    FindMarkers(seurat_obj, ident.1 = "deletes", ident.2 = "copy_neutral",
                test.use = 'MAST', min.pct = 0.1)

  # handle different Seurat versions: avg_log2FC vs avg_logFC
  logfc_col <- if ("avg_log2FC" %in% colnames(degs)) "avg_log2FC" else if ("avg_logFC" %in% colnames(degs)) "avg_logFC" else stop("No avg_log2FC or avg_logFC column in DE results.")
  
  # select sig genes (positive FC)
  sig_genes <- rownames(degs)[degs$p_val_adj < 0.05 & degs[[logfc_col]] > 0.25]

  # write sig gene list (if any)
  write.table(sig_genes, paste0(output_prefix, "_SigGenes.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)

  # map to ENTREZ if needed (safe)
  entrez_ids <- NULL
  if (length(sig_genes) > 0) {
    entrez_ids <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  }

  degs <- read.table(paste0(output_prefix, "_DEGs.tsv"), sep = "\t", header = TRUE)
  head(degs)
  # --- MSigDB Hallmark ORA ---
  msigdb_hallmark <- msigdbr(species = "Homo sapiens", category = "H")
  msigdb_df <- msigdb_hallmark[, c("gs_name", "gene_symbol")]

  # --- GSEA with all genes (ranked by logFC) ---
  ranked_genes <- degs[[logfc_col]]
  ranked_genes <- degs$gene
  names(ranked_genes) <- rownames(degs)
  ranked_genes <- sort(ranked_genes, decreasing = TRUE)

  msig_gsea <- GSEA(geneList = ranked_genes, TERM2GENE = msigdb_df, pvalueCutoff = 0.25)


  write.table(msig_gsea@result, paste0(output_prefix, "_MSigDB_GSEA_all.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)

  return(list(
    degs = degs,
    sig_genes = sig_genes,
    msigdb_gsea = msig_gsea
  ))
}


# === Run the analysis ===
base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
expression_path <- paste0(base_path, 'Data/Breast/Data_Pal2021_Breast/Group5/')
output <- paste0(base_path, 'Outputs/Enrichment_Analysis/')

###################################################################################
metadata_path <- paste0(base_path, 'Outputs/Pipeline/Cancer/TNBC-CN_GSM_D_Pal-1000UMI-gammaRange-cell.df.rds')

# result <- analyze_community_from_files(
  metadata_path = metadata_path
  expression_path = expression_path
  delete_community_ids = c(2,7)
  copy_neutral_community_ids = c(10)
  meta_col = "community"
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.3_1000UMI_2A7vs10")
# )


metadata_path <- paste0(base_path, 'Outputs/Pipeline/Cancer/TNBC-CN_GSM_D_Pal-1000UMI-gamma0.3-cell.df.rds')

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(1,8),
  copy_neutral_community_ids = c(2,3,4),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.3_MAST_1000UMI_StrictQC_1A8vs2A3A4")
)









# === Run the analysis ===
expression_path <- '../Data/Breast/Data_Pal2021_Breast/Data_Pal2021_Breast/Group5/'
output <- '../Enrichment_Analysis/'

###################################################################################
metadata_path <- '../Output/TNBC-Pal2021-JustPalHealthy-1000UMI-gamma0.8-celldf-metadata.tsv'
metadata_path <- '../Output/TNBC-Pal2021-JustPalHealthy-1000UMI-gamma0.8-SCTransformReg-WhithinGroup-celldf.tsv'
metadata_path <- '../Output/TNBC-Pal2021-HealthyPal2021-1000UMI-ALLgamma--celldf-metadata.tsv'

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(1,8),
  copy_neutral_community_ids = c(2,3,4),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_1A8vs2A3A4")
)

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(8),
  copy_neutral_community_ids = c(2,3,4),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_8vs2A3A4")
)

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(1,7,8),
  copy_neutral_community_ids = c(2,3,4),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_1A7A8vs2A3A4")
)

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(7),
  copy_neutral_community_ids = c(2,3,4),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_7vs2A3A4")
)

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(1,8),
  copy_neutral_community_ids = c(2,3,4,7),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Pal2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_1A8vs2A3A4A7")
)
###################################################################################
expression_path <- '../Data/Breast/Data_Wu2021_Breast/Data_Wu2021_Breast/'
output <- '../Enrichment_Analysis/'
metadata_path <- '../Output/TNBC-Wu2021-HealthyPal2021-1000UMI-ALLgamma--celldf-metadata.tsv'

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(3),
  copy_neutral_community_ids = c(2,4,5,6),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Wu2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_3vs2A4A5A6")
)

result <- analyze_community_from_files(
  metadata_path = metadata_path,
  expression_path = expression_path,
  delete_community_ids = c(3),
  copy_neutral_community_ids = c(4,6),
  meta_col = "community",
  output_prefix = paste0(output, "TNBC_Wu2021_JustHealthyPal_gamma0.8_MAST_1000UMI_StrictQC_3vs4A6")
)