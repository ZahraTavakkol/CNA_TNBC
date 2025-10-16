library(Seurat)
library(dplyr)
library(ggplot2)
library(readxl)

args <- commandArgs(trailingOnly = TRUE)
path <- args[1]
Name <- args[2]
res <- args[3]
UMI <- 3000

if (Name == "HealthyPal2021") {
    cells <- read.table(paste0(path, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)
    write.table(cells$cell_name, paste0(path, 'barcodes.tsv'), sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)
    cells.selected <- cells[grepl("BRCA1_pre_neoplastic_", cells$cell_name), ]
}

related_genes <- read_excel("./OFlanaganTableS3_CellTypeAssignments.xlsx")
related_genes_df <- as.data.frame(related_genes)
colnames(related_genes_df) <- c("Cell Type","Markers")

epithelial_genes <- c("EPCAM", "WFDC2", "CD24", "CDH1", "CLDN3", "CLDN4")

cell_markers <- list(
  "B-cells" = c("VIM", "MS4A1", "CD79A", "PTPRC", "CD19", "BANK1", "CD24", "IGKC"),
  "Plasma-cells" = c("VIM", "CD79A", "PTPRC", "SDC1", "IGKC", "IGHG1", "IGHG2"),
  "T-cells" = c("VIM", "CD2", "CD3D", "CD3E", "CD3G", "CD28", "CD4", "PTPRC"),
  "Cytotoxic-T-cells" = c("VIM", "CD2", "CD3D", "CD3E", "CD3G", "CD28", "CD8A", "GZMA", "PRF1", "NKG7", "PTPRC", "GZMB"),
  "Monocyte/Macrophage" = c("VIM", "CD14", "FCGR3A", "CD33", "ITGAX", "ITGAM", "CD4", "PTPRC", "LYZ"),
  "Epithelial" = c("EPCAM", "WFDC2", "CD24", "CDH1", "CLDN3", "CLDN4"),
  "Myofibroblast" = c("VIM", "ACTA2", "COL1A1", "COL3A1", "SERPINH1", "SDC1"),
  "Endothelial" = c("VIM", "EMCN", "CLEC14A", "CDH5", "PECAM1", "VWF", "SERPINH1", "IL3RA")
)

### Functions
assign_cell_type <- function(seurat_object, related_genes_df) {
  cell_types <- unique(related_genes_df$`Cell Type`)
  for (cell_type in cell_types) {
    markers <- related_genes_df$`Markers`[related_genes_df$`Cell Type` == cell_type]
    marker_expression <- rowMeans(FetchData(seurat_object, vars = markers)) > 1
    seurat_object$CellTypeExcelFile[marker_expression] <- cell_type
  }
  return(seurat_object)
}

assign_cluster_cell_type <- function(deg_results, markers) {
  cluster_summary <- data.frame()

  for (cluster in unique(deg_results$cluster)) {
    cluster_data <- deg_results[deg_results$cluster == cluster, ]

    scores <- sapply(names(markers), function(cell_type) {
      marker_genes <- markers[[cell_type]]
      relevant_genes <- cluster_data[cluster_data$gene %in% marker_genes, ]
      sum(relevant_genes$avg_log2FC, na.rm = TRUE)  # جمع LogFC
    })

    q1 <- quantile(scores, 0.25, na.rm = TRUE)
    q2 <- median(scores, na.rm = TRUE)
    q3 <- quantile(scores, 0.75, na.rm = TRUE)

    best_match <- names(which.max(scores))
    max_score <- max(scores, na.rm = TRUE)

    confidence <- ifelse(max_score > q3, "High", "Low")

    score_df <- as.data.frame(t(scores))
    colnames(score_df) <- names(scores)

    final_row <- cbind(cluster = cluster, score_df, final = best_match, max_score = max_score, Q1 = q1, Q2 = q2, Q3 = q3, confidence = confidence)
    cluster_summary <- rbind(cluster_summary, final_row)
  }

  return(cluster_summary)
}

####

expression_matrix <- Read10X(data.dir = path)
seurat_object <- CreateSeuratObject(counts = expression_matrix)

mito_genes <- grep("^MT-", rownames(seurat_object), value = TRUE)
seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, features = mito_genes)

if (Name == "HealthyPal2021") {
    seurat_object$CellName <- cells$cell_name
    seurat_object$SampleName <- cells$sample
    seurat_object$CellTypeMetaData <- cells$cell_type
    seurat_object$Complexity <- cells$complexity
    seurat_object$cell_cycle_phase <- cells$cell_cycle_phase
    seurat_object <- subset(seurat_object, subset = CellName %in% c(cells.selected$cell_name))
}

seurat_object$depthLog10 <- log10(seurat_object$nCount_RNA + 1)

seurat_object <- subset(seurat_object, subset = percent.mt < 12 & nCount_RNA > UMI & nCount_RNA < 40000)
seurat_object <- NormalizeData(seurat_object)
seurat_object <- FindVariableFeatures(seurat_object)
seurat_object <- ScaleData(seurat_object)
seurat_object <- RunPCA(seurat_object)

elbow <- ElbowPlot(seurat_object)
ggsave(paste0(res, "TNBC-", Name, "-Seurat-elbowplot.png"), plot = elbow, width = 8, height = 6, dpi = 300)

seurat_object <- RunUMAP(seurat_object, dims = 1:10)
umap_coords <- Embeddings(seurat_object, reduction = "umap")
seurat_object@meta.data$UMAP_1 <- umap_coords[,1]
seurat_object@meta.data$UMAP_2 <- umap_coords[,2]

seurat_object$CellTypeExcelFile <- "NA"
seurat_object <- assign_cell_type(seurat_object, related_genes_df)



excelType_counts <- table(seurat_object$CellTypeExcelFile)
excelType_labels <- paste0(names(excelType_counts), " (n=", excelType_counts, ")")

ExcelFile_CellType_umap <- DimPlot(seurat_object, reduction = "umap", group.by = "CellTypeExcelFile") +
  ggtitle("UMAP of Cell Types (ExcelFile)") +
  theme_minimal() +
  scale_color_manual(values = scales::hue_pal()(length(excelType_labels)), labels = excelType_labels)

umap_df <- as.data.frame(Embeddings(seurat_object, reduction = "umap"))
umap_depth_plot <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = seurat_object$depthLog10)) +
  geom_point(size = 0.5, alpha = 0.7) +
  theme_bw() +
  scale_color_viridis_c(option = "magma") +
  labs(title = "UMAP colored by Depth of Expression",
       color = "Depth (log10[x+1])",
       x = "UMAP 1",
       y = "UMAP 2") +
  theme(strip.text.y = element_text(angle = 0))

ggsave(paste0(res,"TNBC-", Name, "-Seurat-UMAP_Depth_of_Expression.png"), plot = umap_depth_plot, width = 8, height = 6, dpi = 300)
ggsave(paste0(res,"TNBC-",Name,"-Seurat-UMAP-ExcelFile-CellTypes.png"), plot = ExcelFile_CellType_umap, width = 8, height = 6, dpi = 300)

### Visual Inspection
## Clustring Cells
seurat_object <- FindNeighbors(seurat_object, dims = 1:10)
seurat_object <- FindClusters(seurat_object, resolution = 0.5)
seurat_cluster_umap <- DimPlot(seurat_object, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("UMAP of Seurat Clusters")
ggsave(paste0(res,"TNBC-",Name,"-Seurat-UMAP-Cluster.png"), plot = seurat_cluster_umap, width = 8, height = 6, dpi = 300)


# Observing Genes in Clusters

pdf(paste0(res,"TNBC-", Name, "-FeaturePlots-All-CellTypes.pdf"), width = 10, height = 8)

for (cell_type in names(cell_markers)) {
  gene_list <- cell_markers[[cell_type]]

  gene_list <- intersect(gene_list, rownames(seurat_object))

  featurePlot <- FeaturePlot(seurat_object, features = gene_list, reduction = "umap", ncol = 3) +
    ggtitle(paste("UMAP of Feature Plots -", cell_type)) +
    theme_minimal()

    ggsave(paste0(res, "TNBC-", Name, "-", gsub("/", "_", cell_type), "-FeaturePlots.png"), plot = featurePlot, width = 8, height = 6, dpi = 300)

  print(featurePlot)

}

dev.off()


# Finding DEGs in each cluster
cluster_markers <- FindAllMarkers(seurat_object, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(cluster_markers, paste0(res, "TNBC-", Name, "-Cluster-Markers.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

# Assigning to each Cluster
cluster_annotations <- assign_cluster_cell_type(cluster_markers, cell_markers)
seurat_object$cell_type_deg <- as.character(cluster_annotations$final[seurat_object$seurat_clusters])

seurat_celltype_umap <- DimPlot(seurat_object, reduction = "umap", group.by = "cell_type_deg", label.size = 4, label = TRUE) +
  ggtitle("UMAP of Cell Type Annotations with DEG")

ggsave(paste0(res, "TNBC-", Name, "-Seurat-UMAP-CellType-DEG.png"), plot = seurat_celltype_umap, width = 8, height = 6, dpi = 300)

write.table(cluster_annotations,
            file = paste0(res, "TNBC-", Name, "-cluster-annotation-data.tsv"),
            sep = "\t",
            quote = FALSE,
            col.names = NA)

write.table(seurat_object@meta.data,
            file = paste0(res, "TNBC-", Name, "-metadata.tsv"),
            sep = "\t",
            quote = FALSE,
            col.names = NA)

Selected.Barcodes <- subset(seurat_object@meta.data, cell_type_deg == 'Epithelial')$CellName
write.table(Selected.Barcodes, paste0(res, "TNBC-", Name, '-selected_barcodes.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)

# saveRDS(seurat_object, file = paste0(res, "TNBC-", Name, "-seurat_object.rds"))

