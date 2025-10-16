library(Seurat)
library(dplyr)
library(ggplot2)
library(readxl)

args <- commandArgs(trailingOnly = TRUE)
path <- args[1]
Name <- args[2]
res <- args[3]
ProjectName <- Name
excel_file_cell_type <- "../Data/OFlanaganTableS3_CellTypeAssignments.xlsx"

min_genes <- 500
max_genes <- 5000
max_mt <- 12
max_umi <- 40000
min_umi <- as.numeric(args[4])
min_cells_for_a_gene <- 5

cells <- read.table(paste0(path, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)

if (Name == "Gao2021") {
    cells.selected <- subset(cells, sample != "DCIS1")
} else if (Name == "Wu2021") {
    cells.selected <- subset(cells, disease == "TNBC" & treatment != "Treated")
} else if (Name == "Bassez2021") {
    cells.selected <- subset(cells, BC_type == "TNBC" & cohort == "treatment_naive")
} else if (Name == "Pal2021") {
    cells.selected <- cells[grepl("Triple_negative_", cells$cell_name), ]
} else if (Name == "HealthyPal2021") {
    cells <- read.table(paste0(path, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)
    write.table(cells$cell_name, paste0(path, 'barcodes.tsv'), sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)
    cells.selected <- cells[grepl("BRCA1_pre_neoplastic_", cells$cell_name), ]
} else {
    stop("Unknown dataset name")
}

related_genes <- read_excel(excel_file_cell_type)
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
      sum(relevant_genes$avg_log2FC, na.rm = TRUE)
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
seurat_object <- CreateSeuratObject(counts = expression_matrix, project = ProjectName)

mito_genes <- grep("^MT-", rownames(seurat_object), value = TRUE)
seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, features = mito_genes)

seurat_object$CellName <- cells$cell_name
seurat_object$SampleName <- cells$sample
seurat_object$CellTypeMetaData <- cells$cell_type
seurat_object$Complexity <- cells$complexity
seurat_object$cell_cycle_phase <- cells$cell_cycle_phase
seurat_object <- subset(seurat_object, subset = CellName %in% c(cells.selected$cell_name))

seurat_object$depthLog10 <- log10(seurat_object$nCount_RNA + 1)

# Create before filtering plot
vln_plot_before <- VlnPlot(seurat_object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) +
  theme_minimal() +
  ggtitle("VlnPlot of Seurat Object - Before Filtering")

# Apply filtering
seurat_object <- subset(seurat_object, subset = percent.mt < max_mt & nCount_RNA > min_umi & nCount_RNA < max_umi & nFeature_RNA > min_genes & nFeature_RNA < max_genes)

# Create after filtering plot
vln_plot_after <- VlnPlot(seurat_object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) +
  theme_minimal() +
  ggtitle("VlnPlot of Seurat Object - After Filtering")

# Combine plots and save as PDF
pdf(paste0(res, "TNBC-", Name, "-Seurat-VlnPlot-Combined.pdf"), width = 12, height = 8)
print(vln_plot_before)
print(vln_plot_after)
dev.off()

######## Count how many cells express each gene
counts_raw <- GetAssayData(seurat_object, layer = "counts")
gene_detected_cells <- rowSums(counts_raw > 0)
genes_to_keep <- names(gene_detected_cells[gene_detected_cells >= min_cells_for_a_gene])
seurat_object <- subset(seurat_object, features = genes_to_keep)
counts_filtered <- GetAssayData(seurat_object, layer = "counts")

df_before <- data.frame(n_cells = rowSums(counts_raw > 0))
df_after <- data.frame(n_cells = rowSums(counts_filtered > 0))

p1 <- ggplot(df_before, aes(x = n_cells)) + 
  geom_histogram(bins = 50, fill = "skyblue") + 
  ggtitle("Number of cells expressing each gene (before filtering)") +
  xlab("Cells per gene") + ylab("Number of genes")

p2 <- ggplot(df_after, aes(x = n_cells)) + 
  geom_histogram(bins = 50, fill = "tomato") + 
  ggtitle("Number of cells expressing each gene (after filtering)") +
  xlab("Cells per gene") + ylab("Number of genes")

pdf(paste0(res, "TNBC-", Name, "-ZeroInflated-Seurat-Gene-Expression-Histogram-Combined.pdf"), width = 12, height = 6)
print(p1 + p2)
dev.off()

############# 
seurat_object <- NormalizeData(seurat_object)
seurat_object <- FindVariableFeatures(seurat_object)
seurat_object <- ScaleData(seurat_object)
seurat_object <- RunPCA(seurat_object)

elbow <- ElbowPlot(seurat_object)
pdf(paste0(res, "TNBC-", Name, "-Seurat-elbowplot.pdf"), width = 8, height = 6)
print(elbow)
dev.off()

seurat_object <- RunUMAP(seurat_object, dims = 1:10)
umap_coords <- Embeddings(seurat_object, reduction = "umap")
seurat_object@meta.data$UMAP_1 <- umap_coords[,1]
seurat_object@meta.data$UMAP_2 <- umap_coords[,2]

seurat_object$CellTypeExcelFile <- "NA"
seurat_object <- assign_cell_type(seurat_object, related_genes_df)

seurat_object$Epithelial_Score <- rowMeans(FetchData(seurat_object, vars = epithelial_genes))
seurat_object$isEpithelialExcelFile <- ifelse(seurat_object$Epithelial_Score > 1, "Epithelial", "Other")

seurat_object$isEpithelial <- case_when(
  seurat_object$CellTypeMetaData %in% c("Malignant", "Epithelial") & seurat_object$isEpithelialExcelFile == "Epithelial" ~ "Epithelial (both)",
  !seurat_object$CellTypeMetaData %in% c("Malignant", "Epithelial") & seurat_object$isEpithelialExcelFile == "Epithelial" ~ "Epithelial (ExcelFile)",
  seurat_object$CellTypeMetaData %in% c("Malignant", "Epithelial") & seurat_object$isEpithelialExcelFile != "Epithelial" ~ "Epithelial (MetaData)",
  TRUE ~ "Other"
)

table(seurat_object$isEpithelial)

Selected.Barcodes.Excelfile <- subset(seurat_object, isEpithelial %in% c("Epithelial (both)", "Epithelial (ExcelFile)"))$CellName
Selected.Barcodes.MetaData <- subset(seurat_object, isEpithelial %in% c("Epithelial (both)", "Epithelial (MetaData)"))$CellName
Selected.Barcodes.Both <- subset(seurat_object, isEpithelial %in% c("Epithelial (both)"))$CellName

sample_counts <- table(seurat_object$SampleName)
sample_labels <- paste0(names(sample_counts), " (n=", sample_counts, ")")

isEpithelial_counts <- table(seurat_object$isEpithelial)
isEpithelial_labels <- paste0(names(isEpithelial_counts), " (n=", isEpithelial_counts, ")")

cellType_counts <- table(seurat_object$CellTypeMetaData)
cellType_labels <- paste0(names(cellType_counts), " (n=", cellType_counts, ")")

excelType_counts <- table(seurat_object$CellTypeExcelFile)
excelType_labels <- paste0(names(excelType_counts), " (n=", excelType_counts, ")")

Primary_Umap <- DimPlot(seurat_object, reduction = "umap", group.by = "SampleName") +
  ggtitle("UMAP of DataSet SampleNames") +
  theme_minimal() +
  scale_color_manual(values = scales::hue_pal()(length(sample_labels)), labels = sample_labels)

isEpithelial_umap <- DimPlot(seurat_object, reduction = "umap", group.by = "isEpithelial") +
  ggtitle("UMAP of Epithelial Cell (Epithelial Genes)") +
  theme_minimal() +
  scale_color_manual(values = scales::hue_pal()(length(isEpithelial_labels)), labels = isEpithelial_labels)

MetaData_CellType_umap <- DimPlot(seurat_object, reduction = "umap", group.by = "CellTypeMetaData") +
  ggtitle("UMAP of Cell Types (MetaData)") +
  theme_minimal() +
  scale_color_manual(values = scales::hue_pal()(length(cellType_labels)), labels = cellType_labels)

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

pdf(paste0(res,"TNBC-", Name, "-Seurat-UMAP_Depth_of_Expression.pdf"), width = 8, height = 6)
print(umap_depth_plot)
dev.off()

pdf(paste0(res,"TNBC-",Name,"-Seurat-Primary-UMAP.pdf"), width = 8, height = 6)
print(Primary_Umap)
dev.off()

pdf(paste0(res,"TNBC-",Name,"-Seurat-UMAP-ExcelFile-CellTypes.pdf"), width = 8, height = 6)
print(ExcelFile_CellType_umap)
dev.off()

pdf(paste0(res,"TNBC-",Name,"-Seurat-UMAP-EpithelialCells.pdf"), width = 8, height = 6)
print(isEpithelial_umap)
dev.off()

combined_plot <- (Primary_Umap | MetaData_CellType_umap) / (isEpithelial_umap | ExcelFile_CellType_umap)
pdf(paste0(res,"TNBC-",Name,"-UMAP-All-Combined.pdf"), width = 12, height = 12)
print(combined_plot)
dev.off()

### Visual Inspection

## Clustring Cells
seurat_object <- FindNeighbors(seurat_object, dims = 1:10)
seurat_object <- FindClusters(seurat_object, resolution = 0.5)
seurat_cluster_umap <- DimPlot(seurat_object, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("UMAP of Seurat Clusters")
pdf(paste0(res,"TNBC-",Name,"-Seurat-UMAP-Cluster.pdf"), width = 8, height = 6)
print(seurat_cluster_umap)
dev.off()


# Observing Genes in Clusters
#### Feature and Violin Plot

pdf(paste0(res,"TNBC-", "-FeaturePlots-All-CellTypes.pdf"), width = 10, height = 8)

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

pdf(paste0(res, "TNBC-", Name, "-Seurat-UMAP-CellType-DEG.pdf"), width = 8, height = 6)
print(seurat_celltype_umap)
dev.off()

combined_plot <- (umap_depth_plot | seurat_cluster_umap) / (isEpithelial_umap | seurat_celltype_umap)
pdf(paste0(res, "TNBC-", Name,"-UMAP-All-Combined-DEG.pdf"), width = 12, height = 12)
print(combined_plot)
dev.off()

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

Selected.Barcodes <- subset(seurat_object@meta.data, cell_type_deg == 'Epithelial')

cell_counts <- table(seurat_object$SampleName)
median_count <- median(cell_counts)
samples_to_keep <- names(cell_counts[cell_counts >= median_count])

message("Samples to keep: ", paste(Name, samples_to_keep, collapse = ", "))

high_count_samples <- subset(Selected.Barcodes, SampleName %in% samples_to_keep)
write.table(high_count_samples$CellName, paste0(res, 'TNBC-', Name, '-epithelials-', min_umi, 'UMI-HighCountSamples.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(Selected.Barcodes$CellName, paste0(res, 'TNBC-', Name, '-epithelials-', min_umi, 'UMI.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)

write.table(Selected.Barcodes.Excelfile, paste0(res, "TNBC-", Name, '-selected_barcodes_ExcelFile.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(Selected.Barcodes.MetaData, paste0(res, "TNBC-", Name, '-selected_barcodes_MetaData.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(Selected.Barcodes.Both, paste0(res, "TNBC-", Name, '-selected_barcodes_Both.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)

