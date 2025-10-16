library(Seurat)
library(dplyr)
library(ggplot2)
library(readxl)

args <- commandArgs(trailingOnly = TRUE)
base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
data_path <- paste0(base_path, 'Data/ProcessedData/')
output_path <- paste0(base_path, 'Outputs/Pipeline/Cancer/')
excel_file_cell_type <- paste0(base_path, 'Data/OFlanaganTableS3_CellTypeAssignments.xlsx')

min_genes <- 500
max_genes <- 5000
max_mt <- 12
max_umi <- 40000
min_umi <- 1000
min_cells_for_a_gene <- 2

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

####

# expression_matrix <- Read10X(data.dir = path)
expression_matrix <- readRDS(paste0(data_path, 'merged_data_healthyPal_group0.rds'))
cells <- expression_matrix$info
head(cells)
expression_matrix <- expression_matrix$ge
head(expression_matrix)
seurat_object <- CreateSeuratObject(counts = expression_matrix, project = "HealthyPal_Group0")

mito_genes <- grep("^MT-", rownames(seurat_object), value = TRUE)
seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, features = mito_genes)

seurat_object$CellName <- cells$cell
seurat_object$SampleName <- cells$sample
seurat_object$depthLog10 <- log10(seurat_object$nCount_RNA + 1)

# Apply filtering
seurat_object <- subset(seurat_object, subset = percent.mt < max_mt & nCount_RNA > min_umi & nCount_RNA < max_umi & nFeature_RNA > min_genes & nFeature_RNA < max_genes)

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

pdf(paste0(output_path, "HealthyPal_Group0-ZeroInflated-Seurat-Gene-Expression-Histogram-Combined.pdf"), width = 12, height = 6)
print(p1 + p2)
dev.off()

############# 
seurat_object <- NormalizeData(seurat_object)
seurat_object <- FindVariableFeatures(seurat_object)
seurat_object <- ScaleData(seurat_object)
seurat_object <- RunPCA(seurat_object)

elbow <- ElbowPlot(seurat_object)
pdf(paste0(output_path, "HealthyPal_Group0-Seurat-elbowplot.pdf"), width = 8, height = 6)
print(elbow)
dev.off()

seurat_object <- RunUMAP(seurat_object, dims = 1:10)
umap_coords <- Embeddings(seurat_object, reduction = "umap")
seurat_object@meta.data$UMAP_1 <- umap_coords[,1]
seurat_object@meta.data$UMAP_2 <- umap_coords[,2]

sample_counts <- table(seurat_object$SampleName)
sample_labels <- paste0(names(sample_counts), " (n=", sample_counts, ")")

Primary_Umap <- DimPlot(seurat_object, reduction = "umap", group.by = "SampleName") +
  ggtitle("UMAP of DataSet SampleNames") +
  theme_minimal() +
  scale_color_manual(values = scales::hue_pal()(length(sample_labels)), labels = sample_labels)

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

pdf(paste0(output_path, "HealthyPal_Group0-Seurat-UMAP_Depth_of_Expression.pdf"), width = 8, height = 6)
print(umap_depth_plot)
dev.off()

pdf(paste0(output_path, "HealthyPal_Group0-Seurat-Primary-UMAP.pdf"), width = 8, height = 6)
print(Primary_Umap)
dev.off()

write.table(seurat_object@meta.data,
            file = paste0(output_path, "HealthyPal_Group0-metadata.tsv"),
            sep = "\t",
            quote = FALSE,
            col.names = NA)

write.table(seurat_object@meta.data,
            file = paste0(output_path, "HealthyPal_Group0-metadata.tsv"),
            sep = "\t",
            quote = FALSE,
            col.names = NA)


cell_counts <- table(seurat_object$SampleName)
median_count <- median(cell_counts)
samples_to_keep <- names(cell_counts[cell_counts >= median_count*0.3])

message("Samples to keep: ", paste("HealthyPal_Group0", samples_to_keep, collapse = ", "))

high_count_samples <- subset(seurat_object@meta.data, SampleName %in% samples_to_keep)
write.table(high_count_samples$CellName, paste0(output_path, 'HealthyPal_Group0-epithelials-', min_umi, 'UMI-HighCountSamples.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(seurat_object@meta.data$CellName, paste0(output_path, 'HealthyPal_Group0-epithelials-', min_umi, 'UMI.tsv'), row.names=FALSE, col.names=FALSE, quote=FALSE)
