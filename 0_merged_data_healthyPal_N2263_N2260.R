library(dplyr)
library(ggplot2)

base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
output_path <- paste0(base_path, 'Data/ProcessedData/')

### Import all functions
files <- list.files(path = paste0(base_path, "scCNAutils/R"), pattern = "\\.R$", full.names = TRUE)
lapply(files, source)

input_path <- paste0(base_path, 'Data/Breast/')

path.healthyPal <- paste0(input_path, 'Data_Pal2021_Breast/Group1/')
cells.healthyPal <- read.table(paste0(path.healthyPal, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)

path.N2263 <- paste0(input_path, 'N2263.outs/')
cells.N2263 <- read.table(paste0(path.N2263, 'barcodes.tsv'), sep=",", header=FALSE, stringsAsFactors=FALSE)
cells.N2263$sample <- 'N2263'
cells.N2263$cell_name <- cells.N2263$V1

path.N2260 <- paste0(input_path, 'N2260.outs/')
cells.N2260 <- read.table(paste0(path.N2260, 'barcodes.tsv'), sep=",", header=FALSE, stringsAsFactors=FALSE)
cells.N2260$sample <- 'N2260'
cells.N2260$cell_name <- cells.N2260$V1

UMI <- 500

function_totals <- function(x, name) {  
    # Cell totals
    cell_totals <- colSums(x[ , !(colnames(x) %in% 'symbol') ])
    filtered_cell_totals <- cell_totals[cell_totals < 40000]

    # Plot for all cell totals
    p1 <- ggplot(data.frame(cell_totals = cell_totals), aes(x = cell_totals)) +
        geom_histogram(binwidth = 1000) +
        scale_y_continuous(labels = scales::comma) +
        theme_minimal() +
        labs(x = "Cell Total Counts", y = "Frequency",
            title = paste0("Cell Totals (sum over all genes in a cell) — ", name)) +
        geom_vline(xintercept = median(cell_totals), linetype = "dashed", color = "red") +
        geom_vline(xintercept = mean(cell_totals), linetype = "dashed", color = "blue") +
        annotate("text",
           x = median(cell_totals),
           y = 20,             
           label = paste0("Median: ", median(cell_totals)),
           color = "red",
           angle = 90,         
           vjust = -0.5) +
        annotate("text",
           x = mean(cell_totals),
           y = 20,             
           label = paste0("Mean: ", mean(cell_totals)),
           color = "blue",
           angle = 90,         
           vjust = -0.5)
    ggsave(paste0(base_path, 'Outputs/Pipeline/QC/', 'cell_totals_', name, '.png'), p1, width = 8, height = 6)

    # Plot for filtered cell totals
    p2 <- ggplot(data.frame(cell_totals = filtered_cell_totals), aes(x = cell_totals)) +
        geom_histogram(binwidth = 1000) +
        scale_y_continuous(labels = scales::comma) +
        theme_minimal() +
        labs(x = "Cell Total Counts", y = "Frequency",
            title = paste0("Cell Totals (sum over all genes in a cell) — ", name)) +
        geom_vline(xintercept = median(filtered_cell_totals), linetype = "dashed", color = "red") +
        geom_vline(xintercept = mean(filtered_cell_totals), linetype = "dashed", color = "blue") +
        annotate("text",
            x = median(filtered_cell_totals),
            y = 20,             
            label = paste0("Median: ", median(filtered_cell_totals)),
            color = "red",
            angle = 90,         
            vjust = -0.5) +
        annotate("text",
            x = mean(filtered_cell_totals),
            y = 20,             
            label = paste0("Mean: ", mean(filtered_cell_totals)),
            color = "blue",
            angle = 90,         
            vjust = -0.5)
    ggsave(paste0(base_path, 'Outputs/Pipeline/QC/', 'cell_totals_filtered_', name, '.png'), p2, width = 8, height = 6)

    # Gene totals
    cutoff_range <- seq(-1, 100, 1)
    gene_totals <- rowSums(x[ , !(colnames(x) %in% 'symbol') ])
    cutoff_counts <- c()
    for (cutoff in cutoff_range) {
        gene_totals_cutoff <- gene_totals[gene_totals > cutoff]
        cutoff_counts <- c(cutoff_counts, length(gene_totals_cutoff))
    }
    p3 <- ggplot(data.frame(cutoff_range = cutoff_range, cutoff_counts = cutoff_counts), aes(x = cutoff_range, y = cutoff_counts)) +
        geom_bar(stat = "identity") +
        theme_minimal() +
        labs(x = "Cutoff", y = "Number of Genes",
            title = paste0("Gene Totals — ", name)) +
        geom_hline(yintercept = 0.7*cutoff_counts[1], linetype = "dashed", color = "red") +
        geom_hline(yintercept = 0.8*cutoff_counts[1], linetype = "dashed", color = "red") +
        geom_hline(yintercept = 0.9*cutoff_counts[1], linetype = "dashed", color = "blue")

    ggsave(paste0(base_path, 'Outputs/Pipeline/QC/', 'gene_totals_', name, '.png'), p3, width = 8, height = 6)
}

x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.healthyPal)
data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-', UMI, 'UMI.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_', UMI, 'UMI.rds'))
function_totals(x, 'healthyPal')
function_totals(data.healthyPal, 'healthyPal-500UMI')

x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.N2263)
data.N2263 <- x[,c('symbol', read.table(paste0(path.N2263,'TNBC-N2263-epithelials-', UMI, 'UMI.tsv'))$V1)]
saveRDS(data.N2263, paste0(output_path, 'data.N2263_', UMI, 'UMI.rds'))
function_totals(x, 'N2263')
function_totals(data.N2263, 'N2263-500UMI')

x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.N2260)
data.N2260 <- x[,c('symbol', read.table(paste0(path.N2260,'TNBC-N2260-epithelials-', UMI, 'UMI.tsv'))$V1)]
saveRDS(data.N2260, paste0(output_path, 'data.N2260_', UMI, 'UMI.rds'))

extract_ge_list <- function(ge_list, cells, data, name) {
  sample_names <- unique(cells$sample)
  for (samp in sample_names) {
    cells_in_sample <- cells$cell_name[cells$sample == samp]
    if (any(cells_in_sample %in% colnames(data))) {
      ge_list[[paste0(name, '_', samp)]] <- data[, colnames(data) %in% c(cells_in_sample, "symbol"), drop = FALSE]
    }
  }
  return(ge_list)
}

data.healthyPal <- readRDS(paste0(output_path, 'data.healthyPal_', UMI, 'UMI.rds'))
data.N2263 <- readRDS(paste0(output_path, 'data.N2263_', UMI, 'UMI.rds'))
data.N2260 <- readRDS(paste0(output_path, 'data.N2260_', UMI, 'UMI.rds'))

ge_list <- extract_ge_list(list(), cells.healthyPal, data.healthyPal, 'healthyPal')
ge_list <- extract_ge_list(ge_list, cells.N2263, data.N2263, 'N2263')
ge_list <- extract_ge_list(ge_list, cells.N2260, data.N2260, 'N2260')

data = merge_samples(ge_list, sample_names=names(ge_list))
saveRDS(data, paste0(output_path, 'merged_data_healthyPal_N2263_N2260_', UMI, 'UMI.rds'))
print(paste0('merged_data_healthyPal_N2263_N2260_', UMI, 'UMI saved'))

