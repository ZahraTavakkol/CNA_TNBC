library(dplyr)
library(ggplot2)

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

base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
output_path <- paste0(base_path, 'Data/ProcessedData/')
UMI <- 1000

### Import all functions
files <- list.files(path = paste0(base_path, "scCNAutils/R"), pattern = "\\.R$", full.names = TRUE)
lapply(files, source)

input_path <- paste0(base_path, 'Data/Breast/')
pal_path <- paste0(input_path, 'Data_Pal2021_Breast/Group5/')

healthyPal_path <- paste0(input_path, 'Data_Pal2021_Breast/Group0/')
healthyPal <- readRDS(paste0(output_path, 'merged_data_healthyPal_group0.rds'))

pal <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = pal_path)
pal <- pal[,c('symbol', read.table(paste0(pal_path,'TNBC-Pal2021-epithelials-', UMI, 'UMI.tsv'))$V1)]
pal.cells <- read.table(paste0(pal_path, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)

names(healthyPal$info) <- c('cell_name', 'orig.cell', 'sample')
ge_list <- extract_ge_list(list(), healthyPal$info, healthyPal$ge, 'healthyPal')
ge_list <- extract_ge_list(ge_list, pal.cells, pal, 'pal')

data = merge_samples(ge_list, sample_names=names(ge_list))
saveRDS(data, paste0(output_path, 'merged_data_healthyPal_pal_', UMI, 'UMI.rds'))
