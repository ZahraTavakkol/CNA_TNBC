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

### Import all functions
files <- list.files(path = paste0(base_path, "scCNAutils/R"), pattern = "\\.R$", full.names = TRUE)
lapply(files, source)

input_path <- paste0(base_path, 'Data/Breast/')

path.healthyPal <- paste0(input_path, 'Data_Pal2021_Breast/Group0/')

sample_names <- c(
  'GSM4909255_N-N280-Epi',
  'GSM4909260_N-N1105-Epi',
  'GSM4909269_N-PM0342-Epi',
  'GSM4909256_N-PM0095-Epi',
  'GSM4909262_N-MH0064-Epi',
  'GSM4909273_N-MH275-Epi',
  'GSM4909258_N-NF-Epi',
  'GSM4909264_N-N1B-Epi',
  'GSM4909275_N-PM0372-Epi',
  'GSM4909259_N-NE-Epi',
  'GSM4909267_N-MH0023-Epi'
)

ge_list <- list()

for (sample in sample_names) {
  x <-  read_mtx(mtx_file = paste0(sample, '-matrix.mtx'), genes_file = 'genes.tsv', barcodes_file = paste0(sample, '-barcodes.tsv'), path = path.healthyPal)
  cells.x <- read.table(paste0(path.healthyPal, '/', sample, '-barcodes.tsv'), sep=",", header=FALSE, stringsAsFactors=FALSE)
  cells.x$sample <- sample
  cells.x$cell_name <- cells.x$V1
  ge_list <- extract_ge_list(ge_list, cells.x, x, 'healthyPal')
  print(paste0('extracted ', sample, ' from healthyPal'))
}

data = merge_samples(ge_list, sample_names=names(ge_list))
saveRDS(data, paste0(output_path, 'merged_data_healthyPal_group0', '.rds'))

