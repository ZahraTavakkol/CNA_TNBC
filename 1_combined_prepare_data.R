library(dplyr)
library(ggplot2)

base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
output_path <- paste0(base_path, 'Data/ProcessedData/')

### Import all functions
files <- list.files(path = paste0(base_path, "scCNAutils/R"), pattern = "\\.R$", full.names = TRUE)
lapply(files, source)

input_path <- paste0(base_path, 'Data/Breast/')

## Cancer Path
path.pal <- paste0(input_path, 'Data_Pal2021_Breast/Group5/')
path.wu <- paste0(input_path, 'Data_Wu2021_Breast/')

cells.pal <- read.table(paste0(path.pal, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)
cells.wu <- read.table(paste0(path.wu, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)

## Healthy Path
path.Bassez <- paste0(input_path, 'Data_Bassez2021_Breast/')
path.Gao <- paste0(input_path, 'Data_Gao2021_Breast/Breast/')
path.healthyPal <- paste0(input_path, 'Data_Pal2021_Breast/Group1/')

cells.Bassez <- read.table(paste0(path.Bassez, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)
cells.Gao <- read.table(paste0(path.Gao, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)
cells.healthyPal <- read.table(paste0(path.healthyPal, 'Cells.csv'), sep=",", header=TRUE, stringsAsFactors=FALSE)

summary_deleted_cells <- list(
  wu = list(),
  pal = list(),
  Bassez = list(),
  Gao = list(),
  healthyPal = list()
)
## CNA Signal
## Wu Path
x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.wu)
summary_deleted_cells$wu$total <- dim(x)
data.wu <- x[,c('symbol', read.table(paste0(path.wu,'TNBC-Wu2021-epithelials-1000UMI.tsv'))$V1)]
saveRDS(data.wu, paste0(output_path, 'data.wu_1000UMI.rds'))
summary_deleted_cells$wu$after_1000UMI <- dim(data.wu)

data.wu <- x[,c('symbol', read.table(paste0(path.wu,'TNBC-Wu2021-epithelials-1000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.wu, paste0(output_path, 'data.wu_1000UMI_HighCountSamples.rds'))
summary_deleted_cells$wu$after_1000UMI_HighCountSamples <- dim(data.wu)

data.wu <- x[,c('symbol', read.table(paste0(path.wu,'TNBC-Wu2021-epithelials-1500UMI.tsv'))$V1)]
saveRDS(data.wu, paste0(output_path, 'data.wu_1500UMI.rds'))
summary_deleted_cells$wu$after_1500UMI <- dim(data.wu)

data.wu <- x[,c('symbol', read.table(paste0(path.wu,'TNBC-Wu2021-epithelials-1500UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.wu, paste0(output_path, 'data.wu_1500UMI_HighCountSamples.rds'))
summary_deleted_cells$wu$after_1500UMI_HighCountSamples <- dim(data.wu)

data.wu <- x[,c('symbol', read.table(paste0(path.wu,'TNBC-Wu2021-epithelials-2000UMI.tsv'))$V1)]
saveRDS(data.wu, paste0(output_path, 'data.wu_2000UMI.rds'))
summary_deleted_cells$wu$after_2000UMI <- dim(data.wu)

data.wu <- x[,c('symbol', read.table(paste0(path.wu,'TNBC-Wu2021-epithelials-2000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.wu, paste0(output_path, 'data.wu_2000UMI_HighCountSamples.rds'))
summary_deleted_cells$wu$after_2000UMI_HighCountSamples <- dim(data.wu)

## Pal Path
x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.pal)
summary_deleted_cells$pal$total <- dim(x)
data.pal <- x[,c('symbol', read.table(paste0(path.pal,'TNBC-Pal2021-epithelials-1000UMI.tsv'))$V1)]
saveRDS(data.pal, paste0(output_path, 'data.pal_1000UMI.rds'))
summary_deleted_cells$pal$after_1000UMI <- dim(data.pal)
data.pal <- x[,c('symbol', read.table(paste0(path.pal,'TNBC-Pal2021-epithelials-1000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.pal, paste0(output_path, 'data.pal_1000UMI_HighCountSamples.rds'))
summary_deleted_cells$pal$after_1000UMI_HighCountSamples <- dim(data.pal)

data.pal <- x[,c('symbol', read.table(paste0(path.pal,'TNBC-Pal2021-epithelials-1500UMI.tsv'))$V1)]
saveRDS(data.pal, paste0(output_path, 'data.pal_1500UMI.rds'))
summary_deleted_cells$pal$after_1500UMI <- dim(data.pal)

data.pal <- x[,c('symbol', read.table(paste0(path.pal,'TNBC-Pal2021-epithelials-1500UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.pal, paste0(output_path, 'data.pal_1500UMI_HighCountSamples.rds'))
summary_deleted_cells$pal$after_1500UMI_HighCountSamples <- dim(data.pal)

data.pal <- x[,c('symbol', read.table(paste0(path.pal,'TNBC-Pal2021-epithelials-2000UMI.tsv'))$V1)]
saveRDS(data.pal, paste0(output_path, 'data.pal_2000UMI.rds'))
summary_deleted_cells$pal$after_2000UMI <- dim(data.pal)

data.pal <- x[,c('symbol', read.table(paste0(path.pal,'TNBC-Pal2021-epithelials-2000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.pal, paste0(output_path, 'data.pal_2000UMI_HighCountSamples.rds'))
summary_deleted_cells$pal$after_2000UMI_HighCountSamples <- dim(data.pal)

## Healthy Path
## Bassez Path
x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.Bassez)
summary_deleted_cells$Bassez$total <- dim(x)
data.Bassez <- x[,c('symbol', read.table(paste0(path.Bassez,'TNBC-Bassez2021-epithelials-1000UMI.tsv'))$V1)]
saveRDS(data.Bassez, paste0(output_path, 'data.Bassez_1000UMI.rds'))
summary_deleted_cells$Bassez$after_1000UMI <- dim(data.Bassez)

data.Bassez <- x[,c('symbol', read.table(paste0(path.Bassez,'TNBC-Bassez2021-epithelials-1500UMI.tsv'))$V1)]
saveRDS(data.Bassez, paste0(output_path, 'data.Bassez_1500UMI.rds'))
summary_deleted_cells$Bassez$after_1500UMI <- dim(data.Bassez)

data.Bassez <- x[,c('symbol', read.table(paste0(path.Bassez,'TNBC-Bassez2021-epithelials-2000UMI.tsv'))$V1)]
saveRDS(data.Bassez, paste0(output_path, 'data.Bassez_2000UMI.rds'))
summary_deleted_cells$Bassez$after_2000UMI <- dim(data.Bassez)

data.Bassez <- x[,c('symbol', read.table(paste0(path.Bassez,'TNBC-Bassez2021-epithelials-1000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.Bassez, paste0(output_path, 'data.Bassez_1000UMI_HighCountSamples.rds'))
summary_deleted_cells$Bassez$after_1000UMI_HighCountSamples <- dim(data.Bassez)

data.Bassez <- x[,c('symbol', read.table(paste0(path.Bassez,'TNBC-Bassez2021-epithelials-1500UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.Bassez, paste0(output_path, 'data.Bassez_1500UMI_HighCountSamples.rds'))
summary_deleted_cells$Bassez$after_1500UMI_HighCountSamples <- dim(data.Bassez)

data.Bassez <- x[,c('symbol', read.table(paste0(path.Bassez,'TNBC-Bassez2021-epithelials-2000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.Bassez, paste0(output_path, 'data.Bassez_2000UMI_HighCountSamples.rds'))
summary_deleted_cells$Bassez$after_2000UMI_HighCountSamples <- dim(data.Bassez)

## Gao Path
x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.Gao)
summary_deleted_cells$Gao$total <- dim(x)
data.Gao <- x[,c('symbol', read.table(paste0(path.Gao,'TNBC-Gao2021-epithelials-1000UMI.tsv'))$V1)]
saveRDS(data.Gao, paste0(output_path, 'data.Gao_1000UMI.rds'))
summary_deleted_cells$Gao$after_1000UMI <- dim(data.Gao)

data.Gao <- x[,c('symbol', read.table(paste0(path.Gao,'TNBC-Gao2021-epithelials-1500UMI.tsv'))$V1)]
saveRDS(data.Gao, paste0(output_path, 'data.Gao_1500UMI.rds'))
summary_deleted_cells$Gao$after_1500UMI <- dim(data.Gao)

data.Gao <- x[,c('symbol', read.table(paste0(path.Gao,'TNBC-Gao2021-epithelials-2000UMI.tsv'))$V1)]
saveRDS(data.Gao, paste0(output_path, 'data.Gao_2000UMI.rds'))
summary_deleted_cells$Gao$after_2000UMI <- dim(data.Gao)

data.Gao <- x[,c('symbol', read.table(paste0(path.Gao,'TNBC-Gao2021-epithelials-1000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.Gao, paste0(output_path, 'data.Gao_1000UMI_HighCountSamples.rds'))
summary_deleted_cells$Gao$after_1000UMI_HighCountSamples <- dim(data.Gao)

data.Gao <- x[,c('symbol', read.table(paste0(path.Gao,'TNBC-Gao2021-epithelials-1500UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.Gao, paste0(output_path, 'data.Gao_1500UMI_HighCountSamples.rds'))
summary_deleted_cells$Gao$after_1500UMI_HighCountSamples <- dim(data.Gao)

data.Gao <- x[,c('symbol', read.table(paste0(path.Gao,'TNBC-Gao2021-epithelials-2000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.Gao, paste0(output_path, 'data.Gao_2000UMI_HighCountSamples.rds'))

## HealthyPal Path
x <-  read_mtx(mtx_file = 'matrix.mtx', genes_file = "genes.tsv", barcodes_file = "barcodes.tsv", path = path.healthyPal)
summary_deleted_cells$healthyPal$total <- dim(x)
data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-1000UMI.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_1000UMI.rds'))
summary_deleted_cells$healthyPal$after_1000UMI <- dim(data.healthyPal)

data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-1500UMI.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_1500UMI.rds'))  
summary_deleted_cells$healthyPal$after_1500UMI <- dim(data.healthyPal)

data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-2000UMI.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_2000UMI.rds'))
summary_deleted_cells$healthyPal$after_2000UMI <- dim(data.healthyPal)

data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-1000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_1000UMI_HighCountSamples.rds'))
summary_deleted_cells$healthyPal$after_1000UMI_HighCountSamples <- dim(data.healthyPal)

data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-1500UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_1500UMI_HighCountSamples.rds'))
summary_deleted_cells$healthyPal$after_1500UMI_HighCountSamples <- dim(data.healthyPal)

data.healthyPal <- x[,c('symbol', read.table(paste0(path.healthyPal,'TNBC-HealthyPal2021-epithelials-2000UMI-HighCountSamples.tsv'))$V1)]
saveRDS(data.healthyPal, paste0(output_path, 'data.healthyPal_2000UMI_HighCountSamples.rds'))
summary_deleted_cells$healthyPal$after_2000UMI_HighCountSamples <- dim(data.healthyPal)

saveRDS(summary_deleted_cells, paste0(output_path, 'summary_deleted_cells.rds'))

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

for (UMI in c('1000UMI', '1500UMI', '2000UMI', '1000UMI_HighCountSamples', '1500UMI_HighCountSamples', '2000UMI_HighCountSamples')) {
  data.wu <- readRDS(paste0(output_path, 'data.wu_', UMI, '.rds'))
  data.pal <- readRDS(paste0(output_path, 'data.pal_', UMI, '.rds'))
  data.Bassez <- readRDS(paste0(output_path, 'data.Bassez_', UMI, '.rds'))
  data.Gao <- readRDS(paste0(output_path, 'data.Gao_', UMI, '.rds'))
  data.healthyPal <- readRDS(paste0(output_path, 'data.healthyPal_', UMI, '.rds'))

  ge_list <- extract_ge_list(list(), cells.wu, data.wu, 'pal')
  # ge_list <- extract_ge_list(ge_list, cells.pal, data.pal, 'pal')
  # ge_list <- extract_ge_list(ge_list, cells.Bassez, data.Bassez, 'Bassez')
  # ge_list <- extract_ge_list(ge_list, cells.Gao, data.Gao, 'Gao')
  ge_list <- extract_ge_list(ge_list, cells.healthyPal, data.healthyPal, 'healthyPal')

  data = merge_samples(ge_list, sample_names=names(ge_list))
  saveRDS(data, paste0(output_path, 'merged_data_pal_healthyPal_', UMI, '.rds'))
  print(paste0('merged_data_pal_healthyPal_', UMI, ' saved'))

  ge_list <- extract_ge_list(list(), cells.wu, data.wu, 'wu')
  ge_list <- extract_ge_list(ge_list, cells.healthyPal, data.healthyPal, 'healthyPal')

  data = merge_samples(ge_list, sample_names=names(ge_list))
  saveRDS(data, paste0(output_path, 'merged_data_wu_healthyPal_', UMI, '.rds'))
  print(paste0('merged_data_wu_healthyPal_', UMI, ' saved'))


  ge_list <- extract_ge_list(list(), cells.Bassez, data.Bassez, 'Bassez')
  ge_list <- extract_ge_list(ge_list, cells.healthyPal, data.healthyPal, 'healthyPal')

  data = merge_samples(ge_list, sample_names=names(ge_list))
  saveRDS(data, paste0(output_path, 'merged_data_Bassez_healthyPal_', UMI, '.rds'))
  print(paste0('merged_data_Bassez_healthyPal_', UMI, ' saved'))

  ge_list <- extract_ge_list(list(), cells.Gao, data.Gao, 'Gao')
  ge_list <- extract_ge_list(ge_list, cells.healthyPal, data.healthyPal, 'healthyPal')

  data = merge_samples(ge_list, sample_names=names(ge_list))
  saveRDS(data, paste0(output_path, 'merged_data_Gao_healthyPal_', UMI, '.rds'))
  print(paste0('merged_data_Gao_healthyPal_', UMI, ' saved'))
  }
