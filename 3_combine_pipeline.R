### Import all functions
base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
files <- list.files(path = paste0(base_path, 'scCNAutils/R'), pattern = "\\.R$", full.names = TRUE)
lapply(files, source)
library(dplyr)
library(ggplot2)

data_path <- paste0(base_path, 'Data/ProcessedData/')
output_path <- paste0(base_path, 'Outputs/Pipeline/Cancer/')
genes_coord = paste0(base_path, 'scCNAutils/coordinate/genes_GRCh38.coord.tsv')
centromere_path = '/home/zahrath/projects/def-kuzminel/zahrath/Data/centromere-position.tsv'
cell_cycle_path = paste0(base_path, 'scCNAutils/docs/cell-cycle-genes-tirosh2016.tsv')

# baseline_cells <- c('healthyPal')
# cancer_cells <- c('Gao')

baseline_cells <- c('GSM')
cancer_cells <- c('Pal')

metacell_sizes <- c(10, 30, 50)
# gamma=seq(.1,1.5,.2)
gamma <- c(0.3)
gammaTitle <- "0.3"
nreps=1
Name <- paste0('CN_', paste(baseline_cells, collapse="_"), '_', 'D_', paste(cancer_cells, collapse="_"))
chrs <- c(1:22,"X")
merge_type <- 'merged_data_gene_totals_over_1_healthyPal_pal_'
# UMIs <- c('1000UMI', '1000UMI_HighCountSamples', '1500UMI', '1500UMI_HighCountSamples', '2000UMI', '2000UMI_HighCountSamples')
UMIs <- c('1000UMI')
for (UMI in UMIs) {
    print(paste0('Processing UMI: ', UMI))
    print(paste0(data_path, merge_type, UMI, '.rds'))
    data <- readRDS(paste0(data_path, merge_type, UMI, '.rds'))

    print(paste0('Done with readRDS'))
    Prefix <- paste0(output_path, 'TNBC-', Name, '-', UMI, '-gamma', gammaTitle)
    # if (!file.exists(paste0(Prefix, '-cell.df.rds'))) {
    cell.df = auto_cna_signal(data$ge,
                            info_df =data$info,
                            chrs = chrs,
                            max_mito_prop=.12,
                            min_total_exp = as.numeric(sub('UMI.*', '', UMI)),
                            gamma=gamma, nreps=nreps,
                            genes_coord = genes_coord,
                            prefix=Prefix,
                            cell_cycle=cell_cycle_path,
                            rcpp =  FALSE, viz = "both", nb_cores = 64)
    saveRDS(cell.df, paste0(Prefix, '-cell.df.rds'))
    # } else {
    #     cell.df <- readRDS(paste0(Prefix, '-cell.df.rds'))
    # }
    print(paste0('Done with auto_cna_signal'))
    for (size in metacell_sizes) {
        print(paste0('Processing metacell_size: ', size))
        tryCatch({
            load(paste0(Prefix, '-ge-coord-norm.RData'))
            print(paste0('Done with load'))
            cna.df <- auto_cna_call(
                data, cell.df,
                chrs = chrs,
                centromeres = centromere_path,
                baseline_cells = cell.df$cell[grepl(paste(baseline_cells, collapse="|"), cell.df$cell)],
                metacell_size = size,
                prefix = paste0(Prefix, '-mt', size),
                rcpp = FALSE
                )
            saveRDS(cna.df, paste0(Prefix, '-mt', size, '-cna.df.rds'))
            message(paste("Done with metacell_size =", size))
        }, error = function(e) {
            message(paste("⚠️ Error with metacell_size =", size, ":", e$message))
        })
    }
}
