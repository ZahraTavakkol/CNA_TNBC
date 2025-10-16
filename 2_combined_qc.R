library(ggplot2)
library(reshape2)
library(scales)

base_path <- '/home/zahrath/projects/def-kuzminel/zahrath/'
data_path <- paste0(base_path, 'Data/ProcessedData/')
output_path <- paste0(base_path, 'Outputs/Pipeline/QC/')

# UMIs <- c('1000UMI', '1500UMI', '2000UMI', '1000UMI_HighCountSamples', '1500UMI_HighCountSamples', '2000UMI_HighCountSamples')
UMIs <- c('1000UMI')
# names <- c('wu_pal_healthyPal_')
names <- c('healthyPal_pal_')
data <- readRDS(paste0(data_path, 'merged_data_', names[1], UMIs[1], '.rds'))
unique(data$info$sample)

for (name in names) {
    for (UMI in UMIs) {
        print(paste0(data_path, 'merged_data_', name, UMI, '.rds'))
        data <- readRDS(paste0(data_path, 'merged_data_', name, UMI, '.rds'))
        cutoff_range <- seq(-1, 100, 1)
        # 1) Gene totals
        gene_totals <- rowSums(data$ge[ , !(colnames(data$ge) %in% 'symbol') ])
        cutoff_counts <- c()
        for (cutoff in cutoff_range) {
            gene_totals_cutoff <- gene_totals[gene_totals > cutoff]
            cutoff_counts <- c(cutoff_counts, length(gene_totals_cutoff))
        }
        ggplot(data.frame(cutoff_range = cutoff_range, cutoff_counts = cutoff_counts), aes(x = cutoff_range, y = cutoff_counts)) +
            geom_bar(stat = "identity") +
            theme_minimal() +
            labs(x = "Cutoff", y = "Number of Genes",
                title = paste0("Gene Totals — ", UMI)) +
            geom_hline(yintercept = 0.7*cutoff_counts[1], linetype = "dashed", color = "red", label = "0.7 cutoff") +
            geom_hline(yintercept = 0.8*cutoff_counts[1], linetype = "dashed", color = "red", label = "0.8 cutoff") +
            geom_hline(yintercept = 0.9*cutoff_counts[1], linetype = "dashed", color = "blue", label = "0.9 cutoff")

        ggsave(paste0(output_path, 'gene_totals_', name, UMI, '.png'), width = 8, height = 6)

        # elbow method
        y <- as.numeric(cutoff_counts)
        x <- seq_along(y)

        # elbow: maximum distance from the line between the first and last point
        x1 <- 1;      y1 <- y[1]
        x2 <- length(y); y2 <- y[length(y)]
        den <- sqrt((y2 - y1)^2 + (x2 - x1)^2)
        d <- abs((y2 - y1)*x - (x2 - x1)*y + x2*y1 - y2*x1) / den

        knee_index  <- which.max(d)
        knee_cutoff <- y[knee_index]

        cat("knee_index =", knee_index, "\n")
        cat("knee_cutoff =", knee_cutoff, "\n")

        df <- data.frame(Index = x, Value = y)

        p <- ggplot(df, aes(Index, Value)) +
        geom_line() +
        geom_vline(xintercept = knee_index, linetype = "dashed", color = "red") +
        geom_hline(yintercept = knee_cutoff, linetype = "dashed", color = "blue") +
        scale_y_continuous(trans = "log10") +
        theme_minimal() +
        labs(title = "Knee plot (elbow method)",
            subtitle = paste0("knee index = ", knee_index, " | cutoff = ", signif(knee_cutoff, 6)),
            x = "Rank", y = "Value")

        ggsave(paste0(output_path, 'gene_totals_kneeplot_', name, UMI, '.png'), p, width = 8, height = 6, dpi = 300)


        # 2) Cell totals
        cell_totals <- colSums(data$ge[ , !(colnames(data$ge) %in% 'symbol') ])
        ggplot(data.frame(cell_totals = cell_totals), aes(x = cell_totals)) +
            geom_histogram(binwidth = 1000) +
            scale_y_continuous(labels = scales::comma) +
            theme_minimal() +
            labs(x = "Cell Total Counts", y = "Frequency",
                title = paste0("Cell Totals — ", UMI))
        ggsave(paste0(output_path, 'cell_totals_', name, UMI, '.png'), width = 8, height = 6)

        data$ge <- data$ge[gene_totals > 1, ]
        length(gene_totals)
        length(rownames(data$ge))
        saveRDS(data, paste0(data_path, 'merged_data_gene_totals_over_1_', name, UMI, '.rds'))
    }
}
