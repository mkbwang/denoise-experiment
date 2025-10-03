

rm(list=ls())

library(BenchmarkDenoise)
library(phyloseq)
library(caret)
library(ADAPT)
library(DFBM)


# load phyloseq object
phyasv_24 <- readRDS("ECC/phyasv_visit24.rds")


count_data <- otu_table(phyasv_24)@.Data
prevalences <- colMeans(count_data > 0)
marker_taxa <- colnames(count_data)[prevalences > 0.1]


metadata_24 <- sample_data(phyasv_24)
labels <- 1 * (metadata_24$CaseEver == "Case")
samples <- sample_names(phyasv_24)


count_data <- count_data[, marker_taxa]


count_normalized <- normalize(count_mat=count_data)


output <- list()
output$labels <- labels



for (j in 4:9){
  print(j)
  denoise_result <- dfbm(count_mat = count_normalized,
                         quantiles = seq(0.1, 0.9, 0.1),
                         increment=j/10,
                         max_K=6,
                         ignore=0.05,
                         interpolate=FALSE,
                         ncores=4)
  count_denoised <- denoise_result$denoised_counts
  rownames(count_denoised) <- rownames(count_normalized)
  colnames(count_denoised) <- colnames(count_normalized)
  output[[sprintf("denoised_%d", j)]] <- count_denoised
}


saveRDS(output, "ECC/denoised_24_combined/denoised_24.rds")


