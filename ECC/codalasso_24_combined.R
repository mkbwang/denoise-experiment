
rm(list=ls())
library(BenchmarkDenoise)
library(phyloseq)
library(caret)


args <- commandArgs(trailingOnly=TRUE)
myseed <- as.integer(args[1])

phyasv_24 <- readRDS("phyasv_visit24.rds")
metadata_24 <- sample_data(phyasv_24)
count_data <- otu_table(phyasv_24)@.Data
prevalences <- colMeans(count_data > 0)
marker_taxa <- colnames(count_data)[prevalences > 0.1]

count_data <- count_data[, marker_taxa]
count_normalized <- normalize(count_mat=count_data)
count_normalized_imputed <- simple_impute(count_normalized) |> t()

labels <- 1 * (metadata_24$CaseEver == "Case")
input_data <- readRDS("denoised_24_combined/denoised_24.rds")


set.seed(myseed)
train_ids <- createDataPartition(y=as.factor(labels), p=0.6, list=FALSE)


train_labels <- labels[train_ids]
test_labels <- labels[-train_ids]
train_original <- count_normalized_imputed[train_ids, ]
test_original <- count_normalized_imputed[-train_ids, ]


aucs_df <- data.frame(train_auc=rep(0, 7),
                      lambda=rep(0, 7),
                      test_auc_original=rep(0, 7),
                      test_auc_denoised=rep(0, 7))

coefs_mat <- matrix(0, nrow=7, ncol=ncol(count_normalized_imputed))
rownames(aucs_df) <- rownames(coefs_mat) <- c("Original", "Denoise_4", "Denoise_5",
                                              "Denoise_6", "Denoise_7", "Denoise_8", "Denoise_9")
colnames(coefs_mat) <- colnames(count_normalized_imputed)


# lasso on original data

lasso_result <- fit_codalasso(y_train=train_labels, X_train=train_original,
                              y_test=test_labels, X_test=test_original,
                              lambdas=seq(0.1, 0.5, 0.1),
                              seed=myseed)

aucs_df$train_auc[1] <- lasso_result$train_auc
aucs_df$test_auc_original[1] <- aucs_df$test_auc_denoised[1] <- lasso_result$test_auc
aucs_df$lambda[1] <- lasso_result$lambda
coefs_mat[1, ] <- lasso_result$coefs



# lasso on denoised data
for (j in 1:6){
  
  print(j)
  selected_id <- j+3
  
  denoised_count <- input_data[[sprintf("denoised_%d", selected_id)]]
  train_count_denoised <- denoised_count[train_ids, ]
  test_count_denoised <- denoised_count[-train_ids, ]
  
  lasso_result_denoised_1 <- fit_codalasso(y_train=train_labels, X_train=train_count_denoised,
                                           y_test=test_labels, X_test=test_original,
                                           lambdas=seq(0.1, 0.5, 0.1),
                                           seed=myseed)
  
  lasso_result_denoised_2 <- fit_codalasso(y_train=train_labels, X_train=train_count_denoised,
                                           y_test=test_labels, X_test=test_count_denoised,
                                           lambdas=seq(0.1, 0.5, 0.1),
                                           seed=myseed)
  
  aucs_df$train_auc[j+1] <- lasso_result_denoised_1$train_auc
  aucs_df$lambda[j+1] <- lasso_result_denoised_1$lambda
  aucs_df$test_auc_original[j+1] <- lasso_result_denoised_1$test_auc
  aucs_df$test_auc_denoised[j+1] <- lasso_result_denoised_2$test_auc
  coefs_mat[j+1, ] <- lasso_result_denoised_1$coefs
  
}

aucs_df$seed <- myseed
output <- list(aucs_df=aucs_df,
               coefs_mat=coefs_mat)

filename <- sprintf("performance_24_%d.rds", myseed)
saveRDS(output, file.path("codalasso_24_combined", filename))


