
rm(list=ls())
library(BenchmarkDenoise)
library(caret)
library(phyloseq)


args <- commandArgs(trailingOnly=TRUE)
myseed <- as.integer(args[1])


input_data <- readRDS(sprintf("denoised_24_split/denoised_24_%d.rds", myseed))

train_labels <- input_data$train_labels
test_labels <- input_data$test_labels
train_count_original <- input_data$train_original
train_count_imputed <- simple_impute(train_count_original) |> t()
test_count_original <- input_data$test_original
test_count_imputed <- simple_impute(test_count_original) |> t()



aucs_df <- data.frame(train_auc=rep(0, 7),
                      lambda=rep(0, 7),
                      test_auc_original=rep(0, 7),
                      test_auc_denoised=rep(0, 7))

coefs_mat <- matrix(0, nrow=7, ncol=ncol(train_count_original))
rownames(aucs_df) <- rownames(coefs_mat) <- c("Original", "Denoise_4", "Denoise_5",
                                              "Denoise_6", "Denoise_7", "Denoise_8", "Denoise_9")
colnames(coefs_mat) <- colnames(train_count_original)


# lasso on original data

lasso_result <- fit_codalasso(y_train=train_labels, X_train=train_count_imputed,
                              y_test=test_labels, X_test=test_count_imputed,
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
  
  train_count_denoised <- input_data[[sprintf("train_denoised_%d", selected_id)]]
  test_count_denoised <- input_data[[sprintf("test_denoised_%d", selected_id)]]
  
  lasso_result_denoised_1 <- fit_codalasso(y_train=train_labels, X_train=train_count_denoised,
                                           y_test=test_labels, X_test=test_count_imputed,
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
saveRDS(output, file.path("codalasso_24_split", filename))


