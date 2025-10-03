
rm(list=ls())
library(BenchmarkDenoise)

library(ComplexHeatmap)
library(circlize)

# colors <- c("#1b4f72", "#4a7c59", "#7e1e9c", "#663399", "#d35400", "#444444")
# names(colors) <- unique(oral_metadata$HMP_BODY_SUBSITE)

# col_annotation <- HeatmapAnnotation(
#   df = data.frame(Category=oral_metadata$HMP_BODY_SUBSITE),
#   col=list(Category=colors)
# )

col_fun <- colorRamp2(c(0, 2), c("#FFFFFF", "#AA0000"))

mean_mat <- read.csv("parametric_simulation/data/zinb/mean_zinb_n50.csv", row.names=1)
log_mean_mat <- log10(mean_mat + 1)


save_heatmap(X=as.matrix(log_mean_mat),
             entry_name="Log Count",
             filename="parametric_simulation/simulation_truth.png",
             rowannot=NULL,
             colannot=NULL,
             cmap=col_fun,
             width=8, height=12)

mat_10 <- read.csv("parametric_simulation/data/zinb/sim_count_zinb_n50_d10_1.csv", row.names=1) |> 
  as.matrix()
log_mat_10 <- log10(mat_10 + 1)
save_heatmap(X=as.matrix(log_mat_10),
             entry_name="Log Count",
             filename="parametric_simulation/simulation_10.png",
             rowannot=NULL,
             colannot=NULL,
             cmap=col_fun,
             width=8, height=12)


mat_5 <- read.csv("parametric_simulation/data/zinb/sim_count_zinb_n50_d5_1.csv", row.names=1) |> 
  as.matrix()
log_mat_5 <- log10(mat_5 + 1)
save_heatmap(X=as.matrix(log_mat_5),
             entry_name="Log Count",
             filename="parametric_simulation/simulation_5.png",
             rowannot=NULL,
             colannot=NULL,
             cmap=col_fun,
             width=8, height=12)

mat_2 <- read.csv("parametric_simulation/data/zinb/sim_count_zinb_n50_d2_1.csv", row.names=1) |> 
  as.matrix()
log_mat_2 <- log10(mat_2 + 1)
save_heatmap(X=as.matrix(log_mat_2),
             entry_name="Log Count",
             filename="parametric_simulation/simulation_2.png",
             rowannot=NULL,
             colannot=NULL,
             cmap=col_fun,
             width=8, height=12)




mat_1 <- read.csv("parametric_simulation/data/zinb/sim_count_zinb_n50_d1_1.csv", row.names=1) |> 
  as.matrix()
log_mat_1 <- log10(mat_1 + 1)
save_heatmap(X=as.matrix(log_mat_1),
             entry_name="Log Count",
             filename="parametric_simulation/simulation_1.png",
             rowannot=NULL,
             colannot=NULL,
             cmap=col_fun,
             width=8, height=12)


folder <- "parametric_simulation/competitors"

truth <- read.csv(file.path("parametric_simulation", "data", "zinb",
                            "mean_zinb_n50.csv"),
                  row.names=1) |> t()

dispersions <- c(10, 5, 2, 1)
dispersion <- 10
original_performance <- data.frame(Dispersion=dispersions,
                                   Frobenius=0,
                                   bray_curtis=0,
                                   KL = 0,
                                   Correlation=0,
                                   CoefVar=0)
original_performance$Type <- "Original"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  KL <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("sim_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    simulated_counts <- read.csv(file.path("parametric_simulation", "data", "zinb",
                                           filename), row.names=1) |> t()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=simulated_counts)
    KL[j] <- KL_divergence(truth=truth, estimation=simulated_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                        estimation=simulated_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                               estimation=simulated_counts)
    coef_vars[j] <- coef_var(truth=truth,
                         estimation=simulated_counts)
  }
      
  original_performance$Frobenius[id] <- mean(frobenius)
  original_performance$KL[id] <- mean(KL)
  original_performance$bray_curtis[id] <- mean(bray_curtis)
  original_performance$Correlation[id] <- mean(feature_correlation)
  original_performance$CoefVar[id] <- mean(coef_vars)
  
}




# dfbm (all)
dfbm_performance_all <- data.frame(Dispersion=dispersions,
                                   Frobenius=0,
                                   bray_curtis=0,
                                   KL = 0,
                                   Correlation=0,
                                   CoefVar=0)
dfbm_performance_all$Type <- "Proposed (all)"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d_nocap.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                           "competitors", "DFBM", "zinb",
                                           filename), row.names=1) |> as.matrix()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  dfbm_performance_all$Frobenius[id] <- mean(frobenius)
  dfbm_performance_all$KL[id] <- mean(KL)
  dfbm_performance_all$bray_curtis[id] <- mean(bray_curtis)
  dfbm_performance_all$Correlation[id] <- mean(feature_correlation)
  dfbm_performance_all$CoefVar[id] <- mean(coef_vars)
  
}



# dfbm (subset)
dfbm_performance_subset <- data.frame(Dispersion=dispersions,
                                   Frobenius=0,
                                   bray_curtis=0,
                                   KL = 0,
                                   Correlation=0,
                                   CoefVar=0)
dfbm_performance_subset$Type <- "Proposed (subset)"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d_cap.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "DFBM", "zinb",
                                          filename), row.names=1) |> as.matrix()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  dfbm_performance_subset$Frobenius[id] <- mean(frobenius)
  dfbm_performance_subset$KL[id] <- mean(KL)
  dfbm_performance_subset$bray_curtis[id] <- mean(bray_curtis)
  dfbm_performance_subset$Correlation[id] <- mean(feature_correlation)
  dfbm_performance_subset$CoefVar[id] <- mean(coef_vars)
  
}


# mbDenoise

mbDenoise_performance <- data.frame(Dispersion=dispersions,
                               Frobenius=0,
                               bray_curtis=0,
                               KL=0,
                               Correlation=0,
                               CoefVar=0)
mbDenoise_performance$Type <- "mbDenoise"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "mbDenoise", "zinb",
                                          filename), row.names=1) |> as.matrix()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  mbDenoise_performance$Frobenius[id] <- mean(frobenius)
  mbDenoise_performance$bray_curtis[id] <- mean(bray_curtis)
  mbDenoise_performance$KL[id] <- mean(KL)
  mbDenoise_performance$Correlation[id] <- mean(feature_correlation)
  mbDenoise_performance$CoefVar[id] <- mean(coef_vars)
  
}



# MAGIC
MAGIC_performance <- data.frame(Dispersion=dispersions,
                                    Frobenius=0,
                                    bray_curtis=0,
                                    KL=0,
                                    Correlation=0,
                                    CoefVar=0)
MAGIC_performance$Type <- "MAGIC"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "MAGIC", "zinb",
                                          filename), row.names=1) |> as.matrix()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  MAGIC_performance$Frobenius[id] <- mean(frobenius)
  MAGIC_performance$KL[id] <- mean(KL)
  MAGIC_performance$bray_curtis[id] <- mean(bray_curtis)
  MAGIC_performance$Correlation[id] <- mean(feature_correlation)
  MAGIC_performance$CoefVar[id] <- mean(coef_vars)
  
}



# DCA
DCA_performance <- data.frame(Dispersion=dispersions,
                                Frobenius=0,
                                bray_curtis=0,
                                KL=0,
                                Correlation=0,
                                CoefVar=0)
DCA_performance$Type <- "DCA"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  KL <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.table(file.path("parametric_simulation", 
                                          "competitors", "DCA", "zinb",
                                          filename), header=T, row.names=1,
                                  sep='\t') |> t()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  DCA_performance$Frobenius[id] <- mean(frobenius)
  DCA_performance$KL[id] <- mean(KL)
  DCA_performance$bray_curtis[id] <- mean(bray_curtis)
  DCA_performance$Correlation[id] <- mean(feature_correlation)
  DCA_performance$CoefVar[id] <- mean(coef_vars)
  
}





# BMDD

BMDD_performance <- data.frame(Dispersion=dispersions,
                              Frobenius=0,
                              bray_curtis=0,
                              KL=0,
                              Correlation=0,
                              CoefVar=0)
BMDD_performance$Type <- "BMDD"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                            "competitors", "BMDD", "zinb",
                                            filename), row.names=1) |> t()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  BMDD_performance$Frobenius[id] <- mean(frobenius)
  BMDD_performance$KL[id] <- mean(KL)
  BMDD_performance$bray_curtis[id] <- mean(bray_curtis)
  BMDD_performance$Correlation[id] <- mean(feature_correlation)
  BMDD_performance$CoefVar[id] <- mean(coef_vars)
  
}




# SAVER

SAVER_performance <- data.frame(Dispersion=dispersions,
                               Frobenius=0,
                               bray_curtis=0,
                               KL=0,
                               Correlation=0,
                               CoefVar=0)
SAVER_performance$Type <- "SAVER"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "SAVER", "zinb",
                                          filename), row.names=1)
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  SAVER_performance$Frobenius[id] <- mean(frobenius)
  SAVER_performance$bray_curtis[id] <- mean(bray_curtis)
  SAVER_performance$KL[id] <- mean(KL)
  SAVER_performance$Correlation[id] <- mean(feature_correlation)
  SAVER_performance$CoefVar[id] <- mean(coef_vars)
  
}






# ALRA
ALRA_performance <- data.frame(Dispersion=dispersions,
                                Frobenius=0,
                                bray_curtis=0,
                                KL=0,
                                Correlation=0,
                                CoefVar=0)
ALRA_performance$Type <- "ALRA"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "ALRA", "zinb",
                                          filename), row.names=1)
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                        estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  ALRA_performance$Frobenius[id] <- mean(frobenius)
  ALRA_performance$KL[id] <- mean(KL)
  ALRA_performance$bray_curtis[id] <- mean(bray_curtis)
  ALRA_performance$Correlation[id] <- mean(feature_correlation)
  ALRA_performance$CoefVar[id] <- mean(coef_vars)
  
}




# AutoClass
AutoClass_performance <- data.frame(Dispersion=dispersions,
                               Frobenius=0,
                               bray_curtis=0,
                               KL=0,
                               Correlation=0,
                               CoefVar=0)
AutoClass_performance$Type <- "AutoClass"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "AutoClass", "zinb",
                                          filename), row.names=1) |> t()
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  AutoClass_performance$Frobenius[id] <- mean(frobenius)
  AutoClass_performance$KL[id] <- mean(KL)
  AutoClass_performance$bray_curtis[id] <- mean(bray_curtis)
  AutoClass_performance$Correlation[id] <- mean(feature_correlation)
  AutoClass_performance$CoefVar[id] <- mean(coef_vars)
  
}




# mbImpute

mbImpute_performance <- data.frame(Dispersion=dispersions,
                                    Frobenius=0,
                                    bray_curtis=0,
                                    KL=0,
                                    Correlation=0,
                                    CoefVar=0)
mbImpute_performance$Type <- "mbImpute"

for (id in 1:length(dispersions)){
  
  dispersion <- dispersions[id]
  frobenius <- rep(0, 100)
  bray_curtis <- rep(0, 100)
  KL <- rep(0, 100)
  feature_correlation <- rep(0, 100)
  coef_vars <- rep(0, 100)
  
  for (j in 1:100){
    filename <- sprintf("denoised_count_zinb_n50_d%d_%d.csv",
                        dispersion, j)
    denoised_counts <- read.csv(file.path("parametric_simulation", 
                                          "competitors", "mbImpute", "zinb",
                                          filename), row.names=1)
    frobenius[j] <- frobenius_norm(truth=truth, estimation=denoised_counts)
    KL[j] <- KL_divergence(truth=truth,
                           estimation=denoised_counts)
    bray_curtis[j] <- bray_curtis_distance(truth=truth,
                                           estimation=denoised_counts)
    feature_correlation[j] <- feature_correlation(truth=truth,
                                                  estimation=denoised_counts)
    coef_vars[j] <- coef_var(truth=truth,
                            estimation=denoised_counts)
  }
  
  mbImpute_performance$Frobenius[id] <- mean(frobenius)
  mbImpute_performance$KL[id] <- mean(KL)
  mbImpute_performance$bray_curtis[id] <- mean(bray_curtis)
  mbImpute_performance$Correlation[id] <- mean(feature_correlation)
  mbImpute_performance$CoefVar[id] <- mean(coef_vars)
  
}



combined_performance <- rbind(original_performance, 
                              dfbm_performance_all,
                              dfbm_performance_subset,
                              mbDenoise_performance,
                              DCA_performance,
                              MAGIC_performance,
                              ALRA_performance,
                              BMDD_performance,
                              AutoClass_performance,
                              SAVER_performance,
                              mbImpute_performance)

combined_performance$ID <- rep(seq(1,4), 11)


library(ggplot2)

colors <- c("#2E4A62", "#2E8B57", "#5B3758", "#2A5E63", "#A0522D", "#36454F",
            "#4B3621", "#8A3324", "#8B0000", "#556B2F", "#708090")



frobenius_plot <- ggplot(combined_performance, aes(x=ID, y=Frobenius, color=Type)) +
  geom_point(alpha=0.7, size=1.2) + geom_line(alpha=0.7) + scale_x_continuous(breaks=seq(1,4),
                                                                    labels=c(10, 5, 2, 1))+
  xlab("Dispersion Parameter") + ylab("Relative Abundance Frobenius Norm Error") + 
  scale_color_manual(values=colors)
  


bc_plot <- ggplot(combined_performance, aes(x=ID, y=bray_curtis, color=Type)) +
  geom_point(alpha=0.7, size=1.2) + geom_line(alpha=0.7) + scale_x_continuous(breaks=seq(1,4),
                                                                              labels=c(10, 5, 2, 1))+
  xlab("Dispersion Parameter") + ylab("Sample Bray Curtis Distance") + 
  scale_color_manual(values=colors)



KL_plot <- ggplot(combined_performance, aes(x=ID, y=KL, color=Type)) +
  geom_point(alpha=0.7, size=1.2) + geom_line(alpha=0.7) + scale_x_continuous(breaks=seq(1,4),
                                                                              labels=c(10, 5, 2, 1))+
  xlab("Dispersion Parameter") + ylab("Sample KL Divergence") + 
  scale_color_manual(values=colors)



correlation_plot <- ggplot(combined_performance, aes(x=ID, y=Correlation, color=Type)) +
  geom_point(alpha=0.7, size=1.2) + geom_line(alpha=0.7) + scale_x_continuous(breaks=seq(1,4),
                                                                              labels=c(10, 5, 2, 1))+
  xlab("Dispersion Parameter") + ylab("Taxon-wise Correlation") + 
  scale_color_manual(values=colors)



cv_plot <- ggplot(combined_performance, aes(x=ID, y=CoefVar, color=Type)) +
  geom_point(alpha=0.7, size=1.2) + geom_line(alpha=0.7) + scale_x_continuous(breaks=seq(1,4),
                                                                              labels=c(10, 5, 2, 1))+
  xlab("Dispersion Parameter") + ylab("Taxon-wise Coefficient of Variation Difference") + 
  scale_color_manual(values=colors)
