setwd("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock")

library(Seurat)
library(glmnet)
library(caret)
library(dplyr)

library(ggplot2)
library(gridExtra)
library(lares)
library(ARTool)

library(beeswarm)

rm(list=ls())

options(mc.cores = 4)
set.seed(123)       

###############################################################
# Transcriptional clock - Granulosa, Theca
###############################################################

###############################################################
# 1. Load and prep objects
###############################################################

load("/Users/minhookim/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2025-11-05_10x_ovary_Benayoun_lab_AC_Seurat_object_with_final_annotation.RData")
load("/Users/minhookim/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2025-02-13_10x_ovary_Benayoun_lab_AC_MA_Seurat_object_with_final_annotation.RData")
load("/Users/minhookim/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2024-10-24_10x_ovary_Benayoun_lab_VCD_Seurat_object_with_final_annotation.RData")
load("/Users/minhookim/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2025-11-05_10x_ovary_Benayoun_lab_Foxl2_Seurat_object_with_final_annotation.RData")

################################################################################
# 2. Subset Granulosa and Theca cells separately
################################################################################

# Subset for Granulosa
sub.ovary.AC.granulosa <- subset(ovary.AC, subset = celltype.level2 == "Granulosa")
sub.ovary.AC.MA.granulosa <- subset(ovary.AC.MA, subset = celltype.level2 == "Granulosa")
sub.ovary.VCD.granulosa <- subset(ovary.VCD, subset = celltype.level2 == "Granulosa")
sub.ovary.Foxl2.granulosa <- subset(ovary.Foxl2, subset = celltype.level2 == "Granulosa")

seurat.Granulosa.combined <- merge(sub.ovary.AC.granulosa,
                                   y = list(sub.ovary.AC.MA.granulosa,
                                            sub.ovary.VCD.granulosa,
                                            sub.ovary.Foxl2.granulosa),
                                   project = "Granulosa_Combined")

# Subset for Theca
sub.ovary.AC.theca <- subset(ovary.AC, subset = celltype.level2 == "Theca")
sub.ovary.AC.MA.theca <- subset(ovary.AC.MA, subset = celltype.level2 == "Theca")
sub.ovary.VCD.theca <- subset(ovary.VCD, subset = celltype.level2 == "Theca")
sub.ovary.Foxl2.theca <- subset(ovary.Foxl2, subset = celltype.level2 == "Theca")

seurat.Theca.combined <- merge(sub.ovary.AC.theca,
                               y = list(sub.ovary.AC.MA.theca,
                                        sub.ovary.VCD.theca,
                                        sub.ovary.Foxl2.theca),
                               project = "Theca_Combined")

################################################################################
# 3. Update metadata
################################################################################

# Function to update metadata
update_metadata <- function(seurat_obj) {
  seurat_obj@meta.data <- seurat_obj@meta.data %>%
    mutate(
      Treatment = NA_character_,
      Age = NA_character_,
      Duration = NA_character_,
      Genotype = NA_character_
    ) %>%
    mutate(
      Treatment = case_when(
        grepl("^CTL", Library) ~ "CTL",
        grepl("^VCD", Library) ~ "VCD",
        TRUE ~ NA_character_
      ),
      Age = case_when(
        grepl("^YF", Library) ~ "4m",
        grepl("^OF", Library) ~ "20m",
        grepl("CTL_3m_30d|VCD_3m_30d", Library) ~ "4m",
        grepl("CTL_3m_90d|VCD_3m_90d", Library) ~ "6m",
        grepl("CTL_10m_30d|VCD_10m_30d", Library) ~ "11m",
        grepl("CTL_10m_90d|VCD_10m_90d", Library) ~ "13m",
        grepl("Foxl2_wt_young|Foxl2_het_young", Library) ~ "4m",
        grepl("Foxl2_wt_midage|Foxl2_het_midage", Library) ~ "9m",
        grepl("Foxl2_wt_old|Foxl2_het_old", Library) ~ "17m",
        TRUE ~ NA_character_
      ),
      Duration = case_when(
        grepl("VCD_.*_30d", Library) ~ "30d",
        grepl("VCD_.*_90d", Library) ~ "90d",
        TRUE ~ NA_character_
      ),
      Genotype = case_when(
        grepl("Foxl2_wt", Library) ~ "wt",
        grepl("Foxl2_het", Library) ~ "het",
        TRUE ~ NA_character_
      ),
      Age_num = case_when(
        grepl("^YF", Library) ~ 17,
        grepl("^OF", Library) ~ 87,
        grepl("^13weeks", Library) ~ 13,
        grepl("^76weeks", Library) ~ 76,
        grepl("^86weeks", Library) ~ 86,
        grepl("CTL_3m_30d|VCD_3m_30d", Library) ~ 20,
        grepl("CTL_3m_90d|VCD_3m_90d", Library) ~ 29,
        grepl("CTL_10m_30d|VCD_10m_30d", Library) ~ 48,
        grepl("CTL_10m_90d|VCD_10m_90d", Library) ~ 57,
        grepl("Foxl2_wt_young|Foxl2_het_young", Library) ~ 15,
        grepl("Foxl2_wt_midage|Foxl2_het_midage", Library) ~ 39,
        grepl("Foxl2_wt_old|Foxl2_het_old", Library) ~ 73,
        TRUE ~ NA_real_
      )
    )
  return(seurat_obj)
}

# Apply function
seurat.Granulosa.combined <- update_metadata(seurat.Granulosa.combined)
seurat.Theca.combined <- update_metadata(seurat.Theca.combined)

# Save updated objects
save(seurat.Granulosa.combined, file = paste0(Sys.Date(), "_10x_ovary_Granulosa_combined_Seurat_object.RData"))
save(seurat.Theca.combined, file = paste0(Sys.Date(), "_10x_ovary_Theca_combined_Seurat_object.RData"))

DefaultAssay(seurat.Granulosa.combined) <- "RNA"
DefaultAssay(seurat.Theca.combined) <- "RNA"

###############################################################
# 2. Function to train clock
###############################################################

train_lasso_model <- function(seurat_obj, cell_type) {
  
  # Subset dataset by controls only (YF, OF, weeks, wt, CTL)
  seurat_controls <- subset(seurat_obj,
                            cells = grep("YF|OF|weeks|wt|CTL", colnames(seurat_obj), value = TRUE))
  
  # Extract metadata
  metadata <- seurat_controls@meta.data
  metadata$Age_num <- as.numeric(metadata$Age_num)
  
  # Partition data
  train_indices <- createDataPartition(metadata$Age_num, p = 0.75, list = FALSE)
  
  # Get cell names for training and testing
  train_cells <- rownames(metadata)[train_indices]
  test_cells <- rownames(metadata)[-train_indices]
  
  # Subset Seurat objects for training and testing
  train_obj <- subset(seurat_controls, cells = train_cells)
  test_obj <- subset(seurat_controls, cells = test_cells)
  
  ###############################################################
  # 3. Train LASSO Model
  ###############################################################
  
  # Extract expression data
  train_data <- GetAssayData(train_obj, slot = "data", assay = "RNA")
  test_data <- GetAssayData(test_obj, slot = "data", assay = "RNA")
  
  train_age <- train_obj@meta.data$Age_num
  test_age <- test_obj@meta.data$Age_num
  
  # Set the number of folds for cross-validation
  k_folds <- 5
  folds <- createFolds(train_age, k = k_folds, list = TRUE)
  
  fold_metrics <- list()
  
  # Perform k-fold cross-validation
  for (fold in 1:k_folds) {
    train_indices <- unlist(folds[-fold])
    val_indices <- unlist(folds[fold])
    
    train_matrix <- as.matrix(t(train_data[, train_indices]))
    val_matrix <- as.matrix(t(train_data[, val_indices]))
    
    train_age_fold <- train_age[train_indices]
    val_age_fold <- train_age[val_indices]
    
    # Train LASSO model
    inner_cv_model <- cv.glmnet(
      x = train_matrix,
      y = train_age_fold,
      alpha = 1,
      family = "gaussian"
    )
    
    best_lambda <- inner_cv_model$lambda.min
    
    final_model <- glmnet(
      x = train_matrix,
      y = train_age_fold,
      alpha = 1,
      lambda = best_lambda
    )
    
    # Predict on validation set
    predicted_val_age <- predict(final_model, s = best_lambda, newx = val_matrix)
    
    # Compute performance metrics
    mae <- mean(abs(predicted_val_age - val_age_fold))
    mse <- mean((predicted_val_age - val_age_fold)^2)
    rmse <- sqrt(mse)
    r_squared <- 1 - sum((val_age_fold - predicted_val_age)^2) / sum((val_age_fold - mean(val_age_fold))^2)
    correlation <- cor(predicted_val_age, val_age_fold, method = "spearman")
    
    fold_metrics[[fold]] <- c(MAE = mae, MSE = mse, RMSE = rmse, R2 = r_squared, Correlation = correlation)
  }
  
  # Compute average cross-validation performance
  avg_metrics <- colMeans(do.call(rbind, fold_metrics), na.rm = TRUE)
  
  # Train final model on full training data
  final_train_matrix <- as.matrix(t(train_data))
  final_test_matrix <- as.matrix(t(test_data))
  
  final_cv_model <- cv.glmnet(
    x = final_train_matrix,
    y = train_age,
    alpha = 1,
    family = "gaussian"
  )
  
  final_lambda <- final_cv_model$lambda.min
  
  final_model <- glmnet(
    x = final_train_matrix,
    y = train_age,
    alpha = 1,
    lambda = final_lambda
  )
  
  # Predict on test set
  predicted_test_age <- predict(final_model, s = final_lambda, newx = final_test_matrix)
  
  # Compute test performance
  test_mae <- mean(abs(predicted_test_age - test_age))
  test_mse <- mean((predicted_test_age - test_age)^2)
  test_rmse <- sqrt(test_mse)
  test_r_squared <- 1 - sum((test_age - predicted_test_age)^2) / sum((test_age - mean(test_age))^2)
  
  # Compute test correlation 
  test_correlation <- cor.test(predicted_test_age, test_age, method = "spearman")
  
  # Extract features (genes with nonzero coefficients)
  feature_coefficients <- as.matrix(coef(final_model, s = final_lambda))
  lasso_features <- feature_coefficients[feature_coefficients[,1] != 0, , drop = FALSE]
  
  # Save features and coefficients
  write.table(lasso_features, 
              file = paste0(Sys.Date(), "_", cell_type, "_Lasso_nonzero_features.txt"), 
              quote = FALSE, sep = "\t", row.names = TRUE, col.names = FALSE)
  
  # Store performance results
  performance_summary <- data.frame(
    CellType = cell_type,
    MAE_CV = avg_metrics["MAE"],
    MSE_CV = avg_metrics["MSE"],
    RMSE_CV = avg_metrics["RMSE"],
    R2_CV = avg_metrics["R2"],
    Correlation_CV = avg_metrics["Correlation"],
    MAE_Test = test_mae,
    MSE_Test = test_mse,
    RMSE_Test = test_rmse,
    R2_Test = test_r_squared,
    Correlation_Test_Rho = test_correlation$estimate, 
    Correlation_Test_pval = test_correlation$p.value
  )
  
  # Save performance summary 
  write.table(performance_summary, file = paste0(Sys.Date(), "_", cell_type, "_Test_Set_Performance_Summary.txt"), 
              quote = FALSE, sep = "\t", row.names = FALSE)
  
  # Save predictions
  predictions_df <- data.frame(
    Cell_ID = colnames(test_data),
    Actual_Age = test_age,
    Predicted_Age = as.numeric(predicted_test_age),
    CellType = cell_type
  )
  
  write.table(predictions_df, file = paste0(Sys.Date(), "_", cell_type, "_Test_Set_Predictions.txt"), 
              quote = FALSE, sep = "\t", row.names = FALSE)
  
  # Save model
  save(final_model, file = paste0(Sys.Date(), "_", cell_type, "_lasso_model.RData"))
  
  return(performance_summary)
}

###############################################################
# 4. Train Granulosa & Theca Transcriptional Clocks
###############################################################

granulosa_performance <- train_lasso_model(seurat.Granulosa.combined, "Granulosa")
theca_performance <- train_lasso_model(seurat.Theca.combined, "Theca")

###############################################################
# 5. Assess model performance - chronological vs. predicted age scatter plot
###############################################################

# Load predictions

granulosa.predictions <- read.table("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2026-02-19_Granulosa_Test_Set_Predictions.txt",
                                    sep = "\t", header = TRUE)
theca.predictions <- read.table("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2026-02-19_Theca_Test_Set_Predictions.txt",
                                sep = "\t", header = TRUE)

predictions.combined <- rbind(granulosa.predictions, theca.predictions)

# Function to assign model
assign_model <- function(cell_id) {
  if (grepl("YF|OF|weeks", cell_id)) {
    return("AC")
  } else if (grepl("VCD|CTL", cell_id)) {
    return("VCD")
  } else if (grepl("wt|het", cell_id)) {
    return("Foxl2")
  } else {
    return(NA) 
  }
}

# Model assignment
predictions.combined <- predictions.combined %>%
  mutate(Model = sapply(Cell_ID, assign_model))

# Shapes mapping
shape_mapping <- c("AC" = 16, "VCD" = 17, "Foxl2" = 18) 

# Generate scatter plots per cell type
plot_list <- list()

for (cell_type in unique(predictions.combined$CellType)) {
  
  plot <- ggplot(predictions.combined %>% filter(CellType == cell_type), 
                 aes(x = Actual_Age, y = Predicted_Age, shape = Model, color = Model)) +
    geom_point(size = 3, alpha = 0.5) +  
    geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "red") +
    scale_shape_manual(values = shape_mapping) +  
    coord_cartesian(xlim = c(0, 100), ylim = c(-20, 120)) + 
    theme_minimal() +
    labs(title = paste("Predicted vs. Actual Age -", cell_type),
         x = "Actual Age", y = "Predicted Age") +
    theme(legend.title = element_blank()) 
  
  plot_list[[cell_type]] <- plot
}

# Save plots
for (cell_type in names(plot_list)) {
  ggsave(filename = paste0(Sys.Date(), "_Predicted_vs_Actual_Age_", cell_type, ".pdf"), 
         plot = plot_list[[cell_type]], width = 7, height = 7)
}

###############################################################
# 6. Test model for test groups
###############################################################

# Load models
load("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2026-02-19_Granulosa_lasso_model.RData")
granulosa.model <- final_model
rm(final_model)

load("~/Dropbox/Benayoun_lab/Projects/Menopause_model_project/Data/For_Github/4_Ovarian_scRNAseq/11_Transcriptional_clock/Input/2026-02-19_Theca_lasso_model.RData")
theca.model <- final_model
rm(final_model)

# Function to predict ages
predict_test_groups <- function(seurat_obj, trained_model, cell_type) {
  
  # Subset dataset by test groups only
  test_obj <- subset(seurat_obj,
                     cells = grep("het|VCD", colnames(seurat_obj), value = TRUE))
  
  # Extract test data
  test_data <- GetAssayData(test_obj, slot = "data")
  
  # Get metadata
  metadata_test <- test_obj@meta.data
  
  # Predict age
  predictions <- predict(trained_model, 
                         s = trained_model$lambda, 
                         newx = t(test_data)) 
  
  # Format predictions for merging
  predictions_df <- data.frame(
    Cell_ID = colnames(test_data),
    Predicted_Age = as.numeric(predictions)
  )
  
  metadata_df <- data.frame(
    Cell_ID = rownames(metadata_test),
    Actual_Age = metadata_test$Age_num
  )
  
  # Merge predictions with actual ages
  predictions_merged <- merge(predictions_df, metadata_df, by = "Cell_ID")
  
  # Save results
  write.table(predictions_merged, file = paste0(Sys.Date(), "_", cell_type, "_test_group_Predictions.txt"), 
              quote = FALSE, sep = "\t", row.names = FALSE)
  
  return(predictions_merged)
}

# Apply function
Granulosa_test_predictions <- predict_test_groups(seurat.Granulosa.combined, 
                                                  granulosa.model, 
                                                  "Granulosa")
Theca_test_predictions <- predict_test_groups(seurat.Theca.combined, 
                                              theca.model, 
                                              "Theca")

Granulosa.predictions.combined <- rbind(granulosa.predictions[,c("Cell_ID", "Actual_Age", "Predicted_Age")], Granulosa_test_predictions)
Theca.predictions.combined <- rbind(theca.predictions[,c("Cell_ID", "Actual_Age", "Predicted_Age")], Theca_test_predictions)

# Assign models
Granulosa.predictions.combined <- Granulosa.predictions.combined %>%
  mutate(Model = sapply(Cell_ID, assign_model))

Theca.predictions.combined <- Theca.predictions.combined %>%
  mutate(Model = sapply(Cell_ID, assign_model))

# Save predictions
write.table(Granulosa.predictions.combined, file = paste0(Sys.Date(), "_MeMo_Granulosa_clock_all_predictions_combined.txt"),
            sep = "\t", quote = FALSE)
write.table(Theca.predictions.combined, file = paste0(Sys.Date(), "_MeMo_Theca_clock_all_predictions_combined.txt"),
            sep = "\t", quote = FALSE)

# Generate scatter plots per cell type

# VCD model

Granulosa.predictions.VCD <- Granulosa.predictions.combined[Granulosa.predictions.combined$Model == "VCD",]
Theca.predictions.VCD <- Theca.predictions.combined[Theca.predictions.combined$Model == "VCD",]

# Add offset & add color
Granulosa.predictions.VCD <- Granulosa.predictions.VCD %>%
  mutate(Color = ifelse(grepl("CTL", Cell_ID), "deeppink", "gold"),
         X_offset = ifelse(grepl("CTL", Cell_ID), -0.5, 0.5))
Theca.predictions.VCD <- Theca.predictions.VCD %>%
  mutate(Color = ifelse(grepl("CTL", Cell_ID), "deeppink", "gold"),
         X_offset = ifelse(grepl("CTL", Cell_ID), -0.5, 0.5))

pdf(file = paste0(Sys.Date(), "_MeMo_Granulosa_clock_predictions_VCD_scatter_plot.pdf"), width = 7, height = 7)
ggplot(Granulosa.predictions.VCD, 
       aes(x = Actual_Age + X_offset, y = Predicted_Age, color = Color)) +
  geom_point(shape = 17, size = 3, alpha = 0.5) + 
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "red") + 
  scale_color_identity() + 
  theme_minimal() +
  labs(title = "Predicted vs. Actual Age - Granulosa",
       x = "Actual Age", y = "Predicted Age") +
  coord_cartesian(xlim = c(0, 100), ylim = c(-20, 120)) + 
  theme(legend.position = "none")  
dev.off()

pdf(file = paste0(Sys.Date(), "_MeMo_Theca_clock_predictions_VCD_scatter_plot.pdf"), width = 7, height = 7)
ggplot(Theca.predictions.VCD, 
       aes(x = Actual_Age + X_offset, y = Predicted_Age, color = Color)) +
  geom_point(shape = 17, size = 3, alpha = 0.5) + 
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "red") + 
  scale_color_identity() + 
  theme_minimal() +
  labs(title = "Predicted vs. Actual Age - Theca",
       x = "Actual Age", y = "Predicted Age") +
  coord_cartesian(xlim = c(0, 100), ylim = c(-20, 120)) + 
  theme(legend.position = "none")  
dev.off()

# Foxl2 model

Granulosa.predictions.Foxl2 <- Granulosa.predictions.combined[Granulosa.predictions.combined$Model == "Foxl2",]
Theca.predictions.Foxl2 <- Theca.predictions.combined[Theca.predictions.combined$Model == "Foxl2",]

# Add offset & add color
Granulosa.predictions.Foxl2 <- Granulosa.predictions.Foxl2 %>%
  mutate(Color = ifelse(grepl("wt", Cell_ID), "deeppink", "springgreen"),
         X_offset = ifelse(grepl("wt", Cell_ID), -0.5, 0.5))
Theca.predictions.Foxl2 <- Theca.predictions.Foxl2 %>%
  mutate(Color = ifelse(grepl("wt", Cell_ID), "deeppink", "springgreen"),
         X_offset = ifelse(grepl("wt", Cell_ID), -0.5, 0.5))

pdf(file = paste0(Sys.Date(), "_MeMo_Granulosa_clock_predictions_Foxl2_scatter_plot.pdf"), width = 7, height = 7)
ggplot(Granulosa.predictions.Foxl2, 
       aes(x = Actual_Age + X_offset, y = Predicted_Age, color = Color)) +
  geom_point(shape = 17, size = 3, alpha = 0.5) + 
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "red") + 
  scale_color_identity() + 
  theme_minimal() +
  labs(title = "Predicted vs. Actual Age - Granulosa",
       x = "Actual Age", y = "Predicted Age") +
  coord_cartesian(xlim = c(0, 100), ylim = c(-20, 120)) + 
  theme(legend.position = "none")  
dev.off()

pdf(file = paste0(Sys.Date(), "_MeMo_Theca_clock_predictions_Foxl2_scatter_plot.pdf"), width = 7, height = 7)
ggplot(Theca.predictions.Foxl2, 
       aes(x = Actual_Age + X_offset, y = Predicted_Age, color = Color)) +
  geom_point(shape = 17, size = 3, alpha = 0.5) + 
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "red") + 
  scale_color_identity() + 
  theme_minimal() +
  labs(title = "Predicted vs. Actual Age - Theca",
       x = "Actual Age", y = "Predicted Age") +
  coord_cartesian(xlim = c(0, 100), ylim = c(-20, 120)) + 
  theme(legend.position = "none")  
dev.off()

###############################################################
# 7. Assess age acceleration
###############################################################

# Calculate age acceleration: Predicted age - Chronological age
Granulosa.predictions.VCD$Age_accel <- Granulosa.predictions.VCD$Predicted_Age - Granulosa.predictions.VCD$Actual_Age
Theca.predictions.VCD$Age_accel <- Theca.predictions.VCD$Predicted_Age - Theca.predictions.VCD$Actual_Age

Granulosa.predictions.Foxl2$Age_accel <- Granulosa.predictions.Foxl2$Predicted_Age - Granulosa.predictions.Foxl2$Actual_Age
Theca.predictions.Foxl2$Age_accel <- Theca.predictions.Foxl2$Predicted_Age - Theca.predictions.Foxl2$Actual_Age

# Save results
save(Granulosa.predictions.VCD, Theca.predictions.VCD,
     Granulosa.predictions.Foxl2, Theca.predictions.Foxl2,
     file = paste0(Sys.Date(), "_MeMo_transcriptional_clock_age_acceleration_objects.RData"))

#######################
# Granulosa cells
#######################

# Perform statistical testing - VCD

fmt <- function(p) formatC(p, format = "e", digits = 2)

durations <- sort(unique(Granulosa.predictions.VCD$duration))

Granulosa.predictions.VCD$Treatment <- factor(Granulosa.predictions.VCD$Treatment, levels = c("CTL", "VCD"))
Granulosa.predictions.VCD$age_at_injection <- factor(Granulosa.predictions.VCD$age_at_injection, levels = c("3m", "10m"))
Granulosa.predictions.VCD$duration <- factor(Granulosa.predictions.VCD$duration)

# Store outputs
art_tables <- list()
labels <- list()
wilcox_tables <- list()

for (d in durations) {
  
  sub <- subset(Granulosa.predictions.VCD, duration == d)
  
  fit <- art(Predicted_Age ~ Treatment * age_at_injection, data = sub)
  aov_tab <- anova(fit)
  
  p_group <- aov_tab["Treatment", "Pr(>F)"]
  p_age   <- aov_tab["age_at_injection", "Pr(>F)"]
  p_int   <- aov_tab["Treatment:age_at_injection", "Pr(>F)"]
  
  label <- paste0(
    "Duration ", d, " | ART ANOVA: ",
    "Treatment = ", fmt(p_group), " | ",
    "Age = ", fmt(p_age), " | ",
    "Treatment×Age = ", fmt(p_int)
  )
  
  # Save
  art_tables[[as.character(d)]] <- aov_tab
  labels[[as.character(d)]] <- label
  
  # Within-age Treatment effect (Wilcoxon), BH-adjusted
  ages <- levels(droplevels(sub$age_at_injection))
  
  pvals <- sapply(ages, function(a) {
    sub2 <- subset(sub, age_at_injection == a)
    if (length(unique(sub2$Treatment)) < 2) return(NA_real_)
    wilcox.test(Predicted_Age ~ Treatment, data = sub2)$p.value
  })
  
  p.adj <- p.adjust(pvals, method = "BH")
  
  wilcox_tables[[as.character(d)]] <- data.frame(
    duration = d,
    age_at_injection = ages,
    p = as.numeric(pvals),
    p_BH = as.numeric(p.adj),
    row.names = NULL
  )
}

# Save results
save(art_tables, labels, wilcox_tables, file = paste0(Sys.Date(), "_MeMo_Granulosa_VCD_transcriptional_clock_age_acceleration_stats_results.RData"))

# Generate plot

Granulosa.predictions.VCD$Group <- factor(Granulosa.predictions.VCD$Group, levels = c("CTL_3m_30d", "VCD_3m_30d", "CTL_3m_90d", "VCD_3m_90d",
                                                                                      "CTL_10m_30d", "VCD_10m_30d", "CTL_10m_90d", "VCD_10m_90d"))
                                                                                      
pdf(file = paste0(Sys.Date(), "_MeMo_Granulosa_clock_age_acceleration_VCD_bean_plot.pdf"), width = 7, height = 7)
ggplot(Granulosa.predictions.VCD, aes(x = Group, y = Age_accel, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.6, color = "black") +  
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.5, color = "black") + 
  stat_summary(fun = median, geom = "point", shape = 23, size = 3, fill = "white") + 
  scale_fill_manual(values = c("CTL_3m_30d" = "deeppink", "VCD_3m_30d" = "gold",
                               "CTL_3m_90d" = "deeppink", "VCD_3m_90d" = "gold",
                               "CTL_10m_30d" = "deeppink", "VCD_10m_30d" = "gold",
                               "CTL_10m_90d" = "deeppink", "VCD_10m_90d" = "gold")) + 
  coord_cartesian(ylim = c(-50, 100)) + 
  theme_minimal() +
  labs(title = "Age Acceleration by Group - Granulosa (VCD)",
       x = "Group", y = "Age Acceleration") +
  labs(caption = paste(labels$`30d`, "\n", labels$`90d`)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
dev.off()


# Perform statistical testing - Foxl2

Granulosa.predictions.Foxl2$Genotype <- factor(Granulosa.predictions.Foxl2$Genotype, levels = c("wt", "het"))
Granulosa.predictions.Foxl2$Age <- factor(Granulosa.predictions.Foxl2$Age, levels = c("young", "midage", "old"))

# Run test
fit <- art(Predicted_Age ~ Genotype * Age, data = Granulosa.predictions.Foxl2)
aov_tab <- anova(fit)

p_genotype <- aov_tab["Genotype", "Pr(>F)"]
p_age      <- aov_tab["Age", "Pr(>F)"]
p_int      <- aov_tab["Genotype:Age", "Pr(>F)"]

label <- paste0(
  "Genotype = ", fmt(p_genotype), " | ",
  "Age = ", fmt(p_age), " | ",
  "Genotype×Age = ", fmt(p_int)
)

# Within-age Treatment effect (Wilcoxon), BH-adjusted
ages <- c("young", "midage", "old")

pvals <- sapply(ages, function(a) {
  sub2 <- subset(Granulosa.predictions.Foxl2, Age == a)
  if (length(unique(sub2$Genotype)) < 2) return(NA_real_)
  wilcox.test(Predicted_Age ~ Genotype, data = sub2)$p.value
})

p.adj <- p.adjust(pvals, method = "BH")

wilcox_table <- data.frame(
  age = ages,
  p = as.numeric(pvals),
  p_BH = as.numeric(p.adj),
  row.names = NULL
)

# Save results
save(aov_tab, label, wilcox_table, file = paste0(Sys.Date(), "_MeMo_Granulosa_Foxl2_transcriptional_clock_age_acceleration_stats_results.RData"))

# Generate plot

Granulosa.predictions.Foxl2$Group <- factor(Granulosa.predictions.Foxl2$Group, levels = c("wt_young", "het_young",
                                                                                          "wt_midage", "het_midage",
                                                                                          "wt_old", "het_old"))

pdf(file = paste0(Sys.Date(), "_MeMo_Granulosa_clock_age_acceleration_Foxl2_bean_plot.pdf"), width = 7, height = 7)
ggplot(Granulosa.predictions.Foxl2, aes(x = Group, y = Age_accel, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.6, color = "black") +  
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.5, color = "black") + 
  stat_summary(fun = median, geom = "point", shape = 23, size = 3, fill = "white") + 
  scale_fill_manual(values = c("wt_young" = "deeppink", "het_young" = "springgreen4", 
                               "wt_midage" = "deeppink", "het_midage" = "springgreen4",
                               "wt_old" = "deeppink", "het_old" = "springgreen4")) + 
  coord_cartesian(ylim = c(-50, 100)) + 
  theme_minimal() +
  labs(title = "Age Acceleration by Group",
       x = "Group", y = "Age Acceleration") +
  labs(caption = label) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
dev.off()


#######################
# Theca cells
#######################

# Perform statistical testing - VCD

fmt <- function(p) formatC(p, format = "e", digits = 2)

durations <- sort(unique(Theca.predictions.VCD$duration))

Theca.predictions.VCD$Treatment <- factor(Theca.predictions.VCD$Treatment, levels = c("CTL", "VCD"))
Theca.predictions.VCD$age_at_injection <- factor(Theca.predictions.VCD$age_at_injection, levels = c("3m", "10m"))
Theca.predictions.VCD$duration <- factor(Theca.predictions.VCD$duration)

# Store outputs
art_tables <- list()
labels <- list()
wilcox_tables <- list()

for (d in durations) {
  
  sub <- subset(Theca.predictions.VCD, duration == d)
  
  fit <- art(Predicted_Age ~ Treatment * age_at_injection, data = sub)
  aov_tab <- anova(fit)
  
  p_group <- aov_tab["Treatment", "Pr(>F)"]
  p_age   <- aov_tab["age_at_injection", "Pr(>F)"]
  p_int   <- aov_tab["Treatment:age_at_injection", "Pr(>F)"]
  
  label <- paste0(
    "Duration ", d, " | ART ANOVA: ",
    "Treatment = ", fmt(p_group), " | ",
    "Age = ", fmt(p_age), " | ",
    "Treatment×Age = ", fmt(p_int)
  )
  
  # Save
  art_tables[[as.character(d)]] <- aov_tab
  labels[[as.character(d)]] <- label
  
  # Within-age Treatment effect (Wilcoxon), BH-adjusted
  ages <- levels(droplevels(sub$age_at_injection))
  
  pvals <- sapply(ages, function(a) {
    sub2 <- subset(sub, age_at_injection == a)
    if (length(unique(sub2$Treatment)) < 2) return(NA_real_)
    wilcox.test(Predicted_Age ~ Treatment, data = sub2)$p.value
  })
  
  p.adj <- p.adjust(pvals, method = "BH")
  
  wilcox_tables[[as.character(d)]] <- data.frame(
    duration = d,
    age_at_injection = ages,
    p = as.numeric(pvals),
    p_BH = as.numeric(p.adj),
    row.names = NULL
  )
}

# Save results
save(art_tables, labels, wilcox_tables, file = paste0(Sys.Date(), "_MeMo_Theca_VCD_transcriptional_clock_age_acceleration_stats_results.RData"))

# Generate plot

Theca.predictions.VCD$Group <- factor(Theca.predictions.VCD$Group, levels = c("CTL_3m_30d", "VCD_3m_30d", "CTL_3m_90d", "VCD_3m_90d",
                                                                              "CTL_10m_30d", "VCD_10m_30d", "CTL_10m_90d", "VCD_10m_90d"))

pdf(file = paste0(Sys.Date(), "_MeMo_Theca_clock_age_acceleration_VCD_bean_plot.pdf"), width = 7, height = 7)
ggplot(Theca.predictions.VCD, aes(x = Group, y = Age_accel, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.6, color = "black") +  
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.5, color = "black") + 
  stat_summary(fun = median, geom = "point", shape = 23, size = 3, fill = "white") + 
  scale_fill_manual(values = c("CTL_3m_30d" = "deeppink", "VCD_3m_30d" = "gold",
                               "CTL_3m_90d" = "deeppink", "VCD_3m_90d" = "gold",
                               "CTL_10m_30d" = "deeppink", "VCD_10m_30d" = "gold",
                               "CTL_10m_90d" = "deeppink", "VCD_10m_90d" = "gold")) + 
  coord_cartesian(ylim = c(-50, 100)) + 
  theme_minimal() +
  labs(title = "Age Acceleration by Group - Theca (VCD)",
       x = "Group", y = "Age Acceleration") +
  labs(caption = paste(labels$`30d`, "\n", labels$`90d`)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
dev.off()

# Perform statistical testing - Foxl2

Theca.predictions.Foxl2$Genotype <- factor(Theca.predictions.Foxl2$Genotype, levels = c("wt", "het"))
Theca.predictions.Foxl2$Age <- factor(Theca.predictions.Foxl2$Age, levels = c("young", "midage", "old"))

# Run test
fit <- art(Predicted_Age ~ Genotype * Age, data = Theca.predictions.Foxl2)
aov_tab <- anova(fit)

p_genotype <- aov_tab["Genotype", "Pr(>F)"]
p_age      <- aov_tab["Age", "Pr(>F)"]
p_int      <- aov_tab["Genotype:Age", "Pr(>F)"]

label <- paste0(
  "Genotype = ", fmt(p_genotype), " | ",
  "Age = ", fmt(p_age), " | ",
  "Genotype×Age = ", fmt(p_int)
)

# Within-age Treatment effect (Wilcoxon), BH-adjusted
ages <- c("young", "midage", "old")

pvals <- sapply(ages, function(a) {
  sub2 <- subset(Theca.predictions.Foxl2, Age == a)
  if (length(unique(sub2$Genotype)) < 2) return(NA_real_)
  wilcox.test(Predicted_Age ~ Genotype, data = sub2)$p.value
})

p.adj <- p.adjust(pvals, method = "BH")

wilcox_table <- data.frame(
  age = ages,
  p = as.numeric(pvals),
  p_BH = as.numeric(p.adj),
  row.names = NULL
)

# Save results
save(aov_tab, label, wilcox_table, file = paste0(Sys.Date(), "_MeMo_Theca_Foxl2_transcriptional_clock_age_acceleration_stats_results.RData"))

# Generate plot

Theca.predictions.Foxl2$Group <- factor(Theca.predictions.Foxl2$Group, levels = c("wt_young", "het_young",
                                                                                          "wt_midage", "het_midage",
                                                                                          "wt_old", "het_old"))
                                                                                          
pdf(file = paste0(Sys.Date(), "_MeMo_Theca_clock_age_acceleration_Foxl2_bean_plot.pdf"), width = 7, height = 7)
ggplot(Theca.predictions.Foxl2, aes(x = Group, y = Age_accel, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.6, color = "black") +  
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.5, color = "black") + 
  stat_summary(fun = median, geom = "point", shape = 23, size = 3, fill = "white") + 
  scale_fill_manual(values = c("wt_young" = "deeppink", "het_young" = "springgreen4", 
                               "wt_midage" = "deeppink", "het_midage" = "springgreen4",
                               "wt_old" = "deeppink", "het_old" = "springgreen4")) + 
  coord_cartesian(ylim = c(-50, 100)) + 
  theme_minimal() +
  labs(title = "Age Acceleration by Group",
       x = "Group", y = "Age Acceleration") +
  labs(caption = label) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
dev.off()


################################################################################
sink(file = paste(Sys.Date(), "_Transcriptional_clock_session_Info.txt"))
sessionInfo()
sink()
