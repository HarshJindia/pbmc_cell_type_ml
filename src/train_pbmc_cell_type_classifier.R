#!/usr/bin/env Rscript

# PBMC cell type classification in R
# Workflow:
# 1. Download PBMC 3k data from 10x Genomics
# 2. Run standard Seurat preprocessing and clustering
# 3. Assign broad cell type labels using canonical marker sets
# 4. Build ML feature matrix from variable genes
# 5. Apply PCA feature engineering
# 6. Train Random Forest and XGBoost models
# 7. Save evaluation metrics, confusion matrices, feature importance tables, and plots

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(randomForest)
  library(xgboost)
})

set.seed(42)

# -----------------------------
# Paths
# -----------------------------
project_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
source(file.path(project_root, "src", "xgb_decode.R"))
dir.create(file.path(project_root, "data", "raw"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "results", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "results", "tables"), recursive = TRUE, showWarnings = FALSE)

pbmc_url <- "https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
tar_path <- file.path(project_root, "data", "raw", "pbmc3k_filtered_gene_bc_matrices.tar.gz")
extract_dir <- file.path(project_root, "data", "raw", "pbmc3k")
matrix_dir <- file.path(extract_dir, "filtered_gene_bc_matrices", "hg19")

# -----------------------------
# Helper functions
# -----------------------------
install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing missing packages: ", paste(missing, collapse = ", "))
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

macro_f1 <- function(y_true, y_pred) {
  y_true <- as.character(y_true)
  y_pred <- as.character(y_pred)
  classes <- sort(unique(c(y_true, y_pred)))
  f1_values <- c()
  
  for (cls in classes) {
    tp <- sum(y_true == cls & y_pred == cls, na.rm = TRUE)
    fp <- sum(y_true != cls & y_pred == cls, na.rm = TRUE)
    fn <- sum(y_true == cls & y_pred != cls, na.rm = TRUE)
    
    precision <- if ((tp + fp) == 0) 0 else tp / (tp + fp)
    recall <- if ((tp + fn) == 0) 0 else tp / (tp + fn)
    
    f1 <- if ((precision + recall) == 0) 0 else 2 * precision * recall / (precision + recall)
    f1_values <- c(f1_values, f1)
  }
  
  mean(f1_values)
}

save_confusion_heatmap <- function(cm_df, title, out_file) {
  p <- ggplot(cm_df, aes(x = Predicted, y = True, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = title, x = "Predicted label", y = "True label") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(out_file, plot = p, width = 8, height = 6)
}

align_columns <- function(df, target_cols) {
  missing_cols <- setdiff(target_cols, colnames(df))
  if (length(missing_cols) > 0) {
    for (mc in missing_cols) {
      df[[mc]] <- 0
    }
  }
  df <- df[, target_cols, drop = FALSE]
  df
}

# -----------------------------
# Install packages if needed
# -----------------------------
install_if_missing(c("Seurat", "Matrix", "dplyr", "ggplot2", "randomForest", "xgboost"))

# -----------------------------
# Download and unpack PBMC 3k
# -----------------------------
if (!file.exists(tar_path)) {
  message("Downloading PBMC 3k dataset...")
  download.file(pbmc_url, destfile = tar_path, mode = "wb")
}

if (!dir.exists(matrix_dir)) {
  dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
  message("Extracting PBMC 3k dataset...")
  untar(tar_path, exdir = extract_dir)
}

if (!dir.exists(matrix_dir)) {
  stop("Could not find the extracted matrix directory: ", matrix_dir)
}

# -----------------------------
# Seurat preprocessing
# -----------------------------
message("Reading 10x matrix...")
pbmc.data <- Read10X(data.dir = matrix_dir)

message("Creating Seurat object...")
pbmc <- CreateSeuratObject(
  counts = pbmc.data,
  project = "pbmc3k_ml",
  min.cells = 3,
  min.features = 200
)

pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

pbmc <- subset(
  pbmc,
  subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5
)

pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)

pbmc <- ScaleData(pbmc, features = VariableFeatures(pbmc), verbose = FALSE)
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), npcs = 30, verbose = FALSE)
pbmc <- FindNeighbors(pbmc, dims = 1:10, verbose = FALSE)
pbmc <- FindClusters(pbmc, resolution = 0.5, verbose = FALSE)
pbmc <- RunUMAP(pbmc, dims = 1:10, verbose = FALSE)

umap_clusters <- DimPlot(pbmc, reduction = "umap", label = TRUE) +
  ggtitle("PBMC 3k UMAP by Seurat cluster")
ggsave(
  filename = file.path(project_root, "results", "figures", "umap_clusters.png"),
  plot = umap_clusters,
  width = 8,
  height = 6
)

# -----------------------------
# Marker discovery and label assignment
# -----------------------------
message("Finding markers...")
pbmc.markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  pbmc.markers,
  file = file.path(project_root, "results", "tables", "cluster_markers.csv"),
  row.names = FALSE
)

top_markers <- pbmc.markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup()

write.csv(
  top_markers,
  file = file.path(project_root, "results", "tables", "top10_markers_per_cluster.csv"),
  row.names = FALSE
)

marker_sets <- list(
  "Naive CD4 T" = c("IL7R", "CCR7"),
  "CD14+ Mono" = c("CD14", "LYZ"),
  "Memory CD4 T" = c("IL7R", "S100A4"),
  "B" = c("MS4A1", "CD79A"),
  "CD8 T" = c("CD8A", "CCL5"),
  "FCGR3A+ Mono" = c("FCGR3A", "MS4A7"),
  "NK" = c("GNLY", "NKG7"),
  "DC" = c("FCER1A", "CST3"),
  "Platelet" = c("PPBP", "PF4")
)

avg_expr <- AverageExpression(
  pbmc,
  features = unique(unlist(marker_sets)),
  assays = "RNA",
  layer = "data",
  return.seurat = FALSE
)$RNA

raw_cluster_names <- colnames(avg_expr)
clean_cluster_names <- sub("^g", "", raw_cluster_names)

cluster_to_label <- setNames(rep(NA_character_, length(clean_cluster_names)), clean_cluster_names)

for (i in seq_along(raw_cluster_names)) {
  cl_raw <- raw_cluster_names[i]
  cl_clean <- clean_cluster_names[i]
  
  scores <- sapply(marker_sets, function(genes) {
    genes_present <- intersect(genes, rownames(avg_expr))
    if (length(genes_present) == 0) return(NA_real_)
    mean(avg_expr[genes_present, cl_raw, drop = TRUE], na.rm = TRUE)
  })
  
  cluster_to_label[cl_clean] <- names(which.max(scores))
}

pbmc$cell_type <- unname(cluster_to_label[as.character(Idents(pbmc))])
pbmc$cell_type <- factor(pbmc$cell_type)

print(table(pbmc$cell_type, useNA = "ifany"))

if (length(unique(na.omit(pbmc$cell_type))) < 2) {
  stop("Cell type assignment failed: fewer than two non NA classes were created.")
}

umap_celltype <- DimPlot(pbmc, reduction = "umap", group.by = "cell_type", label = TRUE) +
  ggtitle("PBMC 3k UMAP by assigned cell type")
ggsave(
  filename = file.path(project_root, "results", "figures", "umap_assigned_cell_types.png"),
  plot = umap_celltype,
  width = 9,
  height = 6
)

write.csv(
  data.frame(cluster = names(cluster_to_label), assigned_cell_type = unname(cluster_to_label)),
  file = file.path(project_root, "results", "tables", "cluster_to_celltype_map.csv"),
  row.names = FALSE
)

# -----------------------------
# Build ML feature matrix
# -----------------------------
top_n_features <- 500
selected_features <- head(VariableFeatures(pbmc), min(top_n_features, length(VariableFeatures(pbmc))))

expr_mat <- GetAssayData(pbmc, assay = "RNA", layer = "data")[selected_features, , drop = FALSE]
expr_df <- as.data.frame(t(as.matrix(expr_mat)))

expr_df$cell_type <- pbmc$cell_type
expr_df$cell_id <- rownames(expr_df)

expr_df <- expr_df[!is.na(expr_df$cell_type), , drop = FALSE]
expr_df$cell_type <- droplevels(factor(expr_df$cell_type))

cat("Full dataset cell type counts:\n")
print(table(expr_df$cell_type))

if (nlevels(expr_df$cell_type) < 2) {
  stop("Need at least two cell types before training.")
}

# -----------------------------
# Stratified train test split
# -----------------------------
set.seed(123)

train_idx <- unlist(
  lapply(split(seq_len(nrow(expr_df)), expr_df$cell_type), function(idx) {
    n_train <- max(1, floor(0.8 * length(idx)))
    sample(idx, n_train)
  })
)

train_df <- expr_df[train_idx, , drop = FALSE]
test_df  <- expr_df[-train_idx, , drop = FALSE]

train_df$cell_type <- droplevels(factor(train_df$cell_type))
test_df$cell_type  <- factor(test_df$cell_type, levels = levels(train_df$cell_type))

cat("Training set counts:\n")
print(table(train_df$cell_type))

cat("Test set counts:\n")
print(table(test_df$cell_type))

x_train <- train_df[, !(names(train_df) %in% c("cell_type", "cell_id")), drop = FALSE]
x_test  <- test_df[, !(names(test_df) %in% c("cell_type", "cell_id")), drop = FALSE]

x_train[] <- lapply(x_train, as.numeric)
x_test[]  <- lapply(x_test, as.numeric)

x_train[is.na(x_train)] <- 0
x_test[is.na(x_test)] <- 0

y_train <- train_df$cell_type
y_test  <- test_df$cell_type

cat("Training labels summary:\n")
print(table(y_train))

if (nlevels(y_train) < 2) {
  stop("Training set has fewer than two classes.")
}

# ------------------------------------------------
# PCA FEATURE ENGINEERING
# ------------------------------------------------
message("Running PCA feature engineering...")

pca_model <- prcomp(x_train, center = TRUE, scale. = TRUE)

n_pcs_ml <- min(20, ncol(pca_model$x), nrow(pca_model$x))
if (n_pcs_ml < 2) {
  stop("Too few principal components available for model training.")
}

pca_var <- summary(pca_model)$importance[2, ]
pca_cumvar <- summary(pca_model)$importance[3, ]

pca_var_df <- data.frame(
  PC = paste0("PC", seq_along(pca_var)),
  VarianceExplained = as.numeric(pca_var),
  CumulativeVariance = as.numeric(pca_cumvar)
)

write.csv(
  pca_var_df,
  file = file.path(project_root, "results", "tables", "pca_variance_explained.csv"),
  row.names = FALSE
)

pca_var_plot <- ggplot(
  pca_var_df[seq_len(min(20, nrow(pca_var_df))), ],
  aes(x = factor(PC, levels = paste0("PC", seq_len(min(20, nrow(pca_var_df))))), y = VarianceExplained)
) +
  geom_col(fill = "steelblue") +
  theme_minimal(base_size = 11) +
  labs(title = "PCA variance explained", x = "Principal component", y = "Proportion variance explained") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path(project_root, "results", "figures", "pca_variance_explained.png"),
  plot = pca_var_plot,
  width = 8,
  height = 6
)

x_train_pca <- pca_model$x[, seq_len(n_pcs_ml), drop = FALSE]
x_test_pca <- predict(pca_model, newdata = x_test)[, seq_len(n_pcs_ml), drop = FALSE]

colnames(x_train_pca) <- paste0("PC", seq_len(n_pcs_ml))
colnames(x_test_pca) <- paste0("PC", seq_len(n_pcs_ml))

# ------------------------------------------------
# Random Forest
# ------------------------------------------------
message("Training Random Forest...")

rf_model <- randomForest(
  x = x_train_pca,
  y = y_train,
  ntree = 300,
  importance = TRUE
)

rf_pred <- predict(rf_model, newdata = x_test_pca)
rf_accuracy <- mean(rf_pred == y_test)
rf_macro_f1 <- macro_f1(y_test, rf_pred)

rf_cm <- as.data.frame(table(True = y_test, Predicted = rf_pred))
write.csv(
  rf_cm,
  file = file.path(project_root, "results", "tables", "rf_confusion_matrix.csv"),
  row.names = FALSE
)

save_confusion_heatmap(
  rf_cm,
  title = sprintf("Random Forest Confusion Matrix\nAccuracy = %.3f, Macro F1 = %.3f", rf_accuracy, rf_macro_f1),
  out_file = file.path(project_root, "results", "figures", "rf_confusion_matrix.png")
)

rf_importance <- importance(rf_model)
rf_importance_df <- data.frame(
  feature = rownames(rf_importance),
  MeanDecreaseAccuracy = rf_importance[, "MeanDecreaseAccuracy"],
  MeanDecreaseGini = rf_importance[, "MeanDecreaseGini"],
  row.names = NULL
) %>%
  arrange(desc(MeanDecreaseAccuracy))

write.csv(
  rf_importance_df,
  file = file.path(project_root, "results", "tables", "rf_feature_importance.csv"),
  row.names = FALSE
)

rf_top <- rf_importance_df %>% slice_head(n = min(20, nrow(rf_importance_df)))
rf_imp_plot <- ggplot(rf_top, aes(x = reorder(feature, MeanDecreaseAccuracy), y = MeanDecreaseAccuracy)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_minimal(base_size = 11) +
  labs(title = "Random Forest top PCA features", x = "Principal component", y = "Mean Decrease Accuracy")

ggsave(
  filename = file.path(project_root, "results", "figures", "rf_feature_importance.png"),
  plot = rf_imp_plot,
  width = 8,
  height = 6
)

# -----------------------------
# XGBoost
# -----------------------------
message("Training XGBoost...")

label_levels <- levels(y_train)
if (!identical(levels(y_test), label_levels)) {
  stop("Training and test label levels differ.")
}
y_train_num <- match(as.character(y_train), label_levels) - 1L
y_test_num  <- match(as.character(y_test), label_levels) - 1L
stopifnot(!anyNA(y_train_num), !anyNA(y_test_num))

dtrain <- xgb.DMatrix(data = as.matrix(x_train_pca), label = y_train_num)
dtest  <- xgb.DMatrix(data = as.matrix(x_test_pca), label = y_test_num)

xgb_params <- list(
  objective = "multi:softprob",
  num_class = length(label_levels),
  eval_metric = "mlogloss",
  max_depth = 6,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8
)

xgb_model <- xgb.train(
  params = xgb_params,
  data = dtrain,
  nrounds = 150,
  verbose = 0
)

xgb_pred_prob <- predict(xgb_model, newdata = dtest)
xgb_pred <- decode_xgb_probabilities(xgb_pred_prob, nrow(x_test_pca), label_levels)

xgb_accuracy <- mean(xgb_pred == y_test)
xgb_macro_f1 <- macro_f1(y_test, xgb_pred)

xgb_cm <- as.data.frame(table(True = y_test, Predicted = xgb_pred))
write.csv(
  xgb_cm,
  file = file.path(project_root, "results", "tables", "xgb_confusion_matrix.csv"),
  row.names = FALSE
)

save_confusion_heatmap(
  xgb_cm,
  title = sprintf("XGBoost Confusion Matrix\nAccuracy = %.3f, Macro F1 = %.3f", xgb_accuracy, xgb_macro_f1),
  out_file = file.path(project_root, "results", "figures", "xgb_confusion_matrix.png")
)

xgb_importance_df <- as.data.frame(
  xgb.importance(
    feature_names = colnames(x_train_pca),
    model = xgb_model
  )
)

write.csv(
  xgb_importance_df,
  file = file.path(project_root, "results", "tables", "xgb_feature_importance.csv"),
  row.names = FALSE
)

xgb_top <- head(xgb_importance_df, min(20, nrow(xgb_importance_df)))
xgb_imp_plot <- ggplot(xgb_top, aes(x = reorder(Feature, Gain), y = Gain)) +
  geom_col(fill = "darkorange") +
  coord_flip() +
  theme_minimal(base_size = 11) +
  labs(title = "XGBoost top PCA features", x = "Principal component", y = "Gain")

ggsave(
  filename = file.path(project_root, "results", "figures", "xgb_feature_importance.png"),
  plot = xgb_imp_plot,
  width = 8,
  height = 6
)

# -----------------------------
# Compare models
# -----------------------------
model_summary <- data.frame(
  model = c("Random Forest", "XGBoost"),
  accuracy = c(rf_accuracy, xgb_accuracy),
  macro_f1 = c(rf_macro_f1, xgb_macro_f1),
  n_train = nrow(train_df),
  n_test = nrow(test_df),
  n_features = ncol(x_train_pca)
)

write.csv(
  model_summary,
  file = file.path(project_root, "results", "tables", "model_comparison_summary.csv"),
  row.names = FALSE
)

# -----------------------------
# Predict all cells for visualization
# -----------------------------
all_expr <- GetAssayData(pbmc, assay = "RNA", layer = "data")[selected_features, , drop = FALSE]
all_expr <- as.data.frame(t(as.matrix(all_expr)))
all_expr[] <- lapply(all_expr, as.numeric)
all_expr[is.na(all_expr)] <- 0

all_expr <- align_columns(all_expr, colnames(x_train))

all_expr_pca <- predict(pca_model, newdata = all_expr)[, seq_len(n_pcs_ml), drop = FALSE]
all_expr_pca <- as.data.frame(all_expr_pca)
colnames(all_expr_pca) <- paste0("PC", seq_len(n_pcs_ml))
rownames(all_expr_pca) <- rownames(all_expr)

rf_all_pred <- predict(rf_model, newdata = all_expr_pca)

xgb_all_prob <- predict(
  xgb_model,
  newdata = xgb.DMatrix(as.matrix(all_expr_pca))
)

xgb_all_pred <- decode_xgb_probabilities(xgb_all_prob, nrow(all_expr_pca), label_levels)

names(rf_all_pred) <- rownames(all_expr_pca)
names(xgb_all_pred) <- rownames(all_expr_pca)

pred_meta <- data.frame(
  rf_pred = factor(rf_all_pred, levels = label_levels),
  xgb_pred = factor(xgb_all_pred, levels = label_levels),
  row.names = rownames(all_expr_pca)
)

pred_meta <- pred_meta[colnames(pbmc), , drop = FALSE]

if (!identical(rownames(pred_meta), colnames(pbmc))) {
  stop("Prediction metadata row names do not match Seurat cell names.")
}

pbmc <- AddMetaData(pbmc, metadata = pred_meta)

# -----------------------------
# UMAP visualization
# -----------------------------
rf_umap <- DimPlot(pbmc, reduction = "umap", group.by = "rf_pred", label = TRUE) +
  ggtitle("Random Forest predicted cell types on UMAP")

xgb_umap <- DimPlot(pbmc, reduction = "umap", group.by = "xgb_pred", label = TRUE) +
  ggtitle("XGBoost predicted cell types on UMAP")

ggsave(
  filename = file.path(project_root, "results", "figures", "umap_rf_predictions.png"),
  plot = rf_umap,
  width = 9,
  height = 6
)

ggsave(
  filename = file.path(project_root, "results", "figures", "umap_xgb_predictions.png"),
  plot = xgb_umap,
  width = 9,
  height = 6
)

# -----------------------------
# Save outputs
# -----------------------------
saveRDS(pbmc, file = file.path(project_root, "results", "pbmc_ml_project_object.rds"))
saveRDS(rf_model, file = file.path(project_root, "results", "rf_model.rds"))
saveRDS(pca_model, file = file.path(project_root, "results", "pca_model.rds"))
xgb.save(xgb_model, fname = file.path(project_root, "results", "xgb_model.json"))

message("Done. Check the results/ folder for figures and tables.")
