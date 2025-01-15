# PBMC Cell Type Classification Using Machine Learning in R

## Overview

This project builds a machine learning workflow to classify cell types from single cell RNA sequencing data using the public PBMC 3k dataset from 10x Genomics.

The analysis combines standard single cell preprocessing in Seurat with supervised machine learning models in R. Broad immune cell labels are assigned using canonical marker genes, and the resulting labeled dataset is used to train and compare Random Forest and XGBoost classifiers.

## Dataset

Public PBMC 3k dataset from 10x Genomics

## Objectives

1. Preprocess and cluster PBMC single cell RNA seq data
2. Assign broad cell type labels using canonical markers
3. Build a machine learning feature matrix from variable genes
4. Apply PCA based feature engineering
5. Train and evaluate Random Forest and XGBoost models
6. Visualize predicted cell types on UMAP

## Workflow

1. Download PBMC 3k data from 10x Genomics
2. Create Seurat object and perform quality control
3. Normalize data and identify variable genes
4. Run PCA, nearest neighbor graph construction, clustering, and UMAP
5. Identify cluster markers
6. Assign broad cell type labels using marker gene sets
7. Select top variable genes for machine learning
8. Split labeled cells into training and test sets
9. Apply Principal Component Analysis for feature engineering
10. Train Random Forest and XGBoost classifiers
11. Compare model performance using accuracy and macro F1 score
12. Save confusion matrices, feature importance results, and prediction plots

## Tools and Packages

R  
Seurat  
Matrix  
dplyr  
ggplot2  
randomForest  
xgboost  

## Output Files

The script generates the following outputs inside the `results` folder:

### Figures

`umap_clusters.png`  
`umap_assigned_cell_types.png`  
`pca_variance_explained.png`  
`rf_confusion_matrix.png`  
`xgb_confusion_matrix.png`  
`rf_feature_importance.png`  
`xgb_feature_importance.png`  
`umap_rf_predictions.png`  
`umap_xgb_predictions.png`

### Tables

`cluster_markers.csv`  
`top10_markers_per_cluster.csv`  
`cluster_to_celltype_map.csv`  
`pca_variance_explained.csv`  
`rf_confusion_matrix.csv`  
`xgb_confusion_matrix.csv`  
`rf_feature_importance.csv`  
`xgb_feature_importance.csv`  
`model_comparison_summary.csv`

## How to Run

Set your working directory to the project folder and run:


source("src/train_pbmc_cell_type_classifier.R")