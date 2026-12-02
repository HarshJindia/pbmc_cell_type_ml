# PBMC cell-type classification with machine learning

A reproducible R workflow that compares Random Forest and XGBoost for broad immune-cell classification using the public 10x Genomics PBMC 3k dataset.

## Results

| Model | Accuracy | Macro F1 |
| --- | ---: | ---: |
| Random Forest | 97.55% | 0.883 |
| XGBoost | 17.36% | 0.142 |

The recorded run used 2,108 training cells, 530 test cells and 20 principal components. Random Forest performed substantially better in this particular experiment; the low XGBoost performance is retained as a result rather than hidden. These metrics are reproducible targets from the committed [comparison table](results/tables/model_comparison_summary.csv), not a claim of external validation.

| Marker-derived cell types | Random Forest confusion matrix |
| --- | --- |
| ![Marker-derived cell types](results/figures/umap_assigned_cell_types.png) | ![Random Forest confusion matrix](results/figures/rf_confusion_matrix.png) |

## Analysis workflow

1. Download and preprocess the PBMC 3k expression matrix using Seurat.
2. Perform quality control, normalization, variable-gene selection, PCA, clustering and UMAP.
3. Assign broad immune-cell labels using canonical marker sets.
4. Perform a stratified train/test split and fit PCA on training cells.
5. Train Random Forest and XGBoost classifiers.
6. Evaluate accuracy, macro F1, confusion matrices and feature importance.

## Reproduce the analysis

From the repository root, run:

```bash
Rscript src/install_packages.R
Rscript src/train_pbmc_cell_type_classifier.R
```

The workflow downloads the public data automatically and writes figures and tables under `results/`. R packages include Seurat, Matrix, dplyr, ggplot2, randomForest and xgboost.

## Repository contents

| Path | Purpose |
| --- | --- |
| [src/](src/) | Package installation and end-to-end classification script |
| [results/figures/](results/figures/) | UMAPs, confusion matrices and PCA feature importance |
| [results/tables/](results/tables/) | Marker tables, model comparison and evaluation results |
| [results/](results/) | Saved object and model artifacts |

## Interpretation and limitations

The target labels are marker-derived annotations, rather than independently validated clinical labels. Feature selection and clustering use the full dataset before the cell-level split, and cells share the same source sample. Consequently, the held-out metrics describe this internal exercise, not generalization to new donors or datasets. A future evaluation should split by donor and fit all data-dependent preprocessing within the training partition.
