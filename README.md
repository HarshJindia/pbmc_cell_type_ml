# PBMC cell type classification with machine learning

![Benchmark checks](https://github.com/HarshJindia/pbmc_cell_type_ml/actions/workflows/checks.yml/badge.svg)

This project compares Random Forest and XGBoost for cell type classification in the public PBMC 3k dataset from 10x Genomics. I used Seurat for preprocessing and PCA before training both models in R.

## Results

| Model | Accuracy | Macro F1 |
| --- | ---: | ---: |
| Random Forest | 97.55% | 0.883 |
| XGBoost | 98.49% | 0.988 |

I used the same 20 principal components and the same split for both models: 2,108 training cells and 530 test cells. After fixing how the XGBoost probabilities were read, the original model correctly predicted 522 of the 530 test cells. Neither model was retrained, and the split and labels remain unchanged. See the [comparison table](results/tables/model_comparison_summary.csv) and [verification notes](docs/xgboost_evaluation.md).

| Random Forest confusion matrix | XGBoost confusion matrix |
| --- | --- |
| ![Random Forest confusion matrix](results/figures/rf_confusion_matrix.png) | ![XGBoost confusion matrix](results/figures/xgb_confusion_matrix.png) |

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

To verify the published comparison directly from the original stored artifacts, without retraining:

```bash
python -m pip install -r requirements-audit.txt
python src/verify_saved_xgb.py
Rscript tests/test_xgb_decode.R
```

The original Seurat snapshot is preserved under `results/source_snapshot/`. To load the object with the corrected prediction metadata and save a local RDS, run `Rscript src/load_corrected_object.R`.

## Repository contents

| Path | Purpose |
| --- | --- |
| [src/](src/) | Package installation and end to end classification script |
| [results/figures/](results/figures/) | UMAPs, confusion matrices and PCA feature importance |
| [results/tables/](results/tables/) | Marker tables, model comparison and evaluation results |
| [results/](results/) | Saved trained models, original source snapshot and corrected evaluation artifacts |

## What the results tell us

The labels come from marker based annotation, and feature selection and clustering were done before splitting the cells. All cells also come from the same sample. The accuracy therefore shows how well the models recover those labels within this dataset. Testing on other donors would need a separate split and preprocessing fitted on the training data.
