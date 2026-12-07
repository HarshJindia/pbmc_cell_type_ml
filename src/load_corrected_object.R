# Load the original Seurat snapshot with corrected predictions attached.
# Usage: Rscript src/load_corrected_object.R (writes a local corrected RDS).
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS("results/source_snapshot/pbmc_ml_project_object.rds")
pred <- read.csv("results/tables/xgb_corrected_predictions.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(pred$cell_id), setequal(pred$cell_id, colnames(obj)))
pred <- pred[match(colnames(obj), pred$cell_id), , drop = FALSE]
stopifnot(identical(pred$cell_id, colnames(obj)))
obj$xgb_pred <- factor(pred$xgb_pred, levels = levels(obj$cell_type))
saveRDS(obj, "results/pbmc_ml_project_object.rds")
