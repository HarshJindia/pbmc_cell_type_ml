# Decode multiclass probabilities without rearranging matrix-valued predictions.
decode_xgb_probabilities <- function(prob, n_rows, label_levels) {
  n_classes <- length(label_levels)
  stopifnot(n_rows > 0L, n_classes > 1L, !anyDuplicated(label_levels))

  if (is.matrix(prob)) {
    # Modern XGBoost R returns [observations, classes].
    if (!identical(as.integer(dim(prob)), as.integer(c(n_rows, n_classes)))) {
      stop("Unexpected multiclass prediction matrix shape.")
    }
    mat <- prob
  } else if (is.numeric(prob) && is.null(dim(prob)) &&
             length(prob) == n_rows * n_classes) {
    # Older versions return a flat vector ordered by observation.
    mat <- matrix(prob, nrow = n_rows, ncol = n_classes, byrow = TRUE)
  } else {
    stop("Unexpected multiclass prediction output.")
  }

  if (!is.numeric(mat) || any(!is.finite(mat)) ||
      any(mat < -1e-6) || any(mat > 1 + 1e-6) ||
      any(abs(rowSums(mat) - 1) > 1e-5)) {
    stop("Invalid multiclass probabilities.")
  }
  factor(label_levels[max.col(mat, ties.method = "first")],
         levels = label_levels)
}
