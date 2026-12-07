# XGBoost prediction verification

The original XGBoost evaluation used `multi:softprob`, but treated every prediction output as a flat vector. XGBoost R 3.x returns a multiclass probability matrix with observations as rows and classes as columns. Calling `matrix(..., byrow = TRUE)` on that already-matrix-valued output rearranged the values because R stores matrices in column-major order. This affected both held-out evaluation and the all-cell visualization.

The corrected decoder preserves an existing matrix, handles the older flat-vector format, checks dimensions and probability row sums, and uses deterministic first-class tie-breaking.

## Verification without retraining

The saved XGBoost model was created with XGBoost 3.2.0. The original PCA training-score row names identify the original 2,108 training cells; the other 530 cells form the test set. Applying the saved centering, scaling and rotation to the saved expression data reproduced the stored training scores to within 5.7e-14 maximum absolute difference.

Re-evaluating the original classifier using the corrected probability rows yielded 522 correct held-out predictions out of 530 (98.49% accuracy, 0.9885 macro F1). The saved Random Forest score remained 517/530 (97.55%, 0.8830 macro F1). No classifier was retrained or selected using test accuracy.

As a diagnostic, emulating the erroneous reshape recovered 93/530 correct predictions with deterministic tie-breaking, compared with the archived R output of 92/530 using the original random tie-breaking convention. On the all-cell evaluation, the erroneous reshape reproduced 99.77% of the archived predictions. These checks identify the decoding problem rather than a poorly trained model.

The [verification script](../src/verify_saved_xgb.py) checks the current results from the saved artifacts. The original Seurat object and invalid historical confusion matrix are kept explicitly as a source snapshot, not as current evaluation outputs. The corrected prediction CSV, model comparison, confusion matrix and UMAP are in the main results directory.

This remains a within-sample benchmark of marker-derived labels, not external donor-level validation.

Reference: [XGBoost R prediction API](https://xgboost.readthedocs.io/en/latest/r_docs/R-package/docs/reference/predict.xgb.Booster.html).
