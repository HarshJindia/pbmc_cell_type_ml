"""Re-evaluate the saved classifier on its original train/test split.

No model fitting, label changes, or external data downloads are needed.
The saved PCA training-score row names identify the original training cells.
"""
import argparse
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import rdata
from rdata.parser import RObjectType
from scipy import sparse
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score
import xgboost as xgb

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
SNAPSHOT = RESULTS / "source_snapshot"
conv = rdata.conversion.convert


def slots(obj):
    """Collect selected attributes of a parsed R object."""
    result = {}
    attr = obj.attributes
    while attr and attr.info.type == RObjectType.LIST:
        tag = attr.tag
        while tag.info.type == RObjectType.REF:
            tag = tag.referenced_object
        result[tag.value.value.decode()] = attr.value[0]
        attr = attr.value[1]
    return result


def evaluate():
    # Read only the slots needed for the existing stored benchmark.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        root = rdata.parser.parse_file(
            SNAPSHOT / "pbmc_ml_project_object.rds"
        ).object
        obj = slots(root)
        meta = conv(obj["meta.data"])
        rna = slots(obj["assays"].value[0])
        layer_names = conv(slots(rna["layers"])["names"])
        data = slots(rna["layers"].value[list(layer_names).index("data")])
        counts = sparse.csc_matrix(
            (conv(data["x"]), conv(data["i"]), conv(data["p"])),
            shape=tuple(conv(data["Dim"])),
        )
        features = conv(rna["features"])
        cells = conv(rna["cells"])
        assert features.sel(dim_1="data").values.all()
        assert cells.sel(dim_1="data").values.all()
        gene_ids = pd.Index(features.coords["dim_0"].values.astype(str))
        cell_ids = pd.Index(cells.coords["dim_0"].values.astype(str))
        pca = rdata.read_rds(RESULTS / "pca_model.rds")
        reductions = obj["reductions"]
        reduction_names = conv(slots(reductions)["names"])
        umap = conv(slots(reductions.value[list(reduction_names).index("umap")])["cell.embeddings"])

    assert cell_ids.is_unique and gene_ids.is_unique
    assert meta.index.astype(str).equals(cell_ids)
    assert np.array_equal(umap.coords["dim_0"].values.astype(str), cell_ids)
    selected = pd.Index(pca["rotation"].coords["dim_0"].values.astype(str))
    train_ids = pd.Index(pca["x"].coords["dim_0"].values.astype(str))
    assert train_ids.is_unique and len(train_ids) == 2108
    ix = gene_ids.get_indexer(selected)
    train_ix = cell_ids.get_indexer(train_ids)
    assert (ix >= 0).all() and (train_ix >= 0).all()
    assert np.array_equal(pca["center"].coords["dim_0"].values.astype(str), selected)
    assert np.array_equal(pca["scale"].coords["dim_0"].values.astype(str), selected)
    assert len(selected) == 500

    # Apply the stored training-only PCA without refitting.
    X = counts[ix, :].T.toarray()
    Z = ((X - pca["center"].values) / pca["scale"].values) @ pca["rotation"].values[:, :20]
    error = float(np.abs(Z[train_ix] - pca["x"].values[:, :20]).max())
    assert error < 1e-8, f"Stored PCA scores did not reproduce: {error}"
    test = ~cell_ids.isin(train_ids)
    assert test.sum() == 530
    labels = meta["cell_type"].astype(str).to_numpy()
    rf = meta["rf_pred"].astype(str).to_numpy()
    levels = meta["cell_type"].cat.categories.astype(str).tolist()
    old = pd.read_csv(SNAPSHOT / "legacy_xgb_confusion_matrix.csv")
    assert levels == old["True"].drop_duplicates().tolist()
    old_matrix = old.pivot(index="True", columns="Predicted", values="Freq").loc[levels, levels].to_numpy()

    model = xgb.Booster()
    model.load_model(RESULTS / "xgb_model.json")
    prob = model.predict(xgb.DMatrix(Z, feature_names=[f"PC{i}" for i in range(1, 21)]))
    assert prob.shape == (len(cell_ids), len(levels))
    assert np.isfinite(prob).all() and np.allclose(prob.sum(axis=1), 1, atol=1e-6)

    # Retain per-observation rows rather than reshaping an existing matrix.
    correct = np.asarray(levels)[prob.argmax(axis=1)]
    test_prob = prob[test]
    # R's historical matrix(prob, byrow=TRUE) call consumed a column-major
    # matrix as a flat vector. Emulate it for the diagnosis only.
    scrambled = test_prob.ravel(order="F").reshape(test_prob.shape)
    old_pred = np.asarray(levels)[scrambled.argmax(axis=1)]
    bad_cm = confusion_matrix(labels[test], old_pred, labels=levels)
    old_all = np.asarray(levels)[prob.ravel(order="F").reshape(prob.shape).argmax(axis=1)]
    agreement = float(np.mean(old_all == meta["xgb_pred"].astype(str).to_numpy()))

    def row(name, predictions):
        return {
            "model": name,
            "accuracy": accuracy_score(labels[test], predictions[test]),
            "macro_f1": f1_score(labels[test], predictions[test], labels=levels,
                                 average="macro", zero_division=0),
            "n_train": len(train_ids), "n_test": int(test.sum()), "n_features": Z.shape[1],
        }

    summary = pd.DataFrame([row("Random Forest", rf), row("XGBoost", correct)])
    cm = confusion_matrix(labels[test], correct[test], labels=levels)
    cm_table = pd.DataFrame(
        [(true, pred, int(cm[i, j])) for j, pred in enumerate(levels) for i, true in enumerate(levels)],
        columns=["True", "Predicted", "Freq"],
    )
    predictions = pd.DataFrame({
        "cell_id": cell_ids, "split": np.where(test, "test", "train"), "xgb_pred": correct
    })
    audit = {
        "pca_training_max_absolute_difference": error,
        "legacy_reported_correct": int(np.trace(old_matrix)),
        "legacy_reshape_correct_with_first_tie": int(np.trace(bad_cm)),
        "legacy_all_cell_prediction_agreement": agreement,
        "corrected_test_correct": int(np.trace(cm)),
        "test_cells": int(test.sum()),
    }
    # The archived code used random tie-breaking; exact emulation need not reproduce each tie.
    assert abs(audit["legacy_reported_correct"] - audit["legacy_reshape_correct_with_first_tie"]) <= 2
    assert agreement > .99
    print(summary.to_string(index=False))
    print(audit)
    return summary, cm_table, predictions, audit, levels, cm, umap.values


def write_outputs(summary, cm_table, predictions, audit, levels, cm, umap):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    summary.to_csv(TABLES / "model_comparison_summary.csv", index=False)
    cm_table.to_csv(TABLES / "xgb_confusion_matrix.csv", index=False)
    predictions.to_csv(TABLES / "xgb_corrected_predictions.csv", index=False)
    pd.DataFrame([audit]).to_csv(TABLES / "xgb_prediction_audit.csv", index=False)

    fig, ax = plt.subplots(figsize=(8, 6))
    image = ax.imshow(cm, cmap="Blues")
    for i in range(len(levels)):
        for j in range(len(levels)):
            ax.text(j, i, str(cm[i, j]), ha="center", va="center",
                    color="white" if cm[i, j] > cm.max() / 2 else "black")
    ax.set_xticks(range(len(levels)), levels, rotation=35, ha="right")
    ax.set_yticks(range(len(levels)), levels)
    ax.set_xlabel("Predicted label")
    ax.set_ylabel("Reference label")
    result = summary.iloc[1]
    ax.set_title(f"XGBoost confusion matrix (held-out cells)\nAccuracy = {result.accuracy:.3f}, Macro F1 = {result.macro_f1:.3f}")
    fig.colorbar(image, ax=ax, shrink=.8, label="Cells")
    fig.tight_layout()
    fig.savefig(RESULTS / "figures" / "xgb_confusion_matrix.png", dpi=150)
    plt.close(fig)

    # Use saved UMAP coordinates; this is an all-cell visualization, not a test metric.
    fig, ax = plt.subplots(figsize=(9, 6))
    palette = ["#3976A8", "#D98850", "#679B64", "#9266A5", "#B7A146"]
    for label, color in zip(levels, palette):
        mask = predictions["xgb_pred"].eq(label).to_numpy()
        ax.scatter(umap[mask, 0], umap[mask, 1], s=9, c=color,
                   label=label, alpha=.8, linewidths=0)
    ax.set_title("XGBoost predicted cell types on the saved UMAP (all cells)")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.02, .5))
    fig.tight_layout()
    fig.savefig(RESULTS / "figures" / "umap_xgb_predictions.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true", help="Regenerate corrected output files")
    args = parser.parse_args()
    summary, cm_table, predictions, audit, levels, cm, umap = evaluate()
    if args.write:
        write_outputs(summary, cm_table, predictions, audit, levels, cm, umap)
    else:
        pd.testing.assert_frame_equal(summary, pd.read_csv(TABLES / "model_comparison_summary.csv"),
                                      check_exact=False, rtol=1e-12)
        pd.testing.assert_frame_equal(cm_table, pd.read_csv(TABLES / "xgb_confusion_matrix.csv"))
        pd.testing.assert_frame_equal(predictions, pd.read_csv(TABLES / "xgb_corrected_predictions.csv"))
        print("Published evaluation artifacts verified.")


if __name__ == "__main__":
    main()
