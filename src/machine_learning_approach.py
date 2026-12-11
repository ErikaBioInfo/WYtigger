#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Title: Machine Learning Model Evaluation Script

Author: Erika Castaneda

Description:
    Trains and evaluates Logistic Regression, Support Vector Machine (SVM), Random Forest
    and K-Nearest Neighbors (KNN) on several feature sets to classify contigs as
    autosomal (0) or sex-linked (1).

    For every feature set and model:
    - the data is split once into train (80%) and test (20%), stratified by class;
    - a pipeline StandardScaler -> SMOTE -> model is tuned with GridSearchCV
      (5-fold StratifiedKFold, macro F1) on the training set only, so scaling and
      oversampling never see validation or test data;
    - the best pipeline is evaluated on the held-out test set.
    Class imbalance is handled by SMOTE alone (no class_weight on top of it).

Inputs:
    features.csv from data_preprocessing.py
    (coverage_dif, Heterozygosity_dif, GC_dif, GC, class).

Outputs (in --outdir):
    - model_metrics.csv: accuracy, AUC, macro precision/recall/F1 and best
      hyperparameters for each feature set and model.
    - classification_reports.txt
    - confusion matrices and ROC curves per feature set and model (PDF).
    - roc_comparison.pdf: ROC curves of all models on the final feature set.

Usage:
    python machine_learning_approach.py features.csv --outdir results/ml
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from imblearn.over_sampling import SMOTE  # noqa: E402
from imblearn.pipeline import Pipeline  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import (accuracy_score, auc, classification_report,  # noqa: E402
                             confusion_matrix, f1_score, precision_score,
                             recall_score, roc_curve)
from sklearn.model_selection import GridSearchCV, StratifiedKFold, train_test_split  # noqa: E402
from sklearn.neighbors import KNeighborsClassifier  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402
from sklearn.svm import SVC  # noqa: E402

RANDOM_STATE = 42

FEATURE_SETS = [
    ["coverage_dif"],
    ["Heterozygosity_dif"],
    ["GC"],
    ["GC_dif"],
    ["coverage_dif", "GC"],
    ["coverage_dif", "Heterozygosity_dif"],
    ["GC", "Heterozygosity_dif"],
    ["GC", "Heterozygosity_dif", "coverage_dif"],
    ["GC_dif", "Heterozygosity_dif", "coverage_dif"],
]

# Feature set used for the final ROC comparison
FINAL_FEATURES = ["coverage_dif", "Heterozygosity_dif", "GC"]

MODELS = {
    "Logistic Regression": (
        LogisticRegression(max_iter=1000),
        {"C": [0.001, 0.01, 0.1, 1, 10, 100]},
    ),
    "Support Vector Machine": (
        SVC(kernel="rbf", probability=True, random_state=RANDOM_STATE),
        {"C": [0.1, 1, 10], "gamma": [0.01, 0.1, 1]},
    ),
    "Random Forest": (
        RandomForestClassifier(random_state=RANDOM_STATE),
        {
            "n_estimators": [50, 100, 200],
            "max_depth": [None, 2, 10, 20],
            "min_samples_split": [2, 5, 10],
            "min_samples_leaf": [1, 2, 4],
        },
    ),
    "K-Nearest Neighbors": (
        KNeighborsClassifier(),
        {"n_neighbors": [3, 5, 7, 9], "p": [1, 2]},
    ),
}


def tune_model(model, param_grid, X_train, y_train, n_jobs):
    """Grid search over a scaler -> SMOTE -> model pipeline on the training set."""
    pipeline = Pipeline([
        ("scaler", StandardScaler()),
        ("smote", SMOTE(random_state=RANDOM_STATE)),
        ("model", model),
    ])
    grid = {f"model__{k}": v for k, v in param_grid.items()}
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=RANDOM_STATE)
    search = GridSearchCV(pipeline, grid, cv=cv, scoring="f1_macro", n_jobs=n_jobs)
    search.fit(X_train, y_train)
    best_params = {k.removeprefix("model__"): v for k, v in search.best_params_.items()}
    return search.best_estimator_, best_params


def slug(text):
    return text.lower().replace(" ", "_").replace("-", "_")


def evaluate_model(estimator, X_test, y_test, model_name, features, outdir, report_file):
    """Evaluate a fitted pipeline on the test set; save plots and return metrics."""
    y_pred = estimator.predict(X_test)
    y_score = estimator.predict_proba(X_test)[:, 1]
    tag = f"{slug(model_name)}__{'+'.join(features)}"

    cm = confusion_matrix(y_test, y_pred, labels=[0, 1])
    fig, ax = plt.subplots(figsize=(6, 4))
    sns.heatmap(cm, annot=True, fmt="d", cmap="Blues", cbar=False, ax=ax)
    ax.set_title(f"{model_name} Confusion Matrix\n{', '.join(features)}")
    ax.set_xlabel("Predicted")
    ax.set_ylabel("True")
    fig.savefig(os.path.join(outdir, "confusion_matrices", f"{tag}.pdf"), bbox_inches="tight")
    plt.close(fig)

    fpr, tpr, _ = roc_curve(y_test, y_score)
    roc_auc = auc(fpr, tpr)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(fpr, tpr, color="darkorange", lw=2, label=f"{model_name} (AUC = {roc_auc:.2f})")
    ax.plot([0, 1], [0, 1], color="navy", lw=2, linestyle="--")
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title(f"{model_name} ROC Curve\n{', '.join(features)}")
    ax.legend(loc="lower right")
    fig.savefig(os.path.join(outdir, "roc_curves", f"{tag}.pdf"), bbox_inches="tight")
    plt.close(fig)

    report = classification_report(y_test, y_pred, labels=[0, 1],
                                   target_names=["Class 0", "Class 1"], zero_division=0)
    report_file.write(f"== {model_name} | {', '.join(features)}\n{report}\n")

    return {
        "Features": ", ".join(features),
        "Model": model_name,
        "Accuracy": accuracy_score(y_test, y_pred),
        "AUC": roc_auc,
        "Precision": precision_score(y_test, y_pred, average="macro", zero_division=0),
        "Recall": recall_score(y_test, y_pred, average="macro", zero_division=0),
        "F1": f1_score(y_test, y_pred, average="macro", zero_division=0),
    }, (fpr, tpr, roc_auc)


def main():
    parser = argparse.ArgumentParser(description="Train and evaluate contig classifiers.")
    parser.add_argument("input_file", help="features.csv from data_preprocessing.py")
    parser.add_argument("--outdir", default=".")
    parser.add_argument("--n-jobs", type=int, default=-1, help="Parallel jobs for GridSearchCV.")
    args = parser.parse_args()

    for sub in ("", "confusion_matrices", "roc_curves"):
        os.makedirs(os.path.join(args.outdir, sub), exist_ok=True)

    data = pd.read_csv(args.input_file)
    y = data["class"]

    results = []
    final_rocs = {}
    with open(os.path.join(args.outdir, "classification_reports.txt"), "w") as report_file:
        for features in FEATURE_SETS:
            X_train, X_test, y_train, y_test = train_test_split(
                data[features], y, test_size=0.2, stratify=y, random_state=RANDOM_STATE)

            for model_name, (model, param_grid) in MODELS.items():
                estimator, best_params = tune_model(model, param_grid, X_train, y_train, args.n_jobs)
                metrics, roc = evaluate_model(estimator, X_test, y_test, model_name, features,
                                              args.outdir, report_file)
                metrics["Best params"] = best_params
                results.append(metrics)
                print(f"{metrics['Features']:45s} {model_name:24s} F1={metrics['F1']:.3f} AUC={metrics['AUC']:.3f}")
                if features == FINAL_FEATURES:
                    final_rocs[model_name] = roc

    results_df = pd.DataFrame(results)
    results_df.to_csv(os.path.join(args.outdir, "model_metrics.csv"), index=False)

    # ROC comparison of all models on the final feature set (same split, tuned pipelines)
    fig, ax = plt.subplots(figsize=(10, 6))
    for model_name, (fpr, tpr, roc_auc) in final_rocs.items():
        ax.plot(fpr, tpr, lw=2, label=f"{model_name} (AUC = {roc_auc:.2f})")
    ax.plot([0, 1], [0, 1], color="gray", lw=2, linestyle="--")
    ax.set_xlim([0.0, 1.0])
    ax.set_ylim([0.0, 1.05])
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title(f"ROC Curve Comparison ({', '.join(FINAL_FEATURES)})")
    ax.legend(loc="lower right")
    fig.savefig(os.path.join(args.outdir, "roc_comparison.pdf"), bbox_inches="tight")
    plt.close(fig)

    print(results_df.to_string(index=False))


if __name__ == "__main__":
    main()
