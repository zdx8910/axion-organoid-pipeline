#!/usr/bin/env python3
"""Classify groups from wide MEA feature tables and report feature importance."""

from __future__ import annotations

import argparse
import json
import math
import warnings
from pathlib import Path
from typing import Dict, List, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from _figure_style import save_figure

try:
    from sklearn.decomposition import PCA
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.inspection import permutation_importance
    from sklearn.linear_model import LogisticRegression
    from sklearn.linear_model import LogisticRegressionCV
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import LabelEncoder, StandardScaler
    from sklearn.exceptions import ConvergenceWarning
except ImportError as exc:  # pragma: no cover - user-facing failure path
    raise SystemExit(
        "scikit-learn is required for classify_groups_features.py. "
        "Install it with `python -m pip install -r requirements.txt`."
    ) from exc


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Classify groups from a wide MEA feature matrix")
    parser.add_argument("--features-csv", required=True, help="Wide feature CSV")
    parser.add_argument("--groups-csv", required=True, help="CSV with columns well,group")
    parser.add_argument("--output-dir", required=True, help="Directory for classification outputs")
    parser.add_argument("--prefix", default="classification", help="Output prefix")
    parser.add_argument("--div", type=int, help="Use a single DIV")
    parser.add_argument("--pool-divs", action="store_true", help="Pool all DIVs as separate samples")
    parser.add_argument("--rng-seed", type=int, default=42, help="RNG seed")
    parser.add_argument("--n-bootstrap", type=int, default=1000, help="Bootstrap resamples for confidence intervals")
    parser.add_argument("--rf-estimators", type=int, default=500, help="Random-forest tree count")
    parser.add_argument("--permutation-repeats", type=int, default=50, help="Permutation-importance repeats")
    return parser.parse_args()


NON_FEATURE_COLUMNS = {"recording_id", "well", "div", "method", "group", "qc_reason"}


def bootstrap_metric(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    y_prob: np.ndarray,
    n_classes: int,
    metric_name: str,
    rng: np.random.Generator,
    n_bootstrap: int,
) -> tuple[float, float]:
    values: List[float] = []
    if y_true.size == 0:
        return float("nan"), float("nan")
    for _ in range(int(n_bootstrap)):
        indices = rng.integers(0, y_true.size, size=y_true.size)
        sample_true = y_true[indices]
        if np.unique(sample_true).size < min(2, n_classes):
            continue
        sample_pred = y_pred[indices]
        if metric_name == "balanced_accuracy":
            score = balanced_accuracy_score(sample_true, sample_pred)
        else:
            if n_classes == 2:
                score = roc_auc_score(sample_true, y_prob[indices, 1])
            else:
                score = roc_auc_score(sample_true, y_prob[indices], multi_class="ovr", average="weighted")
        values.append(float(score))
    if not values:
        return float("nan"), float("nan")
    return float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


def top_logistic_coefficients(model: LogisticRegressionCV, feature_names: Sequence[str]) -> List[Dict[str, object]]:
    coef = np.asarray(model.coef_, dtype=float)
    if coef.ndim == 1:
        coef = coef[np.newaxis, :]
    magnitude = np.max(np.abs(coef), axis=0)
    sign_row = np.argmax(np.abs(coef), axis=0)
    sign = np.array([np.sign(coef[row_idx, col_idx]) for col_idx, row_idx in enumerate(sign_row)], dtype=float)
    rows: List[Dict[str, object]] = []
    for feature_name, magnitude_value, sign_value in zip(feature_names, magnitude, sign):
        if magnitude_value <= 0:
            continue
        rows.append(
            {
                "model": "logistic_l1",
                "feature": feature_name,
                "importance": float(magnitude_value),
                "direction": float(sign_value),
            }
        )
    return rows


def main() -> None:
    args = parse_args()
    features_df = pd.read_csv(args.features_csv)
    groups_df = pd.read_csv(args.groups_csv, dtype=str, keep_default_na=False)
    if not {"well", "group"}.issubset(groups_df.columns):
        raise ValueError("groups CSV must contain columns: well, group")
    groups_df["well"] = groups_df["well"].astype(str).str.upper()
    groups_df["group"] = groups_df["group"].astype(str).str.strip()

    features_df["well"] = features_df["well"].astype(str).str.upper()
    group_lookup = groups_df.set_index("well")["group"].to_dict()
    if "group" not in features_df.columns:
        features_df["group"] = features_df["well"].map(group_lookup)
    else:
        missing_group = features_df["group"].isna() | (features_df["group"].astype(str).str.strip() == "")
        features_df.loc[missing_group, "group"] = features_df.loc[missing_group, "well"].map(group_lookup)

    if args.div is not None:
        features_df["div"] = pd.to_numeric(features_df["div"], errors="coerce")
        features_df = features_df[features_df["div"] == int(args.div)].copy()
    elif not args.pool_divs:
        features_df["div"] = pd.to_numeric(features_df.get("div"), errors="coerce")

    features_df = features_df.dropna(subset=["group"]).reset_index(drop=True)
    if features_df.empty:
        raise ValueError("No rows remain after applying the requested DIV/group filters.")

    feature_cols: List[str] = []
    for column in features_df.columns:
        if column in NON_FEATURE_COLUMNS:
            continue
        numeric = pd.to_numeric(features_df[column], errors="coerce")
        if numeric.notna().any():
            feature_cols.append(column)
            features_df[column] = numeric

    if not feature_cols:
        raise ValueError("No numeric feature columns were found.")

    missing_fraction = features_df[feature_cols].isna().mean(axis=0)
    feature_cols = [column for column in feature_cols if missing_fraction[column] <= 0.5]
    if not feature_cols:
        raise ValueError("All candidate features were too sparse (>50% missing).")

    X = features_df[feature_cols].copy()
    y_labels = features_df["group"].astype(str).to_numpy()
    encoder = LabelEncoder()
    y = encoder.fit_transform(y_labels)
    class_counts = pd.Series(y).value_counts()
    min_class_count = int(class_counts.min())
    if min_class_count < 2:
        raise ValueError("Each group needs at least 2 samples for classification.")
    cv_splits = min(5, min_class_count)
    if cv_splits < 2:
        raise ValueError("Not enough samples per class for stratified cross-validation.")

    rng = np.random.default_rng(int(args.rng_seed))
    skf = StratifiedKFold(n_splits=cv_splits, shuffle=True, random_state=int(args.rng_seed))

    logistic_cv = LogisticRegressionCV(
        Cs=np.logspace(-3, 3, 10),
        cv=cv_splits,
        penalty="l1",
        solver="saga",
        class_weight="balanced",
        scoring="balanced_accuracy",
        random_state=int(args.rng_seed),
        max_iter=4000,
        refit=True,
    )
    random_forest = RandomForestClassifier(
        n_estimators=int(args.rf_estimators),
        class_weight="balanced",
        random_state=int(args.rng_seed),
        n_jobs=-1,
    )

    prep_pipeline = Pipeline(
        steps=[
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler()),
        ]
    )
    X_prepared = prep_pipeline.fit_transform(X)

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=FutureWarning)
        warnings.filterwarnings("ignore", category=UserWarning)
        warnings.filterwarnings("ignore", category=ConvergenceWarning)
        logistic_cv.fit(X_prepared, y)
    best_c = float(np.atleast_1d(logistic_cv.C_).ravel()[0])
    logistic = LogisticRegression(
        C=best_c,
        penalty="l1",
        solver="saga",
        class_weight="balanced",
        random_state=int(args.rng_seed),
        max_iter=4000,
    )
    models = {
        "logistic_l1": logistic,
        "random_forest": random_forest,
    }
    scores_rows: List[Dict[str, object]] = []

    for model_name, estimator in models.items():
        pipeline = Pipeline(
            steps=[
                ("imputer", SimpleImputer(strategy="median")),
                ("scaler", StandardScaler()),
                ("model", estimator),
            ]
        )
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=FutureWarning)
            warnings.filterwarnings("ignore", category=UserWarning)
            warnings.filterwarnings("ignore", category=ConvergenceWarning)
            oof_prob = cross_val_predict(pipeline, X, y, cv=skf, method="predict_proba", n_jobs=1)
        oof_pred = np.argmax(oof_prob, axis=1)
        if encoder.classes_.size == 2:
            roc_auc = float(roc_auc_score(y, oof_prob[:, 1]))
        else:
            roc_auc = float(roc_auc_score(y, oof_prob, multi_class="ovr", average="weighted"))
        bal_acc = float(balanced_accuracy_score(y, oof_pred))
        roc_low, roc_high = bootstrap_metric(y, oof_pred, oof_prob, encoder.classes_.size, "roc_auc", rng, int(args.n_bootstrap))
        bal_low, bal_high = bootstrap_metric(y, oof_pred, oof_prob, encoder.classes_.size, "balanced_accuracy", rng, int(args.n_bootstrap))
        scores_rows.append(
            {
                "model": model_name,
                "n_samples": int(len(X)),
                "n_features": int(len(feature_cols)),
                "cv_folds": int(cv_splits),
                "roc_auc": roc_auc,
                "roc_auc_ci_low": roc_low,
                "roc_auc_ci_high": roc_high,
                "balanced_accuracy": bal_acc,
                "balanced_accuracy_ci_low": bal_low,
                "balanced_accuracy_ci_high": bal_high,
            }
        )

    X_scaled = X_prepared
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=FutureWarning)
        warnings.filterwarnings("ignore", category=UserWarning)
        warnings.filterwarnings("ignore", category=ConvergenceWarning)
        logistic.fit(X_scaled, y)
    random_forest.fit(X_scaled, y)

    importance_rows = top_logistic_coefficients(logistic, feature_cols)
    permutation = permutation_importance(
        random_forest,
        X_scaled,
        y,
        n_repeats=int(args.permutation_repeats),
        random_state=int(args.rng_seed),
        scoring="balanced_accuracy",
        n_jobs=1,
    )
    for feature_name, value in zip(feature_cols, permutation.importances_mean):
        importance_rows.append(
            {
                "model": "random_forest",
                "feature": feature_name,
                "importance": float(value),
                "direction": float("nan"),
            }
        )

    pca = PCA(n_components=2, random_state=int(args.rng_seed))
    pcs = pca.fit_transform(X_scaled)
    pca_df = pd.DataFrame(
        {
            "pc1": pcs[:, 0],
            "pc2": pcs[:, 1],
            "group": y_labels,
        }
    )

    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    scores_path = output_dir / f"{args.prefix}_classification_scores.csv"
    importance_path = output_dir / f"{args.prefix}_feature_importance.csv"
    pca_path = output_dir / f"{args.prefix}_pca_scatter.png"
    bar_path = output_dir / f"{args.prefix}_top_features_bar.png"
    metadata_path = output_dir / f"{args.prefix}_classification_metadata.json"

    pd.DataFrame(scores_rows).to_csv(scores_path, index=False)
    importance_df = pd.DataFrame(importance_rows).sort_values(["model", "importance"], ascending=[True, False])
    importance_df.to_csv(importance_path, index=False)

    fig, ax = plt.subplots(figsize=(8, 6))
    for group_name, subset in pca_df.groupby("group"):
        ax.scatter(subset["pc1"], subset["pc2"], s=55, alpha=0.85, label=group_name)
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_title("PCA of standardised MEA feature matrix")
    ax.legend(frameon=False)
    ax.grid(alpha=0.2, linestyle="--")
    save_figure(fig, pca_path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    top_bar = (
        importance_df[importance_df["model"] == "random_forest"]
        .sort_values("importance", ascending=False)
        .head(15)
        .iloc[::-1]
    )
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.barh(top_bar["feature"], top_bar["importance"], color="#35608d")
    ax.set_xlabel("Permutation importance")
    ax.set_title("Top random-forest features")
    save_figure(fig, bar_path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    metadata = {
        "features_csv": str(Path(args.features_csv).resolve()),
        "groups_csv": str(Path(args.groups_csv).resolve()),
        "div": args.div,
        "pool_divs": bool(args.pool_divs),
        "rng_seed": int(args.rng_seed),
        "n_bootstrap": int(args.n_bootstrap),
        "rf_estimators": int(args.rf_estimators),
        "permutation_repeats": int(args.permutation_repeats),
        "classes": encoder.classes_.tolist(),
        "feature_cols": feature_cols,
        "cv_folds": int(cv_splits),
        "best_logistic_c": best_c,
    }
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Wrote: {scores_path}")
    print(f"Wrote: {importance_path}")
    print(f"Wrote: {pca_path}")
    print(f"Wrote: {bar_path}")
    print(f"Wrote: {metadata_path}")


if __name__ == "__main__":
    main()
