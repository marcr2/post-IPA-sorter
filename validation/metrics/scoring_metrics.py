"""Metrics for evaluating pathway scoring performance.

Computes classification metrics (sensitivity, specificity, F1) and
score distribution statistics for backtesting.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)


def compute_classification_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    y_score: np.ndarray | None = None,
) -> dict:
    """Compute classification metrics for binary classification.

    Parameters
    ----------
    y_true : np.ndarray
        True labels (1 for positive controls, 0 for negative controls)
    y_pred : np.ndarray
        Predicted labels (bc_relevance_pass boolean converted to int)
    y_score : np.ndarray, optional
        Continuous scores (bc_relevance_score) for ROC AUC

    Returns
    -------
    dict
        Dictionary with metrics:
        - sensitivity (recall, true positive rate)
        - specificity (true negative rate)
        - precision (positive predictive value)
        - f1_score
        - accuracy
        - roc_auc (if y_score provided)
        - confusion_matrix: [[TN, FP], [FN, TP]]
    """
    # Handle edge cases
    if len(y_true) == 0 or len(y_pred) == 0:
        return {
            "sensitivity": 0.0,
            "specificity": 0.0,
            "precision": 0.0,
            "f1_score": 0.0,
            "accuracy": 0.0,
            "roc_auc": 0.0,
            "confusion_matrix": [[0, 0], [0, 0]],
        }

    # Compute confusion matrix
    cm = confusion_matrix(y_true, y_pred, labels=[0, 1])
    tn, fp, fn, tp = cm.ravel()

    # Compute metrics
    sensitivity = recall_score(y_true, y_pred, zero_division=0.0)  # TP / (TP + FN)
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0  # TN / (TN + FP)
    precision = precision_score(y_true, y_pred, zero_division=0.0)  # TP / (TP + FP)
    f1 = f1_score(y_true, y_pred, zero_division=0.0)
    accuracy = accuracy_score(y_true, y_pred)

    metrics = {
        "sensitivity": float(sensitivity),
        "specificity": float(specificity),
        "precision": float(precision),
        "f1_score": float(f1),
        "accuracy": float(accuracy),
        "confusion_matrix": cm.tolist(),
        "true_positives": int(tp),
        "false_positives": int(fp),
        "true_negatives": int(tn),
        "false_negatives": int(fn),
    }

    # Add ROC AUC if continuous scores provided
    if y_score is not None and len(np.unique(y_true)) > 1:
        try:
            roc_auc = roc_auc_score(y_true, y_score)
            metrics["roc_auc"] = float(roc_auc)
        except Exception:
            metrics["roc_auc"] = 0.0
    else:
        metrics["roc_auc"] = 0.0

    return metrics


def analyze_score_distributions(
    positive_scores: np.ndarray,
    negative_scores: np.ndarray,
) -> dict:
    """Analyze score distributions for positive and negative controls.

    Parameters
    ----------
    positive_scores : np.ndarray
        Scores for positive controls
    negative_scores : np.ndarray
        Scores for negative controls

    Returns
    -------
    dict
        Dictionary with statistics:
        - positive_scores: {mean, median, std, min, max, q25, q75}
        - negative_scores: {mean, median, std, min, max, q25, q75}
        - score_separation: mean(positive) - mean(negative)
    """
    def _compute_stats(scores: np.ndarray) -> dict:
        """Compute summary statistics for a score array."""
        if len(scores) == 0:
            return {
                "mean": 0.0,
                "median": 0.0,
                "std": 0.0,
                "min": 0.0,
                "max": 0.0,
                "q25": 0.0,
                "q75": 0.0,
            }

        return {
            "mean": float(np.mean(scores)),
            "median": float(np.median(scores)),
            "std": float(np.std(scores)),
            "min": float(np.min(scores)),
            "max": float(np.max(scores)),
            "q25": float(np.percentile(scores, 25)),
            "q75": float(np.percentile(scores, 75)),
        }

    pos_stats = _compute_stats(positive_scores)
    neg_stats = _compute_stats(negative_scores)

    separation = pos_stats["mean"] - neg_stats["mean"]

    return {
        "positive_scores": pos_stats,
        "negative_scores": neg_stats,
        "score_separation": float(separation),
    }


def identify_failures(
    results_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Identify positive controls that failed and negative controls that passed.

    Parameters
    ----------
    results_df : pd.DataFrame
        Backtesting results with columns: Pathway, Label, bc_relevance_pass

    Returns
    -------
    failures_df : pd.DataFrame
        Positive controls with bc_relevance_pass=False (false negatives)
    false_positives_df : pd.DataFrame
        Negative controls with bc_relevance_pass=True (false positives)
    """
    # False negatives: positive controls that failed
    failures_mask = (results_df["Label"] == "positive") & (~results_df["bc_relevance_pass"])
    failures_df = results_df[failures_mask].copy()

    # False positives: negative controls that passed
    fp_mask = (results_df["Label"] == "negative") & (results_df["bc_relevance_pass"])
    false_positives_df = results_df[fp_mask].copy()

    # Sort by score (ascending for failures, descending for false positives)
    if len(failures_df) > 0:
        failures_df = failures_df.sort_values("bc_relevance_score")

    if len(false_positives_df) > 0:
        false_positives_df = false_positives_df.sort_values("bc_relevance_score", ascending=False)

    return failures_df, false_positives_df


def compute_pass_rates(results_df: pd.DataFrame) -> dict:
    """Compute pass rates for positive and negative controls.

    Parameters
    ----------
    results_df : pd.DataFrame
        Backtesting results with columns: Label, bc_relevance_pass

    Returns
    -------
    dict
        Pass rates:
        - positive_pass_rate
        - negative_pass_rate
        - positive_count
        - negative_count
    """
    positive_mask = results_df["Label"] == "positive"
    negative_mask = results_df["Label"] == "negative"

    n_positive = positive_mask.sum()
    n_negative = negative_mask.sum()

    n_positive_pass = (positive_mask & results_df["bc_relevance_pass"]).sum()
    n_negative_pass = (negative_mask & results_df["bc_relevance_pass"]).sum()

    positive_pass_rate = n_positive_pass / n_positive if n_positive > 0 else 0.0
    negative_pass_rate = n_negative_pass / n_negative if n_negative > 0 else 0.0

    return {
        "positive_pass_rate": float(positive_pass_rate),
        "negative_pass_rate": float(negative_pass_rate),
        "positive_count": int(n_positive),
        "negative_count": int(n_negative),
        "positive_pass_count": int(n_positive_pass),
        "negative_pass_count": int(n_negative_pass),
    }
