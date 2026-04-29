"""Rigorous investigation of bc_relevance_score thresholds.

Builds a substantially expanded control set (positive + negative pathways
drawn from KEGG, MSigDB Hallmark, and curated literature), then:

  1. Scores every control pathway with the *current* pipeline parameters.
  2. Reports separation quality (ROC AUC, score distributions, sensitivity
     / specificity at the current ``bc_step2_min_score`` and ``bc_q_gate``
     thresholds).
  3. Runs a fine-grained grid search over the dominant gating parameters
     and reports the data-driven optimum.
  4. Compares the current settings to the optimum and explains the gap.

This is the verification the previous ``optimize_thresholds.py`` run never
actually performed — its MSigDB download failed silently and it ended up
optimizing on N=2 (one positive, one negative).
"""

from __future__ import annotations

import json
import logging
import sys
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve

from src.pathway_discovery import PipelineConfig, compute_breast_cancer_relevance
from validation.pathway_sources.ground_truth import (
    get_negative_controls,
    get_positive_controls,
)

logging.basicConfig(
    level=logging.WARNING,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
)
logger = logging.getLogger("investigate")
logger.setLevel(logging.INFO)

# Silence the verbose Step-1 logger so the report is readable.
logging.getLogger("src.pathway_discovery").setLevel(logging.WARNING)


# ─────────────────────────────────────────────────────────────────────
# Control pathways
# ─────────────────────────────────────────────────────────────────────
# The canonical 20-pathway control panel now lives in
# validation/pathway_sources/ground_truth.py so other validation tools
# (optimize_thresholds, backtest_scoring) share the same definitions.
POSITIVE_CONTROLS: dict[str, list[str]] = get_positive_controls()
NEGATIVE_CONTROLS: dict[str, list[str]] = get_negative_controls()


# ─────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────

def build_control_dataframe() -> pd.DataFrame:
    """Build a single DataFrame of all controls with labels."""
    rows = []
    for name, genes in POSITIVE_CONTROLS.items():
        rows.append({"Pathway": name, "Genes": ",".join(genes), "Label": "positive"})
    for name, genes in NEGATIVE_CONTROLS.items():
        rows.append({"Pathway": name, "Genes": ",".join(genes), "Label": "negative"})
    return pd.DataFrame(rows)


def load_probe_gene_map() -> pd.DataFrame:
    """Load the same probe-gene map used by the validation backtests."""
    path = Path("data/tcga_brca/probe_gene_map.csv")
    if not path.exists():
        raise FileNotFoundError(
            "Missing probe-gene map at data/tcga_brca/probe_gene_map.csv. "
            "Run the TCGA-BRCA acquisition step first."
        )
    return pd.read_csv(path)


def score_controls(
    pathway_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig,
) -> pd.DataFrame:
    """Run Step-1 BC relevance scoring on all control pathways."""
    pdf = pathway_df.copy()
    label_map = pdf.set_index("Pathway")["Label"].to_dict()
    scored = compute_breast_cancer_relevance(
        pathway_df=pdf[["Pathway", "Genes"]].copy(),
        probe_gene_map=probe_gene_map,
        config=config,
    )
    scored["Label"] = scored["Pathway"].map(label_map)
    return scored


def _summary_block(scored: pd.DataFrame, threshold: float, q_gate: float) -> dict:
    pos = scored.loc[scored["Label"] == "positive"]
    neg = scored.loc[scored["Label"] == "negative"]
    pos_score = pos["bc_relevance_score"].to_numpy(dtype=float)
    neg_score = neg["bc_relevance_score"].to_numpy(dtype=float)

    pass_pos_threshold = (pos_score > threshold).sum()
    pass_neg_threshold = (neg_score > threshold).sum()

    pass_pos_full = pos["bc_relevance_pass"].astype(bool).sum()
    pass_neg_full = neg["bc_relevance_pass"].astype(bool).sum()

    y_true = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    y_score = np.r_[pos_score, neg_score]

    auc_score = float(roc_auc_score(y_true, y_score)) if len(pos) and len(neg) else float("nan")

    sens_thr = pass_pos_threshold / max(len(pos), 1)
    spec_thr = 1.0 - pass_neg_threshold / max(len(neg), 1)
    sens_full = pass_pos_full / max(len(pos), 1)
    spec_full = 1.0 - pass_neg_full / max(len(neg), 1)

    return {
        "n_positive": int(len(pos)),
        "n_negative": int(len(neg)),
        "pos_score_mean": float(pos_score.mean()) if len(pos) else float("nan"),
        "pos_score_median": float(np.median(pos_score)) if len(pos) else float("nan"),
        "neg_score_mean": float(neg_score.mean()) if len(neg) else float("nan"),
        "neg_score_median": float(np.median(neg_score)) if len(neg) else float("nan"),
        "score_separation": (
            float(np.median(pos_score) - np.median(neg_score))
            if len(pos) and len(neg)
            else float("nan")
        ),
        "roc_auc": auc_score,
        "threshold_used": float(threshold),
        "q_gate_used": float(q_gate),
        "step2_threshold_sensitivity": float(sens_thr),
        "step2_threshold_specificity": float(spec_thr),
        "full_gate_sensitivity": float(sens_full),
        "full_gate_specificity": float(spec_full),
    }


def best_threshold_from_scores(scored: pd.DataFrame) -> tuple[float, float, float]:
    """Pick the threshold (>=) maximizing Youden's J on bc_relevance_score."""
    pos_score = scored.loc[scored["Label"] == "positive", "bc_relevance_score"].to_numpy(dtype=float)
    neg_score = scored.loc[scored["Label"] == "negative", "bc_relevance_score"].to_numpy(dtype=float)
    if len(pos_score) == 0 or len(neg_score) == 0:
        return float("nan"), float("nan"), float("nan")

    y_true = np.r_[np.ones(len(pos_score)), np.zeros(len(neg_score))]
    y_score = np.r_[pos_score, neg_score]
    fpr, tpr, thresholds = roc_curve(y_true, y_score)
    j = tpr - fpr
    idx = int(np.argmax(j))
    return float(thresholds[idx]), float(tpr[idx]), float(1.0 - fpr[idx])


def grid_search(
    pathway_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    base_config: PipelineConfig,
) -> pd.DataFrame:
    """Sweep the most impactful gating parameters and report metrics.

    To keep the search inexpensive we only vary the parameters that
    actually affect *which* pathways pass — weights only rescale the
    score and don't change the AUC under the score itself.
    """
    q_gate_grid = [1e-4, 1e-3, 5e-3, 1e-2, 2e-2, 5e-2]
    k_gate_grid = [2, 3, 4, 5, 7, 10, 15]
    step2_threshold_grid = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]

    rows = []
    n_total = len(q_gate_grid) * len(k_gate_grid)
    for i, (q_gate, k_gate) in enumerate(product(q_gate_grid, k_gate_grid), start=1):
        cfg = PipelineConfig(
            bc_step2_min_score=base_config.bc_step2_min_score,
            bc_q_gate=q_gate,
            bc_k_gate=k_gate,
            bc_w_q=base_config.bc_w_q,
            bc_w_k=base_config.bc_w_k,
            bc_w_sigcount=base_config.bc_w_sigcount,
            bc_w_evidence=base_config.bc_w_evidence,
            bc_w_subtype=base_config.bc_w_subtype,
        )
        logger.info("[%d/%d] q_gate=%.0e  k_gate=%d", i, n_total, q_gate, k_gate)
        scored = score_controls(pathway_df, probe_gene_map, cfg)

        pos = scored.loc[scored["Label"] == "positive"]
        neg = scored.loc[scored["Label"] == "negative"]
        pos_score = pos["bc_relevance_score"].to_numpy(dtype=float)
        neg_score = neg["bc_relevance_score"].to_numpy(dtype=float)

        y_true = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
        y_score = np.r_[pos_score, neg_score]
        auc_score = float(roc_auc_score(y_true, y_score))

        # full-gate (q AND k AND evidence) sensitivity/specificity
        sens_full = float(pos["bc_relevance_pass"].astype(bool).sum() / max(len(pos), 1))
        spec_full = float(1.0 - neg["bc_relevance_pass"].astype(bool).sum() / max(len(neg), 1))

        for thr in step2_threshold_grid:
            sens = float((pos_score > thr).sum() / max(len(pos), 1))
            spec = float(1.0 - (neg_score > thr).sum() / max(len(neg), 1))
            f1 = 0.0
            if sens + spec > 0:
                tp = (pos_score > thr).sum()
                fp = (neg_score > thr).sum()
                fn = len(pos) - tp
                precision = tp / max(tp + fp, 1)
                recall = tp / max(tp + fn, 1)
                f1 = float(2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
            rows.append({
                "bc_q_gate": q_gate,
                "bc_k_gate": k_gate,
                "bc_step2_min_score": thr,
                "auc": auc_score,
                "step2_sensitivity": sens,
                "step2_specificity": spec,
                "step2_f1": f1,
                "full_gate_sensitivity": sens_full,
                "full_gate_specificity": spec_full,
                "pos_score_median": float(np.median(pos_score)),
                "neg_score_median": float(np.median(neg_score)),
                "score_separation": float(np.median(pos_score) - np.median(neg_score)),
            })

    return pd.DataFrame(rows)


# ─────────────────────────────────────────────────────────────────────
# Reporting
# ─────────────────────────────────────────────────────────────────────

def _fmt(v) -> str:
    if isinstance(v, float):
        if abs(v) >= 100 or v == 0:
            return f"{v:.3f}"
        return f"{v:.4f}"
    return str(v)


def main() -> None:
    out_dir = Path("validation/optimization_results")
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 78)
    print("bc_relevance_score THRESHOLD INVESTIGATION")
    print("=" * 78)

    pathway_df = build_control_dataframe()
    n_pos = (pathway_df["Label"] == "positive").sum()
    n_neg = (pathway_df["Label"] == "negative").sum()
    print(f"\nControl set: {n_pos} positives, {n_neg} negatives "
          f"({len(pathway_df)} total pathways)\n")

    print("Loading probe-gene map ...")
    probe_gene_map = load_probe_gene_map()
    print(f"  Background gene universe: {probe_gene_map['Gene'].nunique()} unique genes\n")

    # Current configuration straight from the pipeline defaults / .env.
    current_config = PipelineConfig.from_env()
    print("Current pipeline parameters (from .env / defaults):")
    print(f"  bc_step2_min_score = {current_config.bc_step2_min_score}")
    print(f"  bc_q_gate         = {current_config.bc_q_gate}")
    print(f"  bc_k_gate         = {current_config.bc_k_gate}")
    print(f"  bc_w_q            = {current_config.bc_w_q}")
    print(f"  bc_w_k            = {current_config.bc_w_k}")
    print(f"  bc_w_sigcount     = {current_config.bc_w_sigcount}")
    print(f"  bc_w_evidence     = {current_config.bc_w_evidence}")
    print(f"  bc_w_subtype      = {current_config.bc_w_subtype}\n")

    print("─" * 78)
    print("PART 1 — score every control with the current parameters")
    print("─" * 78)
    scored_current = score_controls(pathway_df, probe_gene_map, current_config)
    summary_current = _summary_block(
        scored_current,
        current_config.bc_step2_min_score,
        current_config.bc_q_gate,
    )

    cols_show = [
        "Pathway", "Label", "bc_relevance_score", "bc_relevance_pass",
        "bc_relevance_best_qval", "bc_relevance_best_k",
        "Num_Significant_BC_Overlaps",
    ]
    sorted_view = scored_current.sort_values(
        ["Label", "bc_relevance_score"], ascending=[True, False]
    )[cols_show]
    print("\nPer-pathway scores (current parameters):")
    with pd.option_context("display.max_rows", None, "display.width", 140):
        print(sorted_view.to_string(index=False))

    scored_csv = out_dir / "investigation_scores_current.csv"
    sorted_view.to_csv(scored_csv, index=False)
    print(f"\nFull table saved → {scored_csv}")

    print("\nSummary at current parameters:")
    for k, v in summary_current.items():
        print(f"  {k:<35s} = {_fmt(v)}")

    print("─" * 78)
    print("PART 2 — data-driven optimum threshold from ROC")
    print("─" * 78)
    best_thr, best_tpr, best_tnr = best_threshold_from_scores(scored_current)
    print(f"\nROC-optimal bc_step2_min_score (Youden's J)  = {best_thr:.3f}")
    print(f"  → sensitivity at that threshold              = {best_tpr:.3f}")
    print(f"  → specificity at that threshold              = {best_tnr:.3f}")

    print("─" * 78)
    print("PART 3 — grid search over (bc_q_gate, bc_k_gate, bc_step2_min_score)")
    print("─" * 78)
    grid_df = grid_search(pathway_df, probe_gene_map, current_config)
    grid_csv = out_dir / "investigation_grid_results.csv"
    grid_df.to_csv(grid_csv, index=False)
    print(f"\nGrid results saved → {grid_csv}")
    print(f"Total combinations evaluated: {len(grid_df)}")

    # Best by step-2 F1 and by AUC
    grid_sorted = grid_df.sort_values(
        ["step2_f1", "score_separation"], ascending=[False, False]
    )
    top10 = grid_sorted.head(10).copy()
    top10_view = top10[[
        "bc_q_gate", "bc_k_gate", "bc_step2_min_score",
        "step2_sensitivity", "step2_specificity", "step2_f1",
        "full_gate_sensitivity", "full_gate_specificity", "auc",
        "score_separation",
    ]]
    print("\nTop 10 combinations by step-2 F1 (then score separation):")
    with pd.option_context("display.width", 160):
        print(top10_view.to_string(index=False))

    best = grid_sorted.iloc[0]
    print("\nBest grid combination:")
    print(f"  bc_q_gate           = {best['bc_q_gate']}")
    print(f"  bc_k_gate           = {int(best['bc_k_gate'])}")
    print(f"  bc_step2_min_score  = {best['bc_step2_min_score']}")
    print(f"  step2 sensitivity   = {best['step2_sensitivity']:.3f}")
    print(f"  step2 specificity   = {best['step2_specificity']:.3f}")
    print(f"  step2 F1            = {best['step2_f1']:.3f}")
    print(f"  full-gate sens/spec = {best['full_gate_sensitivity']:.3f} / "
          f"{best['full_gate_specificity']:.3f}")
    print(f"  AUC                 = {best['auc']:.3f}")
    print(f"  score separation    = {best['score_separation']:.3f}")

    # Compare with current-parameter row
    current_row = grid_df[
        (np.isclose(grid_df["bc_q_gate"], current_config.bc_q_gate))
        & (grid_df["bc_k_gate"] == current_config.bc_k_gate)
        & (np.isclose(grid_df["bc_step2_min_score"], current_config.bc_step2_min_score))
    ]
    if not current_row.empty:
        cr = current_row.iloc[0]
        print("\nCurrent-parameter row from the grid:")
        print(f"  bc_q_gate           = {cr['bc_q_gate']}")
        print(f"  bc_k_gate           = {int(cr['bc_k_gate'])}")
        print(f"  bc_step2_min_score  = {cr['bc_step2_min_score']}")
        print(f"  step2 sensitivity   = {cr['step2_sensitivity']:.3f}")
        print(f"  step2 specificity   = {cr['step2_specificity']:.3f}")
        print(f"  step2 F1            = {cr['step2_f1']:.3f}")
        print(f"  full-gate sens/spec = {cr['full_gate_sensitivity']:.3f} / "
              f"{cr['full_gate_specificity']:.3f}")
        print(f"  AUC                 = {cr['auc']:.3f}")
        print(f"  score separation    = {cr['score_separation']:.3f}")

        delta_f1 = float(best["step2_f1"] - cr["step2_f1"])
        delta_sep = float(best["score_separation"] - cr["score_separation"])
        print(f"\nΔ vs best:  F1 +{delta_f1:.3f}   separation +{delta_sep:.3f}")

    # Save a compact JSON summary
    out_json = {
        "n_positive": int(n_pos),
        "n_negative": int(n_neg),
        "current_parameters": {
            "bc_step2_min_score": current_config.bc_step2_min_score,
            "bc_q_gate": current_config.bc_q_gate,
            "bc_k_gate": current_config.bc_k_gate,
            "bc_w_q": current_config.bc_w_q,
            "bc_w_k": current_config.bc_w_k,
            "bc_w_sigcount": current_config.bc_w_sigcount,
            "bc_w_evidence": current_config.bc_w_evidence,
            "bc_w_subtype": current_config.bc_w_subtype,
        },
        "current_metrics": summary_current,
        "roc_optimal_threshold": {
            "bc_step2_min_score": best_thr,
            "sensitivity": best_tpr,
            "specificity": best_tnr,
        },
        "grid_best": {
            "bc_q_gate": float(best["bc_q_gate"]),
            "bc_k_gate": int(best["bc_k_gate"]),
            "bc_step2_min_score": float(best["bc_step2_min_score"]),
            "step2_sensitivity": float(best["step2_sensitivity"]),
            "step2_specificity": float(best["step2_specificity"]),
            "step2_f1": float(best["step2_f1"]),
            "full_gate_sensitivity": float(best["full_gate_sensitivity"]),
            "full_gate_specificity": float(best["full_gate_specificity"]),
            "auc": float(best["auc"]),
            "score_separation": float(best["score_separation"]),
        },
    }
    summary_path = out_dir / "investigation_summary.json"
    with open(summary_path, "w") as f:
        json.dump(out_json, f, indent=2)
    print(f"\nSummary JSON saved → {summary_path}")


if __name__ == "__main__":
    main()
