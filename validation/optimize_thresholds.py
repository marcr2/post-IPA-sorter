"""Parameter optimization for pathway discovery scoring thresholds.

Uses positive/negative control pathways to find optimal parameter values
that maximize F1 score and positive pass rate while maintaining specificity.
"""

from __future__ import annotations

import json
import logging
import sys
from dataclasses import dataclass
from datetime import datetime
from itertools import product
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent))

import numpy as np
import pandas as pd

from src.pathway_discovery import PipelineConfig
from validation.backtest_scoring import (
    compute_backtest_metrics,
    load_probe_gene_map,
    run_step1_validation,
)
from validation.pathway_sources.ground_truth import get_all_ground_truth_pathways
from validation.pathway_sources.msigdb_downloader import download_msigdb_pathways

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)


@dataclass
class ParamGrid:
    """Parameter grid for optimization."""
    bc_step2_min_score: list[float]
    bc_q_gate: list[float]
    bc_k_gate: list[int]
    bc_w_q: list[float]
    bc_w_k: list[float]
    bc_w_sigcount: list[float]
    bc_w_evidence: list[float]
    bc_w_subtype: list[float]


@dataclass
class OptimizationResult:
    """Result from one parameter combination."""
    params: dict
    metrics: dict
    positive_pass_rate: float
    f1_score: float
    sensitivity: float
    specificity: float
    score_separation: float


def create_default_grid() -> ParamGrid:
    """Create default parameter grid for optimization.

    Focuses on the most impactful parameters based on backtest report.
    """
    return ParamGrid(
        bc_step2_min_score=[2.0, 3.0, 4.0, 5.0, 6.0],
        bc_q_gate=[1e-3, 5e-3, 1e-2],
        bc_k_gate=[3, 5, 7, 10],
        bc_w_q=[0.5, 1.0, 1.5],
        bc_w_k=[0.5, 1.0, 1.5],
        bc_w_sigcount=[0.5],
        bc_w_evidence=[0.5, 1.0],
        bc_w_subtype=[0.3, 0.5],
    )


def create_focused_grid() -> ParamGrid:
    """Create focused grid with fewer combinations for faster testing.

    Based on backtest recommendations.
    """
    return ParamGrid(
        bc_step2_min_score=[2.5, 3.0, 3.5, 4.0],
        bc_q_gate=[5e-3, 1e-2],
        bc_k_gate=[3, 5],
        bc_w_q=[1.0, 1.5],
        bc_w_k=[1.0],
        bc_w_sigcount=[0.5],
        bc_w_evidence=[0.5, 1.0],
        bc_w_subtype=[0.3],
    )


def evaluate_params(
    params: dict,
    pathways: dict[str, list[str]],
    labels: dict[str, str],
    probe_gene_map: pd.DataFrame,
) -> OptimizationResult:
    """Evaluate one parameter combination.

    Parameters
    ----------
    params : dict
        Parameter values to test
    pathways : dict[str, list[str]]
        Test pathways
    labels : dict[str, str]
        Pathway labels (positive/negative)
    probe_gene_map : pd.DataFrame
        Probe-gene mapping

    Returns
    -------
    OptimizationResult
        Evaluation results
    """
    # Create config with these parameters
    config = PipelineConfig(
        bc_step2_min_score=params['bc_step2_min_score'],
        bc_q_gate=params['bc_q_gate'],
        bc_k_gate=params['bc_k_gate'],
        bc_w_q=params['bc_w_q'],
        bc_w_k=params['bc_w_k'],
        bc_w_sigcount=params['bc_w_sigcount'],
        bc_w_evidence=params['bc_w_evidence'],
        bc_w_subtype=params['bc_w_subtype'],
    )

    # Run Step 1 validation
    results_df = run_step1_validation(
        pathways=pathways,
        labels=labels,
        probe_gene_map=probe_gene_map,
        config=config,
    )

    # Compute metrics
    metrics = compute_backtest_metrics(results_df)

    return OptimizationResult(
        params=params,
        metrics=metrics,
        positive_pass_rate=metrics['positive_pass_rate'],
        f1_score=metrics['f1_score'],
        sensitivity=metrics['sensitivity'],
        specificity=metrics['specificity'],
        score_separation=metrics['score_separation'],
    )


def optimize_parameters(
    pathways: dict[str, list[str]],
    labels: dict[str, str],
    probe_gene_map: pd.DataFrame,
    param_grid: ParamGrid | None = None,
    min_positive_pass_rate: float = 0.75,
    min_specificity: float = 0.80,
) -> tuple[OptimizationResult, list[OptimizationResult]]:
    """Find optimal parameters using grid search.

    Parameters
    ----------
    pathways : dict[str, list[str]]
        Test pathways
    labels : dict[str, str]
        Pathway labels
    probe_gene_map : pd.DataFrame
        Probe-gene mapping
    param_grid : ParamGrid, optional
        Parameter grid to search. If None, uses focused grid.
    min_positive_pass_rate : float, default=0.75
        Minimum positive pass rate to consider valid
    min_specificity : float, default=0.80
        Minimum specificity to maintain

    Returns
    -------
    best_result : OptimizationResult
        Best parameter combination
    all_results : list[OptimizationResult]
        All results sorted by composite score
    """
    if param_grid is None:
        param_grid = create_focused_grid()

    # Generate all parameter combinations
    param_names = [
        'bc_step2_min_score', 'bc_q_gate', 'bc_k_gate',
        'bc_w_q', 'bc_w_k', 'bc_w_sigcount', 'bc_w_evidence', 'bc_w_subtype'
    ]

    param_values = [
        param_grid.bc_step2_min_score,
        param_grid.bc_q_gate,
        param_grid.bc_k_gate,
        param_grid.bc_w_q,
        param_grid.bc_w_k,
        param_grid.bc_w_sigcount,
        param_grid.bc_w_evidence,
        param_grid.bc_w_subtype,
    ]

    combinations = list(product(*param_values))
    total_combinations = len(combinations)

    logger.info("=" * 80)
    logger.info("PARAMETER OPTIMIZATION")
    logger.info("=" * 80)
    logger.info("Testing %d parameter combinations", total_combinations)
    logger.info("Constraints:")
    logger.info("  - Minimum positive pass rate: %.1f%%", min_positive_pass_rate * 100)
    logger.info("  - Minimum specificity: %.1f%%", min_specificity * 100)
    logger.info("")

    results = []
    for i, combo in enumerate(combinations, 1):
        params = dict(zip(param_names, combo))

        logger.info("[%d/%d] Testing: bc_step2=%.1f, q_gate=%.0e, k_gate=%d, "
                   "w_q=%.1f, w_k=%.1f, w_ev=%.1f, w_sub=%.1f",
                   i, total_combinations,
                   params['bc_step2_min_score'],
                   params['bc_q_gate'],
                   params['bc_k_gate'],
                   params['bc_w_q'],
                   params['bc_w_k'],
                   params['bc_w_evidence'],
                   params['bc_w_subtype'])

        try:
            result = evaluate_params(params, pathways, labels, probe_gene_map)
            results.append(result)

            logger.info("  → pos_pass=%.1f%%, F1=%.3f, sens=%.1f%%, spec=%.1f%%, sep=%.2f",
                       result.positive_pass_rate * 100,
                       result.f1_score,
                       result.sensitivity * 100,
                       result.specificity * 100,
                       result.score_separation)
        except Exception as e:
            logger.warning("  → Failed: %s", e)
            continue

    if not results:
        raise RuntimeError("All parameter combinations failed!")

    # Filter results by constraints
    valid_results = [
        r for r in results
        if r.positive_pass_rate >= min_positive_pass_rate
        and r.specificity >= min_specificity
    ]

    if not valid_results:
        logger.warning("No results met constraints! Relaxing constraints...")
        # Relax constraints
        valid_results = [
            r for r in results
            if r.positive_pass_rate >= min_positive_pass_rate * 0.8
            and r.specificity >= min_specificity * 0.8
        ]

    if not valid_results:
        logger.warning("Still no valid results! Using all results...")
        valid_results = results

    # Compute composite score: weighted combination of metrics
    def composite_score(result: OptimizationResult) -> float:
        """Composite score balancing multiple objectives.

        F1 is the primary objective. score_separation is an uncapped
        secondary/tiebreaker term so configurations that drive a wider
        gap between positives and negatives win when many cells tie at
        F1 = 1.0 (which is what happened on the N=2 grid).
        """
        return (
            0.40 * result.f1_score +
            0.25 * result.positive_pass_rate +
            0.15 * result.sensitivity +
            0.20 * result.score_separation
        )

    # Sort by composite score; break further ties on score_separation directly
    # so the picked configuration always has the widest pos/neg gap.
    valid_results.sort(
        key=lambda r: (composite_score(r), r.score_separation),
        reverse=True,
    )
    best_result = valid_results[0]

    logger.info("")
    logger.info("=" * 80)
    logger.info("OPTIMIZATION COMPLETE")
    logger.info("=" * 80)
    logger.info("Best parameters found:")
    for param, value in best_result.params.items():
        if isinstance(value, float):
            logger.info("  %s: %.4g", param, value)
        else:
            logger.info("  %s: %s", param, value)

    logger.info("")
    logger.info("Performance:")
    logger.info("  Positive pass rate: %.1f%%", best_result.positive_pass_rate * 100)
    logger.info("  F1 Score: %.3f", best_result.f1_score)
    logger.info("  Sensitivity: %.1f%%", best_result.sensitivity * 100)
    logger.info("  Specificity: %.1f%%", best_result.specificity * 100)
    logger.info("  Score separation: %.2f", best_result.score_separation)
    logger.info("  Composite score: %.3f", composite_score(best_result))

    return best_result, valid_results


def save_optimization_results(
    best_result: OptimizationResult,
    all_results: list[OptimizationResult],
    output_dir: Path,
) -> None:
    """Save optimization results to disk.

    Parameters
    ----------
    best_result : OptimizationResult
        Best parameter combination
    all_results : list[OptimizationResult]
        All results
    output_dir : Path
        Output directory
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Save best parameters as JSON
    best_params_path = output_dir / "optimized_parameters.json"
    with open(best_params_path, 'w') as f:
        json.dump(best_result.params, f, indent=2)
    logger.info("Saved best parameters to %s", best_params_path)

    # Save best metrics
    best_metrics_path = output_dir / "optimized_metrics.json"
    with open(best_metrics_path, 'w') as f:
        json.dump(best_result.metrics, f, indent=2)
    logger.info("Saved best metrics to %s", best_metrics_path)

    # Save all results as CSV
    results_data = []
    for result in all_results:
        row = {**result.params}
        row['positive_pass_rate'] = result.positive_pass_rate
        row['f1_score'] = result.f1_score
        row['sensitivity'] = result.sensitivity
        row['specificity'] = result.specificity
        row['score_separation'] = result.score_separation
        results_data.append(row)

    results_df = pd.DataFrame(results_data)
    results_csv_path = output_dir / "optimization_results.csv"
    results_df.to_csv(results_csv_path, index=False)
    logger.info("Saved all results to %s", results_csv_path)

    # Generate report
    report_path = output_dir / "optimization_report.md"
    with open(report_path, 'w') as f:
        f.write("# Parameter Optimization Report\n\n")

        f.write("## Best Parameters\n\n")
        f.write("```python\n")
        for param, value in best_result.params.items():
            if isinstance(value, float):
                f.write(f"{param} = {value:.4g}\n")
            else:
                f.write(f"{param} = {value}\n")
        f.write("```\n\n")

        f.write("## Performance Metrics\n\n")
        f.write(f"- **Positive pass rate:** {best_result.positive_pass_rate:.1%}\n")
        f.write(f"- **F1 Score:** {best_result.f1_score:.3f}\n")
        f.write(f"- **Sensitivity:** {best_result.sensitivity:.1%}\n")
        f.write(f"- **Specificity:** {best_result.specificity:.1%}\n")
        f.write(f"- **Score separation:** {best_result.score_separation:.2f}\n\n")

        f.write("## Top 10 Parameter Combinations\n\n")
        f.write("| Rank | bc_step2_min | bc_q_gate | bc_k_gate | F1 | Pos Pass Rate | Sensitivity | Specificity |\n")
        f.write("|------|--------------|-----------|-----------|----|--------------:|------------:|------------:|\n")

        for i, result in enumerate(all_results[:10], 1):
            f.write(f"| {i} | {result.params['bc_step2_min_score']:.1f} | "
                   f"{result.params['bc_q_gate']:.0e} | "
                   f"{result.params['bc_k_gate']} | "
                   f"{result.f1_score:.3f} | "
                   f"{result.positive_pass_rate:.1%} | "
                   f"{result.sensitivity:.1%} | "
                   f"{result.specificity:.1%} |\n")

        f.write("\n## All Results\n\n")
        f.write(f"Total parameter combinations tested: {len(all_results)}\n\n")
        f.write(f"See `optimization_results.csv` for complete data.\n")

    logger.info("Saved optimization report to %s", report_path)


def main():
    """Main optimization workflow."""
    # Load test data
    logger.info("Loading probe-gene mapping...")
    try:
        probe_gene_map = load_probe_gene_map()
    except Exception as e:
        logger.error("Failed to load probe-gene map: %s", e)
        logger.error("Please run: python src/data_acquisition/tcga_brca.py")
        return

    logger.info("Loading control pathways...")
    gt_pathways, gt_labels = get_all_ground_truth_pathways()

    # Add MSigDB controls
    all_pathways = gt_pathways.copy()
    all_labels = gt_labels.copy()

    try:
        msigdb_pathways, msigdb_labels = download_msigdb_pathways(
            libraries=["MSigDB_Hallmark_2020"],
        )
        all_pathways.update(msigdb_pathways)

        # Map MSigDB labels
        for name, label in msigdb_labels.items():
            all_labels[name] = "positive" if label == "bc_relevant" else "negative"
    except Exception as e:
        logger.warning("Failed to download MSigDB: %s", e)

    n_pos = sum(1 for l in all_labels.values() if l == "positive")
    n_neg = sum(1 for l in all_labels.values() if l == "negative")
    logger.info("Total test pathways: %d", len(all_pathways))
    logger.info("  Positive: %d", n_pos)
    logger.info("  Negative: %d", n_neg)

    if n_pos < 5 or n_neg < 5:
        raise RuntimeError(
            f"Refusing to optimize on {n_pos} positives + {n_neg} negatives — "
            "the previous run produced meaningless results with N=2. "
            "Fix the upstream pathway loaders (ground_truth / MSigDB) before "
            "re-running the optimizer."
        )

    # Run optimization. Write to a timestamped subdirectory so the
    # previous (invalid) results stay visible for the remediation report.
    base_dir = Path("validation/optimization_results")
    base_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    output_dir = base_dir / f"run_{stamp}"

    # Use focused grid for faster results
    param_grid = create_focused_grid()

    best_result, all_results = optimize_parameters(
        pathways=all_pathways,
        labels=all_labels,
        probe_gene_map=probe_gene_map,
        param_grid=param_grid,
        min_positive_pass_rate=0.75,
        min_specificity=0.80,
    )

    # Save results to the timestamped run directory
    save_optimization_results(best_result, all_results, output_dir)

    # Also refresh a "latest" copy at the top level for tools (e.g.
    # apply_optimized_params.py) that look there by default.
    save_optimization_results(best_result, all_results, base_dir)

    logger.info("")
    logger.info("=" * 80)
    logger.info("NEXT STEPS")
    logger.info("=" * 80)
    logger.info("1. Review the optimization report:")
    logger.info("   %s/optimization_report.md", output_dir)
    logger.info("")
    logger.info("2. Apply the optimized parameters:")
    logger.info("   python validation/apply_optimized_params.py")
    logger.info("   (reads validation/optimization_results/optimized_parameters.json)")
    logger.info("")
    logger.info("3. Re-run your analysis with optimized thresholds")


if __name__ == "__main__":
    main()
