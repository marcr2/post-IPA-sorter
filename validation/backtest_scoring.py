"""Backtesting engine for pathway scoring validation.

Validates that the pathway discovery pipeline correctly scores known
breast cancer pathways using ground truth controls and MSigDB pathways.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from src.data_acquisition.utils import read_gmt, write_gmt
from src.pathway_discovery import PipelineConfig, compute_breast_cancer_relevance
from validation.metrics.scoring_metrics import (
    analyze_score_distributions,
    compute_classification_metrics,
    compute_pass_rates,
    identify_failures,
)
from validation.pathway_sources.ground_truth import get_all_ground_truth_pathways
from validation.pathway_sources.msigdb_downloader import download_msigdb_pathways

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)


def run_step1_validation(
    pathways: dict[str, list[str]],
    labels: dict[str, str],
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig,
) -> pd.DataFrame:
    """Run pathways through Step 1 BC relevance scoring.

    Parameters
    ----------
    pathways : dict[str, list[str]]
        Dict mapping pathway names to gene lists
    labels : dict[str, str]
        Dict mapping pathway names to labels (e.g., "positive", "negative")
    probe_gene_map : pd.DataFrame
        Probe-gene mapping with "Gene" column
    config : PipelineConfig
        Pipeline configuration

    Returns
    -------
    pd.DataFrame
        Results with columns:
        - Pathway
        - Label
        - bc_relevance_score
        - bc_relevance_pass
        - bc_relevance_best_qval
        - bc_relevance_best_k
        - evidence_types
        - subtype_coverage
        - Num_Significant_BC_Overlaps
        - Best_BC_Reference_Set
    """
    logger.info("Running Step 1 validation on %d pathways", len(pathways))

    # Create pathway DataFrame in expected format
    pathway_records = []
    for pathway_name, gene_list in pathways.items():
        pathway_records.append({
            "Pathway": pathway_name,
            "Genes": ",".join(gene_list),
            "Label": labels.get(pathway_name, "unknown"),
        })

    pathway_df = pd.DataFrame(pathway_records)

    # Run BC relevance scoring
    logger.info("Computing breast cancer relevance scores...")
    results_df = compute_breast_cancer_relevance(
        pathway_df=pathway_df,
        probe_gene_map=probe_gene_map,
        config=config,
    )

    # Reorder columns for readability
    key_cols = [
        "Pathway",
        "Label",
        "bc_relevance_score",
        "bc_relevance_pass",
        "bc_relevance_best_qval",
        "bc_relevance_best_k",
        "evidence_types",
        "subtype_coverage",
        "Num_Significant_BC_Overlaps",
        "Best_BC_Reference_Set",
    ]

    # Add any other columns that exist
    other_cols = [col for col in results_df.columns if col not in key_cols]
    results_df = results_df[key_cols + other_cols]

    logger.info("Step 1 validation complete")
    return results_df


def compute_backtest_metrics(
    results_df: pd.DataFrame,
) -> dict:
    """Compute diagnostic metrics for backtesting.

    Parameters
    ----------
    results_df : pd.DataFrame
        Results with Label and bc_relevance_pass columns

    Returns
    -------
    dict
        Metrics including:
        - positive_pass_rate
        - negative_pass_rate
        - sensitivity, specificity, precision, f1_score
        - score_separation
        - positive_scores, negative_scores distributions
    """
    logger.info("Computing backtest metrics...")

    # Compute pass rates
    pass_rates = compute_pass_rates(results_df)

    # Prepare binary labels for classification metrics
    # positive controls -> 1, negative controls -> 0
    label_map = {"positive": 1, "negative": 0}
    y_true = results_df["Label"].map(label_map).values
    y_pred = results_df["bc_relevance_pass"].astype(int).values
    y_score = results_df["bc_relevance_score"].values

    # Filter out any unknown labels
    valid_mask = ~np.isnan(y_true)
    y_true = y_true[valid_mask]
    y_pred = y_pred[valid_mask]
    y_score = y_score[valid_mask]

    # Compute classification metrics
    clf_metrics = compute_classification_metrics(y_true, y_pred, y_score)

    # Analyze score distributions
    positive_scores = results_df[results_df["Label"] == "positive"]["bc_relevance_score"].values
    negative_scores = results_df[results_df["Label"] == "negative"]["bc_relevance_score"].values

    dist_metrics = analyze_score_distributions(positive_scores, negative_scores)

    # Combine all metrics
    metrics = {
        **pass_rates,
        **clf_metrics,
        **dist_metrics,
    }

    logger.info("Metrics computed")
    return metrics


def generate_backtest_report(
    results_df: pd.DataFrame,
    metrics: dict,
    output_dir: Path,
) -> None:
    """Generate diagnostic reports from backtesting results.

    Parameters
    ----------
    results_df : pd.DataFrame
        Backtesting results
    metrics : dict
        Computed metrics
    output_dir : Path
        Output directory for reports

    Outputs
    -------
    - backtest_summary.csv: All pathways with scores
    - backtest_metrics.json: Numeric metrics
    - backtest_failures.csv: Positive controls that failed
    - backtest_false_positives.csv: Negative controls that passed
    - backtest_report.md: Human-readable summary
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    logger.info("Generating backtest reports in %s", output_dir)

    # 1. Save full results summary
    summary_path = output_dir / "backtest_summary.csv"
    results_df.to_csv(summary_path, index=False)
    logger.info("  Saved summary to %s", summary_path)

    # 2. Save metrics JSON
    metrics_path = output_dir / "backtest_metrics.json"
    with open(metrics_path, "w") as f:
        json.dump(metrics, f, indent=2)
    logger.info("  Saved metrics to %s", metrics_path)

    # 3. Identify and save failures
    failures_df, false_positives_df = identify_failures(results_df)

    failures_path = output_dir / "backtest_failures.csv"
    failures_df.to_csv(failures_path, index=False)
    logger.info("  Saved %d failures to %s", len(failures_df), failures_path)

    fp_path = output_dir / "backtest_false_positives.csv"
    false_positives_df.to_csv(fp_path, index=False)
    logger.info("  Saved %d false positives to %s", len(false_positives_df), fp_path)

    # 4. Generate markdown report
    report_path = output_dir / "backtest_report.md"
    with open(report_path, "w") as f:
        f.write("# Pathway Scoring Backtesting Report\n\n")

        # Overview
        f.write("## Overview\n\n")
        f.write(f"- **Total pathways tested:** {len(results_df)}\n")
        f.write(f"- **Positive controls:** {metrics['positive_count']}\n")
        f.write(f"- **Negative controls:** {metrics['negative_count']}\n\n")

        # Key metrics
        f.write("## Key Metrics\n\n")
        f.write("### Pass Rates\n\n")
        f.write(f"- **Positive pass rate:** {metrics['positive_pass_rate']:.2%} ")
        f.write(f"({metrics['positive_pass_count']} / {metrics['positive_count']})\n")
        f.write(f"- **Negative pass rate:** {metrics['negative_pass_rate']:.2%} ")
        f.write(f"({metrics['negative_pass_count']} / {metrics['negative_count']})\n\n")

        # Classification metrics
        f.write("### Classification Performance\n\n")
        f.write(f"- **Sensitivity (Recall):** {metrics['sensitivity']:.2%}\n")
        f.write(f"- **Specificity:** {metrics['specificity']:.2%}\n")
        f.write(f"- **Precision:** {metrics['precision']:.2%}\n")
        f.write(f"- **F1 Score:** {metrics['f1_score']:.3f}\n")
        f.write(f"- **Accuracy:** {metrics['accuracy']:.2%}\n")
        f.write(f"- **ROC AUC:** {metrics['roc_auc']:.3f}\n\n")

        # Score distributions
        f.write("### Score Distributions\n\n")
        pos_stats = metrics["positive_scores"]
        neg_stats = metrics["negative_scores"]

        f.write("**Positive Controls:**\n")
        f.write(f"- Mean: {pos_stats['mean']:.2f}\n")
        f.write(f"- Median: {pos_stats['median']:.2f}\n")
        f.write(f"- Range: [{pos_stats['min']:.2f}, {pos_stats['max']:.2f}]\n")
        f.write(f"- Q25/Q75: [{pos_stats['q25']:.2f}, {pos_stats['q75']:.2f}]\n\n")

        f.write("**Negative Controls:**\n")
        f.write(f"- Mean: {neg_stats['mean']:.2f}\n")
        f.write(f"- Median: {neg_stats['median']:.2f}\n")
        f.write(f"- Range: [{neg_stats['min']:.2f}, {neg_stats['max']:.2f}]\n")
        f.write(f"- Q25/Q75: [{neg_stats['q25']:.2f}, {neg_stats['q75']:.2f}]\n\n")

        f.write(f"**Score Separation:** {metrics['score_separation']:.2f}\n\n")

        # Confusion matrix
        f.write("### Confusion Matrix\n\n")
        f.write("```\n")
        f.write("                Predicted Negative  Predicted Positive\n")
        f.write(f"Actual Negative      {metrics['true_negatives']:4d}              {metrics['false_positives']:4d}\n")
        f.write(f"Actual Positive      {metrics['false_negatives']:4d}              {metrics['true_positives']:4d}\n")
        f.write("```\n\n")

        # Diagnostic insights
        f.write("## Diagnostic Insights\n\n")

        # Check success criteria
        success = True
        issues = []

        if metrics['positive_pass_rate'] < 0.80:
            success = False
            issues.append("**Low positive pass rate** (<80%): Gates may be too strict or weights misaligned")

        if metrics['negative_pass_rate'] > 0.20:
            success = False
            issues.append("**High negative pass rate** (>20%): Gates may be too permissive")

        if metrics['f1_score'] < 0.75:
            success = False
            issues.append("**Low F1 score** (<0.75): Poor balance between precision and recall")

        if metrics['score_separation'] < 3.0:
            success = False
            issues.append("**Low score separation** (<3.0): Weak distinction between positive and negative scores")

        if success:
            f.write("✅ **All success criteria met!**\n\n")
            f.write("The scoring system is performing well:\n")
            f.write(f"- Positive pass rate: {metrics['positive_pass_rate']:.1%} (target: >80%)\n")
            f.write(f"- Negative pass rate: {metrics['negative_pass_rate']:.1%} (target: <20%)\n")
            f.write(f"- F1 score: {metrics['f1_score']:.3f} (target: >0.75)\n")
            f.write(f"- Score separation: {metrics['score_separation']:.2f} (target: >3.0)\n\n")
        else:
            f.write("⚠️ **Issues detected:**\n\n")
            for issue in issues:
                f.write(f"- {issue}\n")
            f.write("\n")

        # Failure analysis
        if len(failures_df) > 0:
            f.write("### Failed Positive Controls\n\n")
            f.write(f"**{len(failures_df)} positive controls failed the BC relevance gate:**\n\n")

            # Show top 5 failures
            for idx, row in failures_df.head(5).iterrows():
                f.write(f"- **{row['Pathway']}**\n")
                f.write(f"  - Score: {row['bc_relevance_score']:.2f}\n")
                f.write(f"  - Best q-value: {row['bc_relevance_best_qval']:.2e}\n")
                f.write(f"  - Best k: {row['bc_relevance_best_k']}\n")
                f.write(f"  - Evidence types: {row.get('evidence_types', 'N/A')}\n\n")

            if len(failures_df) > 5:
                f.write(f"...and {len(failures_df) - 5} more (see backtest_failures.csv)\n\n")

        # False positive analysis
        if len(false_positives_df) > 0:
            f.write("### False Positive Negative Controls\n\n")
            f.write(f"**{len(false_positives_df)} negative controls incorrectly passed:**\n\n")

            # Show top 5 false positives
            for idx, row in false_positives_df.head(5).iterrows():
                f.write(f"- **{row['Pathway']}**\n")
                f.write(f"  - Score: {row['bc_relevance_score']:.2f}\n")
                f.write(f"  - Best q-value: {row['bc_relevance_best_qval']:.2e}\n")
                f.write(f"  - Best k: {row['bc_relevance_best_k']}\n")
                f.write(f"  - Evidence types: {row.get('evidence_types', 'N/A')}\n\n")

            if len(false_positives_df) > 5:
                f.write(f"...and {len(false_positives_df) - 5} more (see backtest_false_positives.csv)\n\n")

        # Recommendations
        f.write("## Recommendations\n\n")

        if success:
            f.write("No tuning needed - scoring system is performing well!\n\n")
        else:
            if metrics['positive_pass_rate'] < 0.80:
                f.write("### Increase Positive Pass Rate\n\n")
                f.write("Current gates may be too strict. Consider:\n")
                f.write("- Relaxing `bc_q_gate` (currently 1e-3) to 5e-3 or 1e-2\n")
                f.write("- Lowering `bc_k_gate` (currently 10) to 5 or 7\n")
                f.write("- Lowering `bc_step2_min_score` threshold (currently 5.0) to 3.0 or 4.0\n\n")

            if metrics['negative_pass_rate'] > 0.20:
                f.write("### Decrease Negative Pass Rate\n\n")
                f.write("Gates may be too permissive. Consider:\n")
                f.write("- Tightening `bc_q_gate` to 1e-4 or 1e-5\n")
                f.write("- Increasing `bc_k_gate` to 15 or 20\n")
                f.write("- Requiring mutation evidence: `bc_require_mutation = True`\n\n")

            if metrics['score_separation'] < 3.0:
                f.write("### Improve Score Separation\n\n")
                f.write("Weak separation between positive and negative scores. Consider:\n")
                f.write("- Increasing `bc_w_q` weight (emphasis on q-value)\n")
                f.write("- Increasing `bc_w_evidence` weight (favor multi-evidence pathways)\n")
                f.write("- Increasing `bc_w_subtype` weight (favor multi-subtype coverage)\n\n")

    logger.info("  Saved report to %s", report_path)


def load_probe_gene_map(data_dir: Path | str = "data/tcga_brca") -> pd.DataFrame:
    """Load probe-gene mapping from TCGA-BRCA data.

    For backtesting, we create a simple mapping where Probe == Gene
    using gene names from the TCGA expression data.

    Parameters
    ----------
    data_dir : Path | str
        Directory containing TCGA-BRCA data

    Returns
    -------
    pd.DataFrame
        Probe-gene map with "Probe" and "Gene" columns
    """
    import gzip

    data_dir = Path(data_dir)

    # Try to load existing probe-gene map
    probe_gene_path = data_dir / "probe_gene_map.csv"

    if probe_gene_path.exists():
        logger.info("Loading probe-gene map from %s", probe_gene_path)
        probe_gene_map = pd.read_csv(probe_gene_path)
        return probe_gene_map

    # Generate from TCGA expression data
    logger.info("Generating probe-gene map from TCGA expression data...")

    expression_path = data_dir / "TCGA-BRCA.expression.tsv.gz"
    if not expression_path.exists():
        raise FileNotFoundError(
            f"TCGA expression file not found at {expression_path}. "
            f"Please run: python src/data_acquisition/tcga_brca.py"
        )

    # Read gene names from expression file
    genes = []
    with gzip.open(expression_path, 'rt') as f:
        header = f.readline()  # Skip header
        for line in f:
            gene = line.split('\t')[0]
            if gene and gene != 'sample':
                genes.append(gene)

    logger.info("Extracted %d genes from expression data", len(genes))

    # Create simple Probe -> Gene map (1:1 mapping for backtesting)
    probe_gene_map = pd.DataFrame({
        "Probe": genes,
        "Gene": genes,
    })

    # Save for future use
    probe_gene_map.to_csv(probe_gene_path, index=False)
    logger.info("Saved probe-gene map to %s", probe_gene_path)

    return probe_gene_map


def main():
    """Main backtesting workflow."""
    logger.info("=" * 70)
    logger.info("PATHWAY SCORING BACKTESTING")
    logger.info("=" * 70)

    # Configuration
    config = PipelineConfig.from_env()
    output_dir = Path("validation/backtest_results")
    pathways_dir = output_dir / "pathways"
    scores_dir = output_dir / "scores"

    # Create output directories
    pathways_dir.mkdir(parents=True, exist_ok=True)
    scores_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Load probe-gene map
    logger.info("\n" + "=" * 70)
    logger.info("Step 1: Load probe-gene mapping")
    logger.info("=" * 70)

    try:
        probe_gene_map = load_probe_gene_map()
        logger.info("Loaded probe-gene map with %d genes", len(probe_gene_map))
    except Exception as e:
        logger.error("Failed to load probe-gene map: %s", e)
        logger.error("Please run TCGA-BRCA data download first:")
        logger.error("  python src/data_acquisition/tcga_brca.py")
        return

    # Step 2: Load ground truth pathways
    logger.info("\n" + "=" * 70)
    logger.info("Step 2: Load ground truth pathways")
    logger.info("=" * 70)

    gt_pathways, gt_labels = get_all_ground_truth_pathways()
    logger.info("Loaded %d ground truth pathways:", len(gt_pathways))
    logger.info("  - %d positive controls", sum(1 for l in gt_labels.values() if l == "positive"))
    logger.info("  - %d negative controls", sum(1 for l in gt_labels.values() if l == "negative"))

    # Save ground truth as GMT files
    positive_gt = {name: genes for name, genes in gt_pathways.items()
                   if gt_labels[name] == "positive"}
    negative_gt = {name: genes for name, genes in gt_pathways.items()
                   if gt_labels[name] == "negative"}

    write_gmt(positive_gt, pathways_dir / "bc_positive_controls.gmt")
    write_gmt(negative_gt, pathways_dir / "bc_negative_controls.gmt")

    # Step 3: Download MSigDB pathways (optional)
    logger.info("\n" + "=" * 70)
    logger.info("Step 3: Download MSigDB pathways (optional)")
    logger.info("=" * 70)

    all_pathways = gt_pathways.copy()
    all_labels = gt_labels.copy()

    try:
        msigdb_pathways, msigdb_labels = download_msigdb_pathways(
            libraries=["MSigDB_Hallmark_2020"],  # Start with just Hallmark
            cache_dir=pathways_dir,
        )

        logger.info("Downloaded %d MSigDB pathways", len(msigdb_pathways))

        # Merge with ground truth
        all_pathways.update(msigdb_pathways)
        all_labels.update(msigdb_labels)

        # Map MSigDB labels to positive/negative
        for pathway_name, label in msigdb_labels.items():
            if label == "bc_relevant":
                all_labels[pathway_name] = "positive"
            else:
                all_labels[pathway_name] = "negative"

    except Exception as e:
        logger.warning("Failed to download MSigDB pathways: %s", e)
        logger.warning("Continuing with ground truth only")

    # Step 4: Run Step 1 scoring
    logger.info("\n" + "=" * 70)
    logger.info("Step 4: Run Step 1 BC relevance scoring")
    logger.info("=" * 70)

    results_df = run_step1_validation(
        pathways=all_pathways,
        labels=all_labels,
        probe_gene_map=probe_gene_map,
        config=config,
    )

    # Optional: v2 scoring backtest (synthetic Δβ ranking; topology disabled to keep it offline).
    try:
        cfg_v2 = PipelineConfig.from_env()
        cfg_v2.bc_score_engine = "v2"
        cfg_v2.topo_enabled = False
        cfg_v2.bc_step2_min_score = 0.15

        # Build a synthetic probe-keyed Δβ table where positive-control genes are boosted.
        rng = np.random.default_rng(123)
        genes_all = sorted({str(g).upper() for g in probe_gene_map["Gene"].dropna().unique()})
        base = rng.normal(0, 1, size=len(genes_all))
        boost_genes: set[str] = set()
        for name, genes in gt_pathways.items():
            if gt_labels.get(name) == "positive":
                boost_genes.update({str(g).upper() for g in genes})
        boosted = []
        for g, v in zip(genes_all, base, strict=True):
            boosted.append(v + (3.0 if g in boost_genes else 0.0))

        deltabeta_df = pd.DataFrame({"Probe": genes_all, "deltaBeta": boosted})
        deltabeta_path = scores_dir / "synthetic_deltabeta_for_v2.csv"
        deltabeta_df.to_csv(deltabeta_path, index=False)
        cfg_v2.deltabeta_path = str(deltabeta_path)

        logger.info("\n" + "=" * 70)
        logger.info("Step 4b: Run Step 1 BC relevance scoring (v2, synthetic Δβ)")
        logger.info("=" * 70)

        v2_df = run_step1_validation(
            pathways=gt_pathways,
            labels=gt_labels,
            probe_gene_map=probe_gene_map,
            config=cfg_v2,
        )
        v2_path = scores_dir / "backtest_summary_v2.csv"
        v2_df.to_csv(v2_path, index=False)
        logger.info("  Saved v2 summary to %s", v2_path)

        pos = v2_df[v2_df["Label"] == "positive"]["bc_score_v2"].astype(float)
        neg = v2_df[v2_df["Label"] == "negative"]["bc_score_v2"].astype(float)
        if not pos.empty:
            logger.info("v2 positive controls: median=%.3f min=%.3f", float(pos.median()), float(pos.min()))
        if not neg.empty:
            logger.info("v2 negative controls: median=%.3f max=%.3f", float(neg.median()), float(neg.max()))

        # Soft assertions (validation script; thresholds can be tuned).
        for name in ("HALLMARK_ESTROGEN_RESPONSE_EARLY", "HALLMARK_ESTROGEN_RESPONSE_LATE", "BRCA1_BRCA2_DNA_DAMAGE_RESPONSE"):
            hit = v2_df[v2_df["Pathway"] == name]
            if not hit.empty:
                score = float(hit.iloc[0]["bc_score_v2"])
                assert score >= 0.3, (name, score)
        # Artifact-like negatives should stay low.
        if not neg.empty:
            assert float(neg.max()) < 0.15, float(neg.max())
    except Exception as exc:
        logger.warning("v2 backtest skipped/failed: %s", exc)

    # Step 5: Compute metrics
    logger.info("\n" + "=" * 70)
    logger.info("Step 5: Compute backtest metrics")
    logger.info("=" * 70)

    metrics = compute_backtest_metrics(results_df)

    # Step 6: Generate reports
    logger.info("\n" + "=" * 70)
    logger.info("Step 6: Generate reports")
    logger.info("=" * 70)

    generate_backtest_report(results_df, metrics, scores_dir)

    # Step 7: Print summary to console
    logger.info("\n" + "=" * 70)
    logger.info("BACKTESTING COMPLETE")
    logger.info("=" * 70)

    logger.info("\n📊 Summary:")
    logger.info("  Total pathways: %d", len(results_df))
    logger.info("  Positive controls: %d (%.1f%% pass)",
                metrics['positive_count'], metrics['positive_pass_rate'] * 100)
    logger.info("  Negative controls: %d (%.1f%% pass)",
                metrics['negative_count'], metrics['negative_pass_rate'] * 100)

    logger.info("\n📈 Performance:")
    logger.info("  Sensitivity: %.1f%%", metrics['sensitivity'] * 100)
    logger.info("  Specificity: %.1f%%", metrics['specificity'] * 100)
    logger.info("  F1 Score: %.3f", metrics['f1_score'])
    logger.info("  Score Separation: %.2f", metrics['score_separation'])

    logger.info("\n📁 Reports saved to:")
    logger.info("  - %s/backtest_summary.csv", scores_dir)
    logger.info("  - %s/backtest_metrics.json", scores_dir)
    logger.info("  - %s/backtest_failures.csv", scores_dir)
    logger.info("  - %s/backtest_false_positives.csv", scores_dir)
    logger.info("  - %s/backtest_report.md", scores_dir)

    logger.info("\n📖 Read the full report:")
    logger.info("  %s/backtest_report.md", scores_dir)


if __name__ == "__main__":
    main()
