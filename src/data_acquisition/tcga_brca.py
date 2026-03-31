"""TCGA-BRCA data acquisition and gene-set derivation.

Downloads TCGA-BRCA data from UCSC Xena (expression, methylation) and
cBioPortal (mutations), computes differential expression, recurrent mutations,
and differentially methylated genes, then builds gene sets for pathway discovery.
"""

from __future__ import annotations

import json
import logging
import warnings
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

from .utils import download_file, ensure_dir, load_manifest, save_manifest, write_gmt

logger = logging.getLogger(__name__)

# UCSC Xena GDC hub URLs
XENA_HUB = "https://gdc.xenahubs.net"
XENA_EXPRESSION_URL = f"{XENA_HUB}/download/TCGA-BRCA.htseq_counts.tsv.gz"
XENA_PHENOTYPE_URL = f"{XENA_HUB}/download/TCGA-BRCA.GDC_phenotype.tsv.gz"
XENA_METHYLATION_URL = f"{XENA_HUB}/download/TCGA-BRCA.methylation450.tsv.gz"

# cBioPortal API
CBIOPORTAL_API = "https://www.cbioportal.org/api"
CBIOPORTAL_STUDY = "brca_tcga_pan_can_atlas_2018"


# ═══════════════════════════════════════════════════════════════════════
# Expression data download and differential expression
# ═══════════════════════════════════════════════════════════════════════

def download_tcga_brca_expression(
    cache_dir: str | Path = "data/tcga_brca",
    force: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Download TCGA-BRCA RNA-seq counts and phenotype data from UCSC Xena.

    Uses the GDC harmonized data (hg38 aligned HTSeq counts).

    Parameters
    ----------
    cache_dir : str | Path, default="data/tcga_brca"
        Directory to cache downloaded files
    force : bool, default=False
        If True, re-download even if cached files exist

    Returns
    -------
    expression_df : pd.DataFrame
        Gene expression matrix (genes × samples), HTSeq counts
    metadata_df : pd.DataFrame
        Sample metadata with columns including sample_type
        (Primary Tumor vs Solid Tissue Normal)
    """
    cache_dir = ensure_dir(cache_dir)

    logger.info("Downloading TCGA-BRCA expression data from UCSC Xena GDC hub")

    # Download expression counts
    expr_path = cache_dir / "TCGA-BRCA.htseq_counts.tsv.gz"
    download_file(XENA_EXPRESSION_URL, expr_path, force=force)

    # Download phenotype metadata
    pheno_path = cache_dir / "TCGA-BRCA.GDC_phenotype.tsv.gz"
    download_file(XENA_PHENOTYPE_URL, pheno_path, force=force)

    logger.info("Loading expression matrix (may take a minute)...")
    expression_df = pd.read_csv(expr_path, sep='\t', index_col=0, compression='gzip')

    logger.info("Loading phenotype metadata...")
    metadata_df = pd.read_csv(pheno_path, sep='\t', compression='gzip')

    logger.info("Expression matrix: %d genes × %d samples", *expression_df.shape)
    logger.info("Metadata: %d samples", len(metadata_df))

    # Basic QC
    if 'sample_type.samples' in metadata_df.columns:
        sample_type_col = 'sample_type.samples'
    elif 'sample_type' in metadata_df.columns:
        sample_type_col = 'sample_type'
    else:
        logger.warning("Could not find sample_type column in metadata")
        sample_type_col = None

    if sample_type_col:
        type_counts = metadata_df[sample_type_col].value_counts()
        logger.info("Sample type distribution:")
        for sample_type, count in type_counts.items():
            logger.info("  %s: %d", sample_type, count)

    return expression_df, metadata_df


def compute_de_genes(
    expression_df: pd.DataFrame,
    metadata_df: pd.DataFrame,
    comparison: str = "tumor_vs_normal",
    subtype: str | None = None,
    logfc_threshold: float = 1.0,
    padj_threshold: float = 0.05,
    sample_type_col: str = "sample_type.samples",
    subtype_col: str = "paper_BRCA_Subtype_PAM50",
) -> dict[str, list[str]]:
    """Compute differentially expressed genes between tumor and normal samples.

    Uses Wilcoxon rank-sum test with Benjamini-Hochberg FDR correction.
    If pydeseq2 is available, it would be used instead (future enhancement).

    Parameters
    ----------
    expression_df : pd.DataFrame
        Gene expression matrix (genes × samples)
    metadata_df : pd.DataFrame
        Sample metadata
    comparison : str, default="tumor_vs_normal"
        Type of comparison: "tumor_vs_normal"
    subtype : str | None, default=None
        PAM50 subtype to filter for (e.g., "LumA", "LumB", "Basal", "Her2")
        If None, uses all tumor samples
    logfc_threshold : float, default=1.0
        Minimum |log2FC| for calling a gene DE
    padj_threshold : float, default=0.05
        Adjusted p-value threshold
    sample_type_col : str
        Column name for sample type in metadata_df
    subtype_col : str
        Column name for PAM50 subtype in metadata_df

    Returns
    -------
    dict[str, list[str]]
        Dict with keys "<PREFIX>_UP" and "<PREFIX>_DOWN" mapping to gene lists
    """
    # Align sample names between expression and metadata
    # Xena sometimes uses different sample ID formats
    sample_ids = set(expression_df.columns)
    metadata_df = metadata_df[metadata_df['submitter_id.samples'].isin(sample_ids)].copy()

    if len(metadata_df) == 0:
        logger.warning("No samples overlap between expression and metadata")
        return {}

    # Set index to sample ID for easy lookup
    metadata_df = metadata_df.set_index('submitter_id.samples')

    # Filter samples by type
    tumor_mask = metadata_df[sample_type_col] == "Primary Tumor"
    normal_mask = metadata_df[sample_type_col] == "Solid Tissue Normal"

    # Apply subtype filter if specified
    if subtype is not None:
        if subtype_col not in metadata_df.columns:
            logger.warning("Subtype column '%s' not found in metadata", subtype_col)
            return {}
        tumor_mask = tumor_mask & (metadata_df[subtype_col] == subtype)

    tumor_samples = metadata_df[tumor_mask].index.tolist()
    normal_samples = metadata_df[normal_mask].index.tolist()

    # Filter expression matrix to available samples
    tumor_samples = [s for s in tumor_samples if s in expression_df.columns]
    normal_samples = [s for s in normal_samples if s in expression_df.columns]

    n_tumor = len(tumor_samples)
    n_normal = len(normal_samples)

    logger.info("DE analysis: %d tumor vs %d normal samples", n_tumor, n_normal)

    if n_tumor < 10 or n_normal < 10:
        logger.warning("Insufficient samples for DE analysis (need ≥10 each)")
        return {}

    # Extract expression subsets
    tumor_expr = expression_df[tumor_samples]
    normal_expr = expression_df[normal_samples]

    # Filter low-count genes (keep genes with mean count ≥ 10 in either group)
    tumor_mean = tumor_expr.mean(axis=1)
    normal_mean = normal_expr.mean(axis=1)
    keep_genes = (tumor_mean >= 10) | (normal_mean >= 10)

    tumor_expr = tumor_expr[keep_genes]
    normal_expr = normal_expr[keep_genes]

    logger.info("Testing %d genes (after filtering low-count genes)", len(tumor_expr))

    # Wilcoxon rank-sum test for each gene
    pvals = []
    log2fcs = []
    gene_names = []

    for gene in tumor_expr.index:
        tumor_vals = tumor_expr.loc[gene].values + 1  # pseudocount
        normal_vals = normal_expr.loc[gene].values + 1

        # Compute log2 fold change
        log2fc = np.log2(tumor_vals.mean() / normal_vals.mean())

        # Wilcoxon rank-sum test
        try:
            _, pval = stats.mannwhitneyu(tumor_vals, normal_vals, alternative='two-sided')
        except Exception:
            pval = 1.0

        gene_names.append(gene)
        log2fcs.append(log2fc)
        pvals.append(pval)

    # FDR correction
    _, padj, _, _ = multipletests(pvals, method='fdr_bh')

    # Build results DataFrame
    de_results = pd.DataFrame({
        'gene': gene_names,
        'log2fc': log2fcs,
        'pval': pvals,
        'padj': padj,
    })

    # Filter by thresholds
    sig_up = de_results[
        (de_results['log2fc'] > logfc_threshold) &
        (de_results['padj'] < padj_threshold)
    ]['gene'].tolist()

    sig_down = de_results[
        (de_results['log2fc'] < -logfc_threshold) &
        (de_results['padj'] < padj_threshold)
    ]['gene'].tolist()

    # Build output dict
    if subtype is None:
        prefix = "TCGA_BRCA_DE"
    else:
        # Map subtype names to consistent format
        subtype_map = {
            "LumA": "LUMINAL_A",
            "LumB": "LUMINAL_B",
            "Basal": "BASAL",
            "Her2": "HER2",
        }
        subtype_key = subtype_map.get(subtype, subtype.upper())
        prefix = f"TCGA_BRCA_{subtype_key}"

    result = {
        f"{prefix}_UP": sig_up,
        f"{prefix}_DOWN": sig_down,
    }

    logger.info("  %s_UP: %d genes", prefix, len(sig_up))
    logger.info("  %s_DOWN: %d genes", prefix, len(sig_down))

    return result


# ═══════════════════════════════════════════════════════════════════════
# Mutation data download and recurrent mutation computation
# ═══════════════════════════════════════════════════════════════════════

def download_tcga_brca_mutations(
    cache_dir: str | Path = "data/tcga_brca",
    force: bool = False,
) -> pd.DataFrame:
    """Download TCGA-BRCA somatic mutations from cBioPortal REST API.

    Uses the Pan-Cancer Atlas 2018 study (most curated TCGA data).

    Parameters
    ----------
    cache_dir : str | Path, default="data/tcga_brca"
        Directory to cache downloaded files
    force : bool, default=False
        If True, re-download even if cached file exists

    Returns
    -------
    pd.DataFrame
        Mutation data with columns: hugo_gene_symbol, sample_id, mutation_type, etc.
    """
    cache_dir = ensure_dir(cache_dir)
    cache_file = cache_dir / "TCGA-BRCA.mutations.json"

    if cache_file.exists() and not force:
        logger.info("Loading cached mutations from %s", cache_file)
        with open(cache_file) as f:
            mutations_data = json.load(f)
    else:
        logger.info("Downloading TCGA-BRCA mutations from cBioPortal API")

        # Get sample list
        sample_list_url = f"{CBIOPORTAL_API}/sample-lists/{CBIOPORTAL_STUDY}_all"
        response = requests.get(sample_list_url, timeout=60)
        response.raise_for_status()
        sample_list_data = response.json()
        sample_ids = sample_list_data['sampleIds']

        logger.info("  Found %d samples in study", len(sample_ids))

        # Fetch mutations for all samples
        mutations_url = f"{CBIOPORTAL_API}/molecular-profiles/{CBIOPORTAL_STUDY}_mutations/mutations/fetch"

        payload = {
            "sampleIds": sample_ids,
            "projection": "DETAILED",
        }

        headers = {"Content-Type": "application/json"}
        response = requests.post(mutations_url, json=payload, headers=headers, timeout=120)
        response.raise_for_status()

        mutations_data = response.json()
        logger.info("  Downloaded %d mutation records", len(mutations_data))

        # Save to cache
        with open(cache_file, 'w') as f:
            json.dump(mutations_data, f)
        logger.info("  Saved mutations to cache: %s", cache_file)

    # Convert to DataFrame
    mutations_df = pd.DataFrame(mutations_data)

    logger.info("Mutations DataFrame: %d records", len(mutations_df))

    return mutations_df


def compute_recurrently_mutated_genes(
    mutations_df: pd.DataFrame,
    min_frequency: float = 0.02,
) -> list[str]:
    """Compute genes mutated in ≥ min_frequency fraction of samples.

    Parameters
    ----------
    mutations_df : pd.DataFrame
        Mutation data from cBioPortal (must have 'gene' or 'hugoGeneSymbol' column
        and 'sampleId' or 'sample_id' column)
    min_frequency : float, default=0.02
        Minimum fraction of samples with mutation (e.g., 0.02 = 2%)

    Returns
    -------
    list[str]
        List of recurrently mutated genes
    """
    # Find column names (cBioPortal API uses camelCase)
    gene_col = None
    sample_col = None

    for col in mutations_df.columns:
        if col.lower() in ['hugogenesymbol', 'gene', 'gene_symbol']:
            gene_col = col
        if col.lower() in ['sampleid', 'sample_id', 'sample']:
            sample_col = col

    if gene_col is None or sample_col is None:
        logger.error("Could not find gene or sample column in mutations DataFrame")
        logger.info("Available columns: %s", list(mutations_df.columns))
        return []

    logger.info("Using columns: gene='%s', sample='%s'", gene_col, sample_col)

    # Count samples per gene
    n_samples_total = mutations_df[sample_col].nunique()
    gene_sample_counts = mutations_df.groupby(gene_col)[sample_col].nunique()

    # Filter by frequency
    recurrent_genes = gene_sample_counts[gene_sample_counts / n_samples_total >= min_frequency]
    recurrent_genes = recurrent_genes.sort_values(ascending=False)

    logger.info("Recurrently mutated genes (≥%.1f%% samples): %d genes",
                min_frequency * 100, len(recurrent_genes))
    logger.info("  Top 10:")
    for gene, count in recurrent_genes.head(10).items():
        logger.info("    %s: %d / %d samples (%.1f%%)",
                   gene, count, n_samples_total, 100 * count / n_samples_total)

    return recurrent_genes.index.tolist()


# ═══════════════════════════════════════════════════════════════════════
# Methylation data download and DM gene computation (optional)
# ═══════════════════════════════════════════════════════════════════════

def download_tcga_brca_methylation(
    cache_dir: str | Path = "data/tcga_brca",
    force: bool = False,
) -> pd.DataFrame:
    """Download TCGA-BRCA 450K methylation beta values from UCSC Xena.

    WARNING: Large file (~2GB+). Only call if user explicitly opts in.

    Parameters
    ----------
    cache_dir : str | Path, default="data/tcga_brca"
        Directory to cache downloaded files
    force : bool, default=False
        If True, re-download even if cached file exists

    Returns
    -------
    pd.DataFrame
        Methylation beta matrix (CpGs × samples), values in [0, 1]
    """
    cache_dir = ensure_dir(cache_dir)
    beta_path = cache_dir / "TCGA-BRCA.methylation450.tsv.gz"

    logger.warning("Downloading TCGA-BRCA methylation data (LARGE FILE: ~2GB+)")
    download_file(XENA_METHYLATION_URL, beta_path, force=force)

    logger.info("Loading methylation beta matrix (this may take several minutes)...")
    beta_df = pd.read_csv(beta_path, sep='\t', index_col=0, compression='gzip')

    logger.info("Methylation matrix: %d CpGs × %d samples", *beta_df.shape)

    return beta_df


def compute_differentially_methylated_genes(
    beta_df: pd.DataFrame,
    metadata_df: pd.DataFrame,
    delta_beta_threshold: float = 0.2,
    padj_threshold: float = 0.05,
    sample_type_col: str = "sample_type.samples",
) -> dict[str, list[str]]:
    """Compute differentially methylated genes (tumor vs. normal).

    Uses Wilcoxon rank-sum test on CpG beta values, then maps CpGs to genes.

    Parameters
    ----------
    beta_df : pd.DataFrame
        Methylation beta matrix (CpGs × samples)
    metadata_df : pd.DataFrame
        Sample metadata
    delta_beta_threshold : float, default=0.2
        Minimum |Δβ| for calling a CpG differentially methylated
    padj_threshold : float, default=0.05
        Adjusted p-value threshold
    sample_type_col : str
        Column name for sample type in metadata_df

    Returns
    -------
    dict[str, list[str]]
        Dict with keys "TCGA_BRCA_HYPERMETHYLATED_GENES" and
        "TCGA_BRCA_HYPOMETHYLATED_GENES"
    """
    logger.info("Computing differentially methylated CpGs...")

    # This is a placeholder - full implementation would:
    # 1. Map sample IDs between beta_df and metadata_df
    # 2. Split into tumor vs. normal
    # 3. For each CpG, compute Δβ = mean(tumor) - mean(normal)
    # 4. Run Wilcoxon test for each CpG
    # 5. Apply FDR correction
    # 6. Map significant CpGs to genes using Illumina 450K manifest
    # 7. Return gene lists

    logger.warning("Methylation analysis not yet fully implemented - returning empty dict")
    return {
        "TCGA_BRCA_HYPERMETHYLATED_GENES": [],
        "TCGA_BRCA_HYPOMETHYLATED_GENES": [],
    }


# ═══════════════════════════════════════════════════════════════════════
# Master builder function
# ═══════════════════════════════════════════════════════════════════════

def build_tcga_brca_gene_sets(
    cache_dir: str | Path = "data/tcga_brca",
    output_dir: str | Path = "data/reference_gene_sets",
    include_methylation: bool = False,
    rebuild: bool = False,
) -> dict[str, list[str]]:
    """Build all TCGA-BRCA derived gene sets.

    Orchestrates data download, analysis, and gene-set derivation.
    Caches results as .gmt files. If cached files exist and rebuild=False,
    loads from cache.

    Parameters
    ----------
    cache_dir : str | Path, default="data/tcga_brca"
        Directory for caching raw TCGA data
    output_dir : str | Path, default="data/reference_gene_sets"
        Directory for saving derived gene sets (.gmt files)
    include_methylation : bool, default=False
        If True, download methylation data and compute DM genes
        WARNING: Large download (~2GB+)
    rebuild : bool, default=False
        If True, force re-download and recomputation even if cached

    Returns
    -------
    dict[str, list[str]]
        Dict mapping gene-set names to gene lists
    """
    cache_dir = ensure_dir(cache_dir)
    output_dir = ensure_dir(output_dir)
    manifest_path = output_dir / "manifest.json"

    # Check if cached gene sets exist
    if not rebuild and manifest_path.exists():
        logger.info("Loading TCGA-BRCA gene sets from cache")
        manifest = load_manifest(manifest_path)

        # Load all gene sets from .gmt files
        all_gene_sets = {}
        for set_name in manifest.get('gene_sets', {}).keys():
            gmt_file = output_dir / f"{set_name}.gmt"
            if gmt_file.exists():
                from .utils import read_gmt
                gene_sets = read_gmt(gmt_file)
                all_gene_sets.update(gene_sets)

        if all_gene_sets:
            logger.info("Loaded %d gene sets from cache", len(all_gene_sets))
            return all_gene_sets
        else:
            logger.warning("Manifest exists but no .gmt files found - rebuilding")

    # Download and process data
    logger.info("=" * 60)
    logger.info("Building TCGA-BRCA gene sets from scratch")
    logger.info("=" * 60)

    all_gene_sets = {}
    manifest_data = {
        "version": "1.0.0",
        "created_at": datetime.now().isoformat(),
        "tcga_brca_data_source": "UCSC_Xena_GDC_hub",
        "gene_sets": {},
    }

    # 1. Download expression data
    logger.info("\n[1/4] Downloading expression data...")
    expression_df, metadata_df = download_tcga_brca_expression(cache_dir, force=rebuild)

    # 2. Compute pan-cancer DE
    logger.info("\n[2/4] Computing pan-cancer differential expression...")
    de_pan = compute_de_genes(
        expression_df, metadata_df,
        comparison="tumor_vs_normal",
        subtype=None,
        logfc_threshold=1.0,
        padj_threshold=0.05,
    )
    all_gene_sets.update(de_pan)

    for set_name, genes in de_pan.items():
        manifest_data['gene_sets'][set_name] = {
            "n_genes": len(genes),
            "method": "wilcoxon_rank_sum",
            "thresholds": {"log2fc": 1.0, "padj": 0.05},
        }

    # 3. Compute subtype-specific DE
    logger.info("\n[3/4] Computing subtype-specific differential expression...")
    subtypes = ["LumA", "LumB", "Basal", "Her2"]
    for subtype in subtypes:
        logger.info("  Analyzing %s subtype...", subtype)
        try:
            de_subtype = compute_de_genes(
                expression_df, metadata_df,
                comparison="tumor_vs_normal",
                subtype=subtype,
                logfc_threshold=1.0,
                padj_threshold=0.05,
            )
            all_gene_sets.update(de_subtype)

            for set_name, genes in de_subtype.items():
                manifest_data['gene_sets'][set_name] = {
                    "n_genes": len(genes),
                    "subtype": subtype,
                    "method": "wilcoxon_rank_sum",
                    "thresholds": {"log2fc": 1.0, "padj": 0.05},
                }
        except Exception as e:
            logger.warning("  Failed to analyze %s: %s", subtype, e)

    # 4. Download mutations and compute recurrent
    logger.info("\n[4/4] Computing recurrently mutated genes...")
    try:
        mutations_df = download_tcga_brca_mutations(cache_dir, force=rebuild)
        recurrent_genes = compute_recurrently_mutated_genes(mutations_df, min_frequency=0.02)

        all_gene_sets["TCGA_BRCA_RECURRENT_MUTATIONS"] = recurrent_genes
        manifest_data['gene_sets']["TCGA_BRCA_RECURRENT_MUTATIONS"] = {
            "n_genes": len(recurrent_genes),
            "min_frequency": 0.02,
            "data_source": "cbioportal_pan_can_atlas_2018",
        }
    except Exception as e:
        logger.error("Failed to download/process mutations: %s", e)

    # 5. Optionally compute methylation
    if include_methylation:
        logger.info("\n[OPTIONAL] Computing differentially methylated genes...")
        try:
            beta_df = download_tcga_brca_methylation(cache_dir, force=rebuild)
            dm_genes = compute_differentially_methylated_genes(
                beta_df, metadata_df,
                delta_beta_threshold=0.2,
                padj_threshold=0.05,
            )
            all_gene_sets.update(dm_genes)

            for set_name, genes in dm_genes.items():
                manifest_data['gene_sets'][set_name] = {
                    "n_genes": len(genes),
                    "method": "wilcoxon_rank_sum",
                    "thresholds": {"delta_beta": 0.2, "padj": 0.05},
                }
        except Exception as e:
            logger.error("Failed to download/process methylation: %s", e)

    # Save gene sets as .gmt files
    logger.info("\n" + "=" * 60)
    logger.info("Saving gene sets to %s", output_dir)

    for set_name, genes in all_gene_sets.items():
        if genes:  # Only save non-empty gene sets
            gmt_path = output_dir / f"{set_name}.gmt"
            write_gmt({set_name: genes}, gmt_path)

    # Save manifest
    save_manifest(manifest_data, manifest_path)

    logger.info("=" * 60)
    logger.info("TCGA-BRCA gene-set build complete")
    logger.info("  Total gene sets: %d", len(all_gene_sets))
    logger.info("  Output directory: %s", output_dir)
    logger.info("=" * 60)

    return all_gene_sets
