"""Pathway Discovery Pipeline — 4-step epigenetic discovery analysis.

Sits downstream of the IPA pathway filtering scripts. Takes pre-filtered
pathways with gene-level annotations, Pi-scores, beta matrices, and
probe-gene mappings, then runs:

    Step 1  Breast-cancer relevance filter (hypergeometric overlap tests)
    Step 2  PubMed literature gap mining (epigenetic under-study detection)
    Step 3  Intra-cohort co-methylation network analysis
    Step 4  Composite ranking with CSV / visualization output

Usage
-----
    python src/pathway_discovery.py          # runs with synthetic demo data
    from pathway_discovery import run_pipeline  # programmatic access
"""

from __future__ import annotations

import json
import logging
import os
import socket
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from dotenv import load_dotenv

load_dotenv()

import gseapy
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Entrez
from scipy import stats
from statsmodels.stats.multitest import multipletests

logger = logging.getLogger(__name__)


# ═══════════════════════════════════════════════════════════════════════
# Step 0 — Configuration, validation, logging
# ═══════════════════════════════════════════════════════════════════════

@dataclass
class PipelineConfig:
    """All tunable parameters for the discovery pipeline."""

    overlap_pvalue_threshold: float = 0.05
    fdr_correction_method: str = "fdr_bh"

    entrez_email: str = "your@email.com"
    entrez_api_key: str | None = None
    pubmed_sleep_interval: float = 0.34
    pubmed_max_retries: int = 3

    min_genes_in_pathway: int = 3
    correlation_method: str = "spearman"
    permutation_n: int = 1000
    top_k_permutation: int = 5

    pi_weight: float = 1.0
    gap_weight: float = 1.0

    species: str = "Human"
    results_dir: str = "results"

    @classmethod
    def from_env(cls) -> PipelineConfig:
        """Build a config from environment variables / .env file."""
        kwargs: dict[str, Any] = {}

        if v := os.getenv("ENTREZ_EMAIL"):
            kwargs["entrez_email"] = v
        if v := os.getenv("ENTREZ_API_KEY"):
            kwargs["entrez_api_key"] = v
        if v := os.getenv("PUBMED_SLEEP_INTERVAL"):
            kwargs["pubmed_sleep_interval"] = float(v)
        if v := os.getenv("PUBMED_MAX_RETRIES"):
            kwargs["pubmed_max_retries"] = int(v)
        if v := os.getenv("OVERLAP_PVALUE_THRESHOLD"):
            kwargs["overlap_pvalue_threshold"] = float(v)
        if v := os.getenv("MIN_GENES_IN_PATHWAY"):
            kwargs["min_genes_in_pathway"] = int(v)
        if v := os.getenv("PERMUTATION_N"):
            kwargs["permutation_n"] = int(v)
        if v := os.getenv("PI_WEIGHT"):
            kwargs["pi_weight"] = float(v)
        if v := os.getenv("GAP_WEIGHT"):
            kwargs["gap_weight"] = float(v)

        return cls(**kwargs)


def validate_inputs(
    pathway_df: pd.DataFrame,
    beta_matrix: pd.DataFrame | None = None,
    probe_gene_map: pd.DataFrame | None = None,
) -> None:
    """Check DataFrame schemas and value ranges, raising ValueError on failure."""
    required_cols = {"Pathway", "Genes"}
    missing = required_cols - set(pathway_df.columns)
    if missing:
        raise ValueError(f"pathway_df missing required columns: {missing}")

    if pathway_df.empty:
        raise ValueError("pathway_df is empty")

    has_genes = pathway_df["Genes"].apply(
        lambda g: bool(isinstance(g, str) and g.strip())
    )
    if not has_genes.any():
        raise ValueError("No pathways have gene lists — cannot run pipeline")

    if beta_matrix is not None:
        vals = beta_matrix.select_dtypes(include=[np.number])
        if vals.size > 0 and (vals.min().min() < -0.01 or vals.max().max() > 1.01):
            raise ValueError(
                "Beta matrix contains values outside the expected [0, 1] range"
            )

    if probe_gene_map is not None:
        required_map_cols = {"Probe", "Gene"}
        missing_map = required_map_cols - set(probe_gene_map.columns)
        if missing_map:
            raise ValueError(f"probe_gene_map missing columns: {missing_map}")


def setup_logging(level: int = logging.INFO) -> None:
    """Configure root logger with timestamp format."""
    logging.basicConfig(
        level=level,
        format="%(asctime)s  %(levelname)-8s  %(name)s — %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


# ═══════════════════════════════════════════════════════════════════════
# Step 1 — Breast-cancer biological grounding
# ═══════════════════════════════════════════════════════════════════════

# Two-tier reference sources.  Value semantics: None = include every set
# in the library; a list of strings = keep only sets whose name contains
# at least one keyword (case-insensitive).
#
# GATING sources contain curated disease–gene associations.  A pathway must
# have ≥1 significant overlap with a gating set to pass Step 1.
BC_GATING_SOURCES: dict[str, list[str] | None] = {
    "DisGeNET": ["estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B"],
    "GWAS_Catalog_2023": ["estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B"],
    "Jensen_DISEASES": ["estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B"],
    "OMIM_Expanded": ["estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B"],
}

# ANNOTATION sources provide additional biological context but do NOT
# determine whether a pathway passes or fails the filter.
BC_ANNOTATION_SOURCES: dict[str, list[str] | None] = {
    "MCF7_Perturbations_from_GEO_up": [
        "estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B", "breast"
    ],
    "MCF7_Perturbations_from_GEO_down": [
        "estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B", "breast"
    ],
    "MSigDB_Oncogenic_Signatures": [
        "estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B", "breast"
    ],
    "MSigDB_Hallmark_2020": [
        "estrogen", "her2", "progesterone", "triple-negative", "TNBC", "luminal A", "luminal B", "breast"
    ],
}


def _load_gene_set_sources(
    sources: dict[str, list[str] | None],
    organism: str = "Human",
    label: str = "reference",
) -> dict[str, set[str]]:
    """Download gene-set libraries via gseapy and keep keyword-filtered sets."""
    merged: dict[str, set[str]] = {}
    total_raw = 0

    for lib_name, keywords in sources.items():
        try:
            lib = gseapy.get_library(name=lib_name, organism=organism)
        except Exception:
            logger.warning("Could not load library '%s' — skipping", lib_name)
            continue

        total_raw += len(lib)
        kept = 0

        for set_name, genes in lib.items():
            if keywords is not None:
                if not any(kw.lower() in set_name.lower() for kw in keywords):
                    continue
            key = f"{lib_name}::{set_name}"
            merged[key] = set(genes)
            kept += 1

        logger.info(
            "  %s: %d / %d gene sets kept",
            lib_name, kept, len(lib),
        )

    logger.info(
        "%s: %d gene sets from %d libraries (%d total sets scanned)",
        label.capitalize(), len(merged), len(sources), total_raw,
    )
    return merged


def _hypergeom_test(
    pathway_genes: set[str],
    reference_set_in_bg: set[str],
    background_size: int,
) -> tuple[int, float]:
    """Hypergeometric overlap test.

    All gene sets must already be restricted to the background universe.
    Returns (overlap_count, p_value) where p_value = P(X >= k).
    """
    k = len(pathway_genes & reference_set_in_bg)
    if k == 0:
        return 0, 1.0
    N = background_size
    K = len(reference_set_in_bg)
    n = len(pathway_genes)
    pval = float(stats.hypergeom.sf(k - 1, N, K, n))
    return k, pval


def _run_overlap_tests(
    pathway_genes: set[str],
    reference_in_bg: dict[str, set[str]],
    background_size: int,
    fdr_method: str,
    q_threshold: float,
) -> dict[str, Any] | None:
    """Test *pathway_genes* against every set in *reference_in_bg*.

    Returns a summary dict if ≥1 significant overlap exists, else None.
    """
    pvals, set_names, overlaps = [], [], []

    for set_name, gene_set_bg in reference_in_bg.items():
        k, pval = _hypergeom_test(pathway_genes, gene_set_bg, background_size)
        pvals.append(pval)
        set_names.append(set_name)
        overlaps.append(pathway_genes & gene_set_bg)

    if not pvals:
        return None

    _, qvals, _, _ = multipletests(pvals, method=fdr_method)
    sig_count = int(np.sum(qvals < q_threshold))

    if sig_count == 0:
        return None

    best_idx = int(np.argmin(qvals))
    return {
        "best_set": set_names[best_idx],
        "best_genes": ", ".join(sorted(overlaps[best_idx])) or pd.NA,
        "best_q": float(qvals[best_idx]),
        "sig_count": sig_count,
    }


def _restrict_to_background(
    gene_sets: dict[str, set[str]],
    background: set[str],
    label: str,
) -> dict[str, set[str]]:
    """Intersect each gene set with the background and drop empty ones."""
    restricted = {n: g & background for n, g in gene_sets.items()}
    restricted = {n: g for n, g in restricted.items() if g}
    logger.info(
        "%d / %d %s sets have ≥1 gene in the background",
        len(restricted), len(gene_sets), label,
    )
    return restricted


def compute_breast_cancer_relevance(
    pathway_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig,
) -> pd.DataFrame:
    """Step 1: gate pathways on disease-database overlap, annotate with broader context.

    A pathway must have ≥1 significant overlap (FDR q < threshold) with a
    **gating** source (curated disease–gene databases) to survive.  Annotation
    sources (hallmarks, MCF7 perturbations, oncogenic signatures) are tested
    separately and recorded for context but do not affect the gate.

    Pathways with no genes or no significant gating overlap are removed.
    """
    # ── Load both tiers ──
    logger.info("Loading gating sources (disease databases) …")
    gating_sets = _load_gene_set_sources(BC_GATING_SOURCES, config.species, "gating")
    if not gating_sets:
        raise RuntimeError("Step 1 failed: no gating gene sets available")

    logger.info("Loading annotation sources …")
    annot_sets = _load_gene_set_sources(BC_ANNOTATION_SOURCES, config.species, "annotation")

    # ── Restrict to background ──
    background_genes = set(probe_gene_map["Gene"].dropna().unique())
    background_size = len(background_genes)
    logger.info("Background gene universe size: %d", background_size)

    gating_in_bg = _restrict_to_background(gating_sets, background_genes, "gating")
    annot_in_bg = _restrict_to_background(annot_sets, background_genes, "annotation")

    # ── Test each pathway ──
    results: list[dict[str, Any]] = []
    n_before = len(pathway_df)

    for _, row in pathway_df.iterrows():
        pathway_name = row["Pathway"]
        genes_raw = row["Genes"]

        if not isinstance(genes_raw, str) or not genes_raw.strip():
            logger.info("  ✗ %s — no gene list, dropping", pathway_name)
            continue

        gene_list = [g.strip() for g in genes_raw.split(",") if g.strip()]
        pathway_genes = set(gene_list) & background_genes

        if not pathway_genes:
            logger.info("  ✗ %s — no genes in background, dropping", pathway_name)
            continue

        # Gate: must pass disease-database overlap
        gate = _run_overlap_tests(
            pathway_genes, gating_in_bg, background_size,
            config.fdr_correction_method, config.overlap_pvalue_threshold,
        )

        if gate is None:
            logger.info("  ✗ %s — no significant disease-database overlap, dropping", pathway_name)
            continue

        record: dict[str, Any] = {
            "Pathway": pathway_name,
            "Best_BC_Reference_Set": gate["best_set"],
            "Best_Overlap_Genes": gate["best_genes"],
            "Best_Overlap_Qvalue": gate["best_q"],
            "Num_Significant_BC_Overlaps": gate["sig_count"],
        }

        # Annotation: optional context from broader sources
        annot = _run_overlap_tests(
            pathway_genes, annot_in_bg, background_size,
            config.fdr_correction_method, config.overlap_pvalue_threshold,
        )
        if annot is not None:
            record["Best_Annotation_Set"] = annot["best_set"]
            record["Num_Annotation_Overlaps"] = annot["sig_count"]
        else:
            record["Best_Annotation_Set"] = pd.NA
            record["Num_Annotation_Overlaps"] = 0

        results.append(record)
        logger.info(
            "  ✓ %s — %d disease-db overlaps (best: %s, q=%.2e), %d annotation overlaps",
            pathway_name, gate["sig_count"], gate["best_set"], gate["best_q"],
            record["Num_Annotation_Overlaps"],
        )

    overlap_df = pd.DataFrame(results)
    pathway_df = pathway_df.merge(overlap_df, on="Pathway", how="inner")

    n_after = len(pathway_df)
    logger.info(
        "Step 1 complete — %d / %d pathways passed breast-cancer relevance filter (%d removed)",
        n_after, n_before, n_before - n_after,
    )
    return pathway_df


# ═══════════════════════════════════════════════════════════════════════
# Step 2 — PubMed literature gap mining
# ═══════════════════════════════════════════════════════════════════════

ENTREZ_TIMEOUT_SECONDS = 30


@contextmanager
def _socket_timeout(seconds: float):
    """Temporarily set a global socket timeout, restoring the previous value on exit."""
    prev = socket.getdefaulttimeout()
    socket.setdefaulttimeout(seconds)
    try:
        yield
    finally:
        socket.setdefaulttimeout(prev)


class PubMedCache:
    """Disk-backed cache for PubMed query counts.

    Saves to a JSON file after every successful write so that progress
    survives crashes.  Keys are the raw PubMed query strings.
    """

    def __init__(self, cache_dir: str | Path = "cache") -> None:
        self._dir = Path(cache_dir)
        self._dir.mkdir(parents=True, exist_ok=True)
        self._path = self._dir / "pubmed_query_cache.json"
        self._data: dict[str, int] = {}
        if self._path.exists():
            with open(self._path) as f:
                self._data = json.load(f)
            logger.info("Loaded PubMed cache with %d entries from %s", len(self._data), self._path)

    def get(self, query: str) -> int | None:
        return self._data.get(query)

    def put(self, query: str, count: int) -> None:
        self._data[query] = count
        self._flush()

    def _flush(self) -> None:
        with open(self._path, "w") as f:
            json.dump(self._data, f)

    def __len__(self) -> int:
        return len(self._data)


def _safe_entrez_search(
    query: str,
    config: PipelineConfig,
    cache: PubMedCache | None = None,
) -> int:
    """Run an Entrez ESearch with retry/backoff, returning the result count.

    Checks the disk cache first.  On success the result is written back
    to the cache so it persists across runs.  Each network call is
    wrapped with a socket timeout to prevent indefinite hangs.
    """
    if cache is not None:
        cached = cache.get(query)
        if cached is not None:
            return cached

    Entrez.email = config.entrez_email
    if config.entrez_api_key:
        Entrez.api_key = config.entrez_api_key

    for attempt in range(config.pubmed_max_retries):
        try:
            with _socket_timeout(ENTREZ_TIMEOUT_SECONDS):
                handle = Entrez.esearch(db="pubmed", term=query, retmax=0)
                record = Entrez.read(handle)
                handle.close()
            count = int(record["Count"])
            if cache is not None:
                cache.put(query, count)
            time.sleep(config.pubmed_sleep_interval)
            return count
        except Exception as exc:
            wait = 2 ** attempt
            logger.warning(
                "Entrez query failed (attempt %d/%d): %s — retrying in %ds",
                attempt + 1, config.pubmed_max_retries, exc, wait,
            )
            time.sleep(wait)

    logger.error("Entrez query exhausted retries: %s", query)
    return 0


def compute_epigenetic_gap(
    pathway_df: pd.DataFrame,
    config: PipelineConfig,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Step 2: mine PubMed for each pathway's genes to find literature gaps.

    Returns (updated pathway_df, per_gene_audit_df).
    """
    cache = PubMedCache(Path(config.results_dir) / "cache")
    gene_records: list[dict[str, Any]] = []
    pathway_records: list[dict[str, Any]] = []

    for _, row in pathway_df.iterrows():
        pathway_name = row["Pathway"]
        genes_raw = row["Genes"]

        if not isinstance(genes_raw, str) or not genes_raw.strip():
            pathway_records.append({
                "Pathway": pathway_name,
                "Total_General_Citations": 0,
                "Total_Epigenetic_Citations": 0,
                "Epigenetic_Gap_Ratio": np.nan,
                "Discovery_Score": np.nan,
            })
            logger.info("  %s — no genes, skipping PubMed queries", pathway_name)
            continue

        genes_raw = [g.strip() for g in genes_raw.split(",") if g.strip()]

        total_general = 0
        total_epigenetic = 0

        for gene in genes_raw:
            query_a = f'"{gene}"[Title/Abstract] AND "breast cancer"[Title/Abstract]'
            query_b = (
                f'"{gene}"[Title/Abstract] AND "breast cancer"[Title/Abstract] '
                f'AND (methylation[Title/Abstract] OR epigenetic[Title/Abstract])'
            )

            count_a = _safe_entrez_search(query_a, config, cache)
            count_b = _safe_entrez_search(query_b, config, cache)

            gene_records.append({
                "Pathway": pathway_name,
                "Gene": gene,
                "General_BC_Citations": count_a,
                "Epigenetic_BC_Citations": count_b,
            })
            total_general += count_a
            total_epigenetic += count_b

        gap_ratio = (total_epigenetic + 1) / (total_general + 1)

        pi_score = row.get("Pi_Score", 1.0)
        if pd.isna(pi_score):
            pi_score = 1.0

        discovery_score = float(pi_score) ** config.pi_weight / (
            gap_ratio ** config.gap_weight
        )

        pathway_records.append({
            "Pathway": pathway_name,
            "Total_General_Citations": total_general,
            "Total_Epigenetic_Citations": total_epigenetic,
            "Epigenetic_Gap_Ratio": gap_ratio,
            "Discovery_Score": discovery_score,
        })

        logger.info(
            "  %s — general=%d  epigenetic=%d  gap=%.4f  disc=%.2f",
            pathway_name, total_general, total_epigenetic, gap_ratio, discovery_score,
        )

    gap_df = pd.DataFrame(pathway_records)
    audit_df = pd.DataFrame(gene_records)

    pathway_df = pathway_df.merge(gap_df, on="Pathway", how="left")
    logger.info("Step 2 complete — queried %d genes across %d pathways (%d cached PubMed results on disk)",
                len(audit_df), len(pathway_df), len(cache))
    return pathway_df, audit_df


# ═══════════════════════════════════════════════════════════════════════
# Step 3 — Co-methylation network analysis
# ═══════════════════════════════════════════════════════════════════════

def _collapse_to_gene_betas(
    genes: list[str],
    beta_matrix: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
) -> pd.DataFrame:
    """Mean beta per gene per sample, from probe-level data."""
    mapping = probe_gene_map[probe_gene_map["Gene"].isin(genes)]
    available_probes = mapping["Probe"][mapping["Probe"].isin(beta_matrix.index)]
    if available_probes.empty:
        return pd.DataFrame()

    sub = beta_matrix.loc[available_probes.values].copy()
    sub["Gene"] = mapping.set_index("Probe").loc[sub.index, "Gene"].values
    return sub.groupby("Gene").mean()


def compute_comethylation(
    pathway_df: pd.DataFrame,
    beta_matrix: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig,
) -> pd.DataFrame:
    """Step 3: compute intra-pathway co-methylation and permutation tests."""
    cohesion_records: list[dict[str, Any]] = []
    correlation_matrices: dict[str, pd.DataFrame] = {}

    has_discovery = "Discovery_Score" in pathway_df.columns
    if has_discovery:
        sorted_df = pathway_df.sort_values("Discovery_Score", ascending=False)
    else:
        sorted_df = pathway_df

    for rank, (_, row) in enumerate(sorted_df.iterrows()):
        pathway_name = row["Pathway"]
        genes_raw = row["Genes"]
        if isinstance(genes_raw, str):
            genes_raw = [g.strip() for g in genes_raw.split(",") if g.strip()]

        gene_betas = _collapse_to_gene_betas(genes_raw, beta_matrix, probe_gene_map)

        if gene_betas.shape[0] < config.min_genes_in_pathway:
            cohesion_records.append({
                "Pathway": pathway_name,
                "Mean_Absolute_Correlation": np.nan,
                "Median_Absolute_Correlation": np.nan,
                "Min_Pairwise_Correlation": np.nan,
                "Num_Strong_Pairs": 0,
                "Cohesion_Status": "insufficient_data",
                "Cohesion_Pvalue": np.nan,
            })
            logger.warning(
                "  %s — only %d gene(s) in beta data, flagging insufficient",
                pathway_name, gene_betas.shape[0],
            )
            continue

        if config.correlation_method == "spearman":
            corr_matrix = gene_betas.T.corr(method="spearman")
        else:
            corr_matrix = gene_betas.T.corr(method="pearson")

        correlation_matrices[pathway_name] = corr_matrix

        mask = np.triu(np.ones(corr_matrix.shape, dtype=bool), k=1)
        upper_vals = corr_matrix.values[mask]
        abs_vals = np.abs(upper_vals)

        mean_abs = float(np.mean(abs_vals)) if len(abs_vals) > 0 else np.nan
        median_abs = float(np.median(abs_vals)) if len(abs_vals) > 0 else np.nan
        min_corr = float(np.min(upper_vals)) if len(upper_vals) > 0 else np.nan
        strong_pairs = int(np.sum(abs_vals > 0.5))

        cohesion_pval = np.nan
        if has_discovery and rank < config.top_k_permutation:
            observed = mean_abs
            n_genes = gene_betas.shape[0]
            n_samples = gene_betas.shape[1]
            exceed_count = 0

            for _ in range(config.permutation_n):
                perm_betas = pd.DataFrame(
                    np.column_stack([
                        beta_matrix.sample(n=1).values.flatten()[:n_samples]
                        for _ in range(n_genes)
                    ]).T,
                    columns=gene_betas.columns,
                )
                if config.correlation_method == "spearman":
                    perm_corr = perm_betas.T.corr(method="spearman")
                else:
                    perm_corr = perm_betas.T.corr(method="pearson")

                perm_mask = np.triu(np.ones(perm_corr.shape, dtype=bool), k=1)
                perm_abs = np.abs(perm_corr.values[perm_mask])
                if len(perm_abs) > 0 and np.mean(perm_abs) >= observed:
                    exceed_count += 1

            cohesion_pval = (exceed_count + 1) / (config.permutation_n + 1)
            logger.info(
                "  %s — permutation p=%.4f (observed=%.4f)",
                pathway_name, cohesion_pval, observed,
            )

        cohesion_records.append({
            "Pathway": pathway_name,
            "Mean_Absolute_Correlation": mean_abs,
            "Median_Absolute_Correlation": median_abs,
            "Min_Pairwise_Correlation": min_corr,
            "Num_Strong_Pairs": strong_pairs,
            "Cohesion_Status": "computed",
            "Cohesion_Pvalue": cohesion_pval,
        })

    cohesion_df = pd.DataFrame(cohesion_records)
    pathway_df = pathway_df.merge(cohesion_df, on="Pathway", how="left")

    # Stash correlation matrices as an attribute for plotting
    pathway_df.attrs["correlation_matrices"] = correlation_matrices

    computed = cohesion_df["Cohesion_Status"].eq("computed").sum()
    logger.info("Step 3 complete — co-methylation computed for %d/%d pathways",
                computed, len(pathway_df))
    return pathway_df


# ═══════════════════════════════════════════════════════════════════════
# Step 4 — Integration, ranking, export, plots
# ═══════════════════════════════════════════════════════════════════════

def integrate_and_rank(pathway_df: pd.DataFrame) -> pd.DataFrame:
    """Sort by Discovery_Score desc, then Mean_Absolute_Correlation desc."""
    sort_cols, ascending = [], []
    if "Discovery_Score" in pathway_df.columns:
        sort_cols.append("Discovery_Score")
        ascending.append(False)
    if "Mean_Absolute_Correlation" in pathway_df.columns:
        sort_cols.append("Mean_Absolute_Correlation")
        ascending.append(False)

    if sort_cols:
        pathway_df = pathway_df.sort_values(sort_cols, ascending=ascending)

    pathway_df = pathway_df.reset_index(drop=True)
    pathway_df["Final_Rank"] = pathway_df.index + 1
    return pathway_df


def export_results(
    pathway_df: pd.DataFrame,
    audit_df: pd.DataFrame | None,
    config: PipelineConfig,
) -> None:
    """Write ranked pathways and per-gene audit to CSV."""
    out_dir = Path(config.results_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ranking_path = out_dir / "pathway_discovery_ranking.csv"
    pathway_df.to_csv(ranking_path, index=False)
    logger.info("Ranking CSV saved to %s", ranking_path)

    if audit_df is not None and not audit_df.empty:
        audit_path = out_dir / "per_gene_pubmed_citations.csv"
        audit_df.to_csv(audit_path, index=False)
        logger.info("Per-gene audit CSV saved to %s", audit_path)

    logger.info("Top 5 pathways:")
    for _, row in pathway_df.head(5).iterrows():
        disc = row.get("Discovery_Score", "N/A")
        corr = row.get("Mean_Absolute_Correlation", "N/A")
        if isinstance(disc, float):
            disc = f"{disc:.2f}"
        if isinstance(corr, float):
            corr = f"{corr:.4f}"
        logger.info(
            "  #%d  %s  (Discovery=%-8s  Cohesion=%-8s)",
            row.get("Final_Rank", "?"), row["Pathway"], disc, corr,
        )


def plot_results(
    pathway_df: pd.DataFrame,
    config: PipelineConfig,
) -> None:
    """Generate heatmaps for top pathway correlation matrices and a scatter."""
    out_dir = Path(config.results_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    corr_matrices = pathway_df.attrs.get("correlation_matrices", {})

    top_pathways = pathway_df.head(2)["Pathway"].tolist()
    for pw_name in top_pathways:
        if pw_name not in corr_matrices:
            continue
        corr = corr_matrices[pw_name]
        fig, ax = plt.subplots(figsize=(8, 6))
        sns.heatmap(
            corr,
            annot=corr.shape[0] <= 15,
            fmt=".2f",
            cmap="RdBu_r",
            center=0,
            vmin=-1,
            vmax=1,
            square=True,
            ax=ax,
        )
        safe_name = pw_name.replace("/", "_").replace(" ", "_")[:60]
        ax.set_title(f"Co-methylation: {pw_name}", fontsize=11, pad=12)
        fig.tight_layout()
        fig.savefig(out_dir / f"heatmap_{safe_name}.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        logger.info("Heatmap saved for '%s'", pw_name)

    has_disc = "Discovery_Score" in pathway_df.columns
    has_corr = "Mean_Absolute_Correlation" in pathway_df.columns

    if has_disc and has_corr:
        plot_df = pathway_df.dropna(subset=["Discovery_Score", "Mean_Absolute_Correlation"])
        if not plot_df.empty:
            fig, ax = plt.subplots(figsize=(9, 6))
            ax.scatter(
                plot_df["Discovery_Score"],
                plot_df["Mean_Absolute_Correlation"],
                alpha=0.7,
                edgecolors="k",
                linewidths=0.5,
            )
            for _, row in plot_df.head(5).iterrows():
                ax.annotate(
                    row["Pathway"][:35],
                    (row["Discovery_Score"], row["Mean_Absolute_Correlation"]),
                    fontsize=7,
                    alpha=0.8,
                    xytext=(5, 5),
                    textcoords="offset points",
                )
            ax.set_xlabel("Discovery Score")
            ax.set_ylabel("Mean Absolute Co-methylation")
            ax.set_title("Discovery Score vs Co-methylation Cohesion")
            fig.tight_layout()
            fig.savefig(
                out_dir / "discovery_vs_cohesion.png", dpi=200, bbox_inches="tight",
            )
            plt.close(fig)
            logger.info("Scatter plot saved to %s", out_dir / "discovery_vs_cohesion.png")

    elif has_disc:
        plot_df = pathway_df.dropna(subset=["Discovery_Score"]).head(20)
        if not plot_df.empty:
            fig, ax = plt.subplots(figsize=(10, max(4, len(plot_df) * 0.4)))
            ax.barh(
                plot_df["Pathway"].str[:50],
                plot_df["Discovery_Score"],
                color="steelblue",
                edgecolor="k",
                linewidth=0.5,
            )
            ax.set_xlabel("Discovery Score")
            ax.set_title("Top Pathways by Discovery Score")
            ax.invert_yaxis()
            fig.tight_layout()
            fig.savefig(
                out_dir / "discovery_score_ranking.png", dpi=200, bbox_inches="tight",
            )
            plt.close(fig)
            logger.info("Bar chart saved to %s", out_dir / "discovery_score_ranking.png")


# ═══════════════════════════════════════════════════════════════════════
# Orchestrator
# ═══════════════════════════════════════════════════════════════════════

def run_pipeline(
    pathway_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig | None = None,
    beta_matrix: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Execute the discovery pipeline (Steps 1, 2, and optionally 3).

    Parameters
    ----------
    pathway_df : DataFrame
        Must have columns ``Pathway``, ``Genes`` (comma-separated string or
        list), and optionally ``Pi_Score``.
    probe_gene_map : DataFrame
        Columns ``Probe`` and ``Gene``.
    config : PipelineConfig, optional
        Pipeline parameters; uses defaults if not provided.
    beta_matrix : DataFrame, optional
        Probes × samples, values in [0, 1]. Required for Step 3
        (co-methylation). If *None*, Step 3 is skipped.

    Returns
    -------
    DataFrame with all original columns plus enrichment, literature gap,
    (optionally co-methylation), and ranking columns.
    """
    if config is None:
        config = PipelineConfig()

    setup_logging()
    validate_inputs(pathway_df, beta_matrix, probe_gene_map)

    logger.info("=" * 60)
    logger.info("Step 1 — Breast-cancer relevance filter")
    logger.info("=" * 60)
    pathway_df = compute_breast_cancer_relevance(pathway_df, probe_gene_map, config)

    logger.info("=" * 60)
    logger.info("Step 2 — PubMed literature gap mining")
    logger.info("=" * 60)
    pathway_df, audit_df = compute_epigenetic_gap(pathway_df, config)

    if beta_matrix is not None:
        logger.info("=" * 60)
        logger.info("Step 3 — Co-methylation network analysis")
        logger.info("=" * 60)
        pathway_df = compute_comethylation(pathway_df, beta_matrix, probe_gene_map, config)
    else:
        logger.info("=" * 60)
        logger.info("Step 3 — SKIPPED (no beta matrix provided)")
        logger.info("=" * 60)

    logger.info("=" * 60)
    logger.info("Step 4 — Integration, ranking, export")
    logger.info("=" * 60)
    pathway_df = integrate_and_rank(pathway_df)
    export_results(pathway_df, audit_df, config)
    plot_results(pathway_df, config)

    logger.info("Pipeline complete.")
    return pathway_df


# ═══════════════════════════════════════════════════════════════════════
# Demo / CLI entry point
# ═══════════════════════════════════════════════════════════════════════

def _build_mock_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Construct small synthetic datasets for a demo run."""
    rng = np.random.default_rng(42)

    genes_pool = [
        "BRCA1", "BRCA2", "TP53", "ESR1", "ERBB2", "CDH1", "PTEN", "PIK3CA",
        "AKT1", "MTOR", "RB1", "MYC", "CDKN2A", "FOXP3", "GATA3", "FOXA1",
        "MAP3K1", "KMT2C", "TBX3", "RUNX1",
    ]

    pathway_data = {
        "Pathway": [
            "PI3K-Akt Signaling",
            "Estrogen Receptor Pathway",
            "DNA Damage Response",
            "Cell Cycle Checkpoint",
            "Epigenetic Chromatin Remodeling",
        ],
        "Genes": [
            "PIK3CA, AKT1, MTOR, PTEN, BRCA1",
            "ESR1, GATA3, FOXA1, ERBB2, TBX3",
            "TP53, BRCA1, BRCA2, RB1, CDKN2A",
            "RB1, MYC, CDKN2A, TP53",
            "KMT2C, FOXP3, RUNX1, MAP3K1, CDH1",
        ],
        "Pi_Score": [3.2, 2.8, 4.1, 1.9, 2.5],
    }
    pathway_df = pd.DataFrame(pathway_data)

    probes = [f"cg{i:08d}" for i in range(200)]
    samples = [f"Sample_{j}" for j in range(30)]
    beta_values = rng.beta(2, 5, size=(200, 30))
    beta_matrix = pd.DataFrame(beta_values, index=probes, columns=samples)

    probe_gene_rows = []
    for i, probe in enumerate(probes):
        gene = genes_pool[i % len(genes_pool)]
        probe_gene_rows.append({"Probe": probe, "Gene": gene})
    probe_gene_map = pd.DataFrame(probe_gene_rows)

    return pathway_df, beta_matrix, probe_gene_map


def _load_real_inputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load the actual post-filter input files."""
    input_dir = Path("input/post-filter-inputs")

    pathway_df = pd.read_csv(input_dir / "pathway_df.tsv", sep="\t")
    probe_gene_map = pd.read_csv(input_dir / "probe_gene_map.tsv", sep="\t")

    has_genes = pathway_df["Genes"].notna() & (pathway_df["Genes"].str.len() > 0)
    logger.info(
        "Loaded %d pathways (%d with gene lists, %d without)",
        len(pathway_df), has_genes.sum(), (~has_genes).sum(),
    )
    logger.info("Loaded %d probe-gene mappings", len(probe_gene_map))

    return pathway_df, probe_gene_map


if __name__ == "__main__":
    setup_logging()

    pathway_df, probe_gene_map = _load_real_inputs()
    config = PipelineConfig.from_env()

    result = run_pipeline(pathway_df, probe_gene_map, config)
    print(f"\nFinal ranked table ({len(result)} pathways):")
    cols = ["Final_Rank", "Pathway", "Pi_Score"]
    if "Discovery_Score" in result.columns:
        cols.append("Discovery_Score")
    print(result[cols].to_string(index=False))
