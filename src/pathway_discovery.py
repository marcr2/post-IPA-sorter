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
from typing import Any, Iterable

from dotenv import load_dotenv

load_dotenv()

import gseapy
import numpy as np
import pandas as pd
from Bio import Entrez
from scipy import stats
from statsmodels.stats.multitest import multipletests

logger = logging.getLogger(__name__)


# ═══════════════════════════════════════════════════════════════════════
# Step 0 — Configuration, validation, logging
# ═══════════════════════════════════════════════════════════════════════

def _default_context_weights() -> dict[str, float]:
    return {
        "TSS200": 1.0,
        "TSS1500": 0.9,
        "5'UTR": 0.7,
        "1stExon": 0.7,
        "Body": 0.4,
        "3'UTR": 0.2,
        "Intergenic": 0.2,
        "ExonBnd": 0.5,
        "DEFAULT": 0.5,
        "Island": 1.0,
        "Shore": 0.7,
        "Shelf": 0.4,
        "OpenSea": 0.2,
    }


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
    # Discovery outputs directory (ranking CSVs, etc.)
    results_dir: str = "output"
    # Shared on-disk cache directory (kept stable across runs)
    cache_dir: str = "output/cache"

    # Step 2 PubMed: pathways with bc_relevance_score > bc_step2_min_score (strict inequality)
    bc_step2_min_score: float = 2.5
    bc_q_gate: float = 0.0001
    bc_k_gate: int = 2  # Lowered from 10 to allow specific, high-quality pathways
    bc_require_mutation: bool = False
    bc_w_q: float = 1
    bc_w_k: float = 1
    bc_w_sigcount: float = 0.5
    bc_w_evidence: float = 0.5
    bc_w_subtype: float = 0.3
    # Cap on the -log10(best_q) term in compute_bc_relevance_score_and_pass.
    # Mirrors the way s_k is already capped at 3.0 — without this, a single
    # huge gating set (e.g. TCGA_BRCA_DE_DOWN with ~1000 genes) can drive
    # s_q to 7+ and inflate scores for pathways that hit it by chance.
    bc_s_q_cap: float = 4
    # Truncate TCGA-BRCA differential-expression gating sets to their
    # top-N entries (the GMT files preserve wilcoxon rank order). Set to
    # 0 / None to disable. Applied only to *_DE_*, *_UP, *_DOWN sets.
    # Disabled by default — the audit showed top_n trimming hurt several
    # legitimate positives (HALLMARK_ESTROGEN_LATE, BRCA1_BRCA2) more
    # than it helped negatives. ``bc_max_gene_set_size`` does the same
    # job by simply dropping the noisiest large sets.
    bc_de_set_top_n: int = 0
    # Hard upper bound on gating gene-set size, applied after the DE
    # truncation. Sets larger than this are dropped entirely. Default
    # 1000 drops every TCGA-BRCA *_DOWN set (DE_DOWN=1071, LUMINAL_A_DOWN
    # =1095, …) which the investigation showed were driving spurious hits
    # for hemoglobin/random gene lists. Set to 0 / None to disable.
    bc_max_gene_set_size: int = 1000

    # ── v2 scoring engine ──
    # v1: legacy additive ORA-derived score (compute_bc_relevance_score_and_pass)
    # v2: multiplicative GSEA + topology + bio penalty score
    bc_score_engine: str = "v2"  # {"v1","v2"}

    # ── GSEA prerank ──
    gsea_min_size: int = 5
    gsea_max_size: int = 500
    gsea_permutation_n: int = 1000
    gsea_weight: float = 1.0
    gsea_seed: int = 42

    # ── v2 statistical strength caps ──
    bc_neg_log_q_cap: float = 6.0
    bc_nes_cap: float = 3.0

    # ── v2 biological penalty ──
    bc_pen_subtype_alpha: float = 0.6
    bc_pen_evidence_alpha: float = 0.6
    bc_pen_annotation_alpha: float = 0.4
    bc_pen_floor: float = 0.05

    # ── topology multiplier ──
    topo_enabled: bool = True
    topo_metric: str = "out_degree_centrality"  # {out_degree_centrality, betweenness, root_distance}
    topo_alpha: float = 0.5
    topo_score_cutoff: float = 0.7
    topo_use_signed: bool = True

    # ── genomic context + Δβ ingestion ──
    context_weights: dict[str, float] = field(default_factory=_default_context_weights)
    probe_aggregation: str = "weighted_mean"  # {"weighted_mean","weighted_signed_max"}
    deltabeta_path: str | None = None
    probe_context_path: str | None = None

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
        if v := os.getenv("RESULTS_DIR"):
            kwargs["results_dir"] = v
        if v := os.getenv("CACHE_DIR"):
            kwargs["cache_dir"] = v
        if v := os.getenv("BC_STEP2_MIN_SCORE"):
            kwargs["bc_step2_min_score"] = float(v)
        elif v := os.getenv("BC_RELEVANCE_SCORE_THRESHOLD"):
            kwargs["bc_step2_min_score"] = float(v)
        if v := os.getenv("BC_Q_GATE"):
            kwargs["bc_q_gate"] = float(v)
        if v := os.getenv("BC_K_GATE"):
            kwargs["bc_k_gate"] = int(v)
        if v := os.getenv("BC_REQUIRE_MUTATION"):
            kwargs["bc_require_mutation"] = v.strip().lower() in ("1", "true", "yes", "y")
        if v := os.getenv("BC_W_Q"):
            kwargs["bc_w_q"] = float(v)
        if v := os.getenv("BC_W_K"):
            kwargs["bc_w_k"] = float(v)
        if v := os.getenv("BC_W_SIGCOUNT"):
            kwargs["bc_w_sigcount"] = float(v)
        if v := os.getenv("BC_W_EVIDENCE"):
            kwargs["bc_w_evidence"] = float(v)
        if v := os.getenv("BC_W_SUBTYPE"):
            kwargs["bc_w_subtype"] = float(v)
        if v := os.getenv("BC_S_Q_CAP"):
            kwargs["bc_s_q_cap"] = float(v)
        if v := os.getenv("BC_DE_SET_TOP_N"):
            kwargs["bc_de_set_top_n"] = int(v)
        if v := os.getenv("BC_MAX_GENE_SET_SIZE"):
            kwargs["bc_max_gene_set_size"] = int(v)

        if v := os.getenv("BC_SCORE_ENGINE"):
            kwargs["bc_score_engine"] = v.strip().lower()
        if v := os.getenv("GSEA_MIN_SIZE"):
            kwargs["gsea_min_size"] = int(v)
        if v := os.getenv("GSEA_MAX_SIZE"):
            kwargs["gsea_max_size"] = int(v)
        if v := os.getenv("GSEA_PERMUTATION_N"):
            kwargs["gsea_permutation_n"] = int(v)
        if v := os.getenv("GSEA_WEIGHT"):
            kwargs["gsea_weight"] = float(v)
        if v := os.getenv("GSEA_SEED"):
            kwargs["gsea_seed"] = int(v)
        if v := os.getenv("BC_NEG_LOG_Q_CAP"):
            kwargs["bc_neg_log_q_cap"] = float(v)
        if v := os.getenv("BC_NES_CAP"):
            kwargs["bc_nes_cap"] = float(v)
        if v := os.getenv("BC_PEN_SUBTYPE_ALPHA"):
            kwargs["bc_pen_subtype_alpha"] = float(v)
        if v := os.getenv("BC_PEN_EVIDENCE_ALPHA"):
            kwargs["bc_pen_evidence_alpha"] = float(v)
        if v := os.getenv("BC_PEN_ANNOTATION_ALPHA"):
            kwargs["bc_pen_annotation_alpha"] = float(v)
        if v := os.getenv("BC_PEN_FLOOR"):
            kwargs["bc_pen_floor"] = float(v)
        if v := os.getenv("TOPO_ENABLED"):
            kwargs["topo_enabled"] = v.strip().lower() in ("1", "true", "yes", "y")
        if v := os.getenv("TOPO_METRIC"):
            kwargs["topo_metric"] = v.strip()
        if v := os.getenv("TOPO_ALPHA"):
            kwargs["topo_alpha"] = float(v)
        if v := os.getenv("TOPO_SCORE_CUTOFF"):
            kwargs["topo_score_cutoff"] = float(v)
        if v := os.getenv("TOPO_USE_SIGNED"):
            kwargs["topo_use_signed"] = v.strip().lower() in ("1", "true", "yes", "y")
        if v := os.getenv("CONTEXT_WEIGHTS_JSON"):
            try:
                obj = json.loads(v)
                if isinstance(obj, dict):
                    kwargs["context_weights"] = {str(k): float(val) for k, val in obj.items()}
            except Exception:
                logger.warning("Invalid CONTEXT_WEIGHTS_JSON; ignoring")
        if v := os.getenv("PROBE_AGGREGATION"):
            kwargs["probe_aggregation"] = v.strip()
        if v := os.getenv("DELTABETA_PATH"):
            kwargs["deltabeta_path"] = v
        if v := os.getenv("PROBE_CONTEXT_PATH"):
            kwargs["probe_context_path"] = v

        return cls(**kwargs)


def validate_inputs(
    pathway_df: pd.DataFrame,
    beta_matrix: pd.DataFrame | None = None,
    probe_gene_map: pd.DataFrame | None = None,
) -> None:
    """Check DataFrame schemas and basic matrix sanity, raising ValueError on failure."""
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
        if vals.size > 0:
            arr = vals.to_numpy(dtype=float, copy=False)
            if np.isinf(arr).any():
                raise ValueError(
                    "Beta matrix contains non-finite (+/-inf) values in numeric columns"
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
# in the library (use for libraries that are inherently breast-cancer-
# specific, e.g. MCF7); a list of disease terms = select only gene sets
# whose database-assigned disease label matches (case-insensitive).
#
# GATING sources — breast-cancer gene sets from curated disease databases,
# selected by each database's own disease classification. 

# GATING sources — TCGA-BRCA derived gene sets.
# These are inherently breast-cancer-specific by construction (derived from
# BC tumor data), covering all molecular subtypes with expression, mutation,
# and optionally methylation evidence.
#
# NOTE: Set to None to load from pre-built TCGA-BRCA gene sets in
# data/reference_gene_sets/. If that directory is empty, call
# build_tcga_brca_gene_sets() first.
BC_GATING_SOURCES: dict[str, list[str] | None] = {
    "TCGA_BRCA_DERIVED": None,  # Loaded from data/reference_gene_sets/*.gmt
}

# ANNOTATION sources — breast-cancer-specific experimental context.
# MCF7 libraries are inherently BC-specific (MCF7 is a breast cancer
# cell line, ER+/PR+/HER2- Luminal A). MSigDB Hallmark provides pathway
# definitions (not disease associations) for biological context.
BC_ANNOTATION_SOURCES: dict[str, list[str] | None] = {
    "MCF7_Perturbations_from_GEO_up": None,
    "MCF7_Perturbations_from_GEO_down": None,
    "MSigDB_Hallmark_2020": None,
}

def _is_de_set_name(set_name: str) -> bool:
    """Return True if a gating set name looks like a TCGA-BRCA DE/UP/DOWN set.

    These are the sets whose GMT files preserve wilcoxon rank order and
    that benefit from top-N truncation. Mutation / methylation sets are
    excluded so they remain at their natural (typically small) size.
    """
    upper = set_name.upper()
    if "MUTATION" in upper or "METH" in upper or "HYPER" in upper or "HYPO" in upper:
        return False
    return ("_DE_" in upper) or upper.endswith("_UP") or upper.endswith("_DOWN")


def _load_gene_set_sources(
    sources: dict[str, list[str] | None],
    organism: str = "Human",
    label: str = "reference",
    config: PipelineConfig | None = None,
) -> dict[str, set[str]]:
    """Load gene-set libraries from gseapy or local TCGA-BRCA .gmt files.

    For the special library name "TCGA_BRCA_DERIVED", loads gene sets from
    data/reference_gene_sets/*.gmt instead of querying Enrichr.

    When ``config`` is provided, two trimming steps are applied to the
    TCGA-BRCA gating sets:

    * ``config.bc_de_set_top_n``  truncates DE/UP/DOWN sets to their
      top-N entries (the GMT files preserve wilcoxon rank order).
    * ``config.bc_max_gene_set_size``  drops any remaining set larger
      than this cap.
    """
    merged: dict[str, set[str]] = {}
    total_raw = 0
    top_n = int(getattr(config, "bc_de_set_top_n", 0) or 0)
    max_size = int(getattr(config, "bc_max_gene_set_size", 0) or 0)

    for lib_name, disease_terms in sources.items():
        # Special handling for TCGA-BRCA derived gene sets
        if lib_name == "TCGA_BRCA_DERIVED":
            logger.info("  Loading TCGA-BRCA derived gene sets from local .gmt files...")
            tcga_sets = _load_tcga_brca_gene_sets()
            if not tcga_sets:
                logger.warning("  No TCGA-BRCA gene sets found - run build_tcga_brca_gene_sets() first")
                continue

            kept = 0
            dropped = 0
            for set_name, genes in tcga_sets.items():
                trimmed = list(genes)
                if top_n > 0 and _is_de_set_name(set_name) and len(trimmed) > top_n:
                    logger.info(
                        "    truncate %s: %d → top %d genes",
                        set_name, len(trimmed), top_n,
                    )
                    trimmed = trimmed[:top_n]
                if max_size > 0 and len(trimmed) > max_size:
                    logger.info(
                        "    drop %s (%d genes > max %d)",
                        set_name, len(trimmed), max_size,
                    )
                    dropped += 1
                    continue
                merged[set_name] = set(trimmed)
                kept += 1

            logger.info(
                "  TCGA_BRCA_DERIVED: %d gene sets loaded (%d dropped)",
                kept, dropped,
            )
            total_raw += len(tcga_sets)
            continue

        # Standard Enrichr library loading
        try:
            lib = gseapy.get_library(name=lib_name, organism=organism)
        except Exception:
            logger.warning("Could not load library '%s' — skipping", lib_name)
            continue

        total_raw += len(lib)
        kept = 0

        for set_name, genes in lib.items():
            if disease_terms is not None:
                if not any(t.lower() in set_name.lower() for t in disease_terms):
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


def _load_tcga_brca_gene_sets() -> dict[str, list[str]]:
    """Load TCGA-BRCA derived gene sets from local .gmt files.

    Returns
    -------
    dict[str, list[str]]
        Dict mapping gene-set names to gene lists
    """
    from pathlib import Path

    gene_sets_dir = Path("data/reference_gene_sets")

    if not gene_sets_dir.exists():
        logger.warning("Gene sets directory does not exist: %s", gene_sets_dir)
        return {}

    # Check for manifest
    manifest_path = gene_sets_dir / "manifest.json"
    if not manifest_path.exists():
        logger.warning("No manifest.json found - attempting to build TCGA-BRCA gene sets...")
        try:
            from data_acquisition import build_tcga_brca_gene_sets
            gene_sets = build_tcga_brca_gene_sets(
                cache_dir="data/tcga_brca",
                output_dir=str(gene_sets_dir),
                include_methylation=False,
                rebuild=False,
            )
            return gene_sets
        except ImportError:
            logger.error("Could not import build_tcga_brca_gene_sets - install data_acquisition module")
            return {}
        except Exception as e:
            logger.error("Failed to build TCGA-BRCA gene sets: %s", e)
            return {}

    # Load all .gmt files
    all_gene_sets = {}
    for gmt_file in gene_sets_dir.glob("*.gmt"):
        try:
            with open(gmt_file) as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) < 3:
                        continue
                    set_name = parts[0]
                    genes = parts[2:]  # Skip description field
                    all_gene_sets[set_name] = genes
        except Exception as e:
            logger.warning("Failed to read %s: %s", gmt_file, e)

    return all_gene_sets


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
    extract_metadata: bool = False,
) -> dict[str, Any] | None:
    """Test *pathway_genes* against every set in *reference_in_bg*.

    Returns a summary dict if ≥1 significant overlap exists, else None.

    Parameters
    ----------
    pathway_genes : set[str]
        Genes in the pathway being tested
    reference_in_bg : dict[str, set[str]]
        Reference gene sets restricted to background
    background_size : int
        Total background gene universe size
    fdr_method : str
        FDR correction method for multipletests
    q_threshold : float
        Q-value threshold for significance
    extract_metadata : bool, default=False
        If True, extract subtype and evidence type metadata from TCGA-BRCA set names

    Returns
    -------
    dict or None
        Summary dict with best_set, best_genes, best_q, sig_count, best_k,
        best_set_size, pathway_size_bg, and when sig_count > 0 sig_k_max,
        sig_k_sum; with extract_metadata and sig_count > 0 also sig_sets,
        subtype_coverage, evidence_types
    """
    pvals, set_names, overlaps, overlap_ks = [], [], [], []

    for set_name, gene_set_bg in reference_in_bg.items():
        k, pval = _hypergeom_test(pathway_genes, gene_set_bg, background_size)
        pvals.append(pval)
        set_names.append(set_name)
        overlaps.append(pathway_genes & gene_set_bg)
        overlap_ks.append(k)

    if not pvals:
        return None

    _, qvals, _, _ = multipletests(pvals, method=fdr_method)
    sig_mask = qvals < q_threshold
    sig_count = int(np.sum(sig_mask))

    best_idx = int(np.argmin(qvals))
    best_k = int(overlap_ks[best_idx])
    result = {
        "best_set": set_names[best_idx],
        "best_genes": ", ".join(sorted(overlaps[best_idx])) or pd.NA,
        "best_q": float(qvals[best_idx]),
        "sig_count": sig_count,
        "best_k": best_k,
        "best_set_size": len(reference_in_bg[set_names[best_idx]]),
        "pathway_size_bg": len(pathway_genes),
    }

    if sig_count > 0:
        sig_ks = [overlap_ks[i] for i in range(len(overlap_ks)) if sig_mask[i]]
        result["sig_k_max"] = int(max(sig_ks))
        result["sig_k_sum"] = int(sum(sig_ks))

    # Extract additional metadata for TCGA-BRCA gating sources
    if extract_metadata and sig_count > 0:
        sig_set_names = [set_names[i] for i in range(len(set_names)) if sig_mask[i]]
        result["sig_sets"] = ";".join(sig_set_names)

        # Extract subtype coverage from set names
        subtypes = set()
        evidence_types = set()

        for name in sig_set_names:
            name_upper = name.upper()

            # Extract subtype
            if "LUMINAL_A" in name_upper or "LUMA" in name_upper:
                subtypes.add("luminal_a")
            elif "LUMINAL_B" in name_upper or "LUMB" in name_upper:
                subtypes.add("luminal_b")
            elif "BASAL" in name_upper:
                subtypes.add("basal")
            elif "HER2" in name_upper:
                subtypes.add("her2")
            elif "TCGA_BRCA_DE_" in name_upper:
                subtypes.add("pan")
            elif "TCGA_BRCA_RECURRENT" in name_upper:
                subtypes.add("pan")
            elif "TCGA_BRCA_HYPER" in name_upper or "TCGA_BRCA_HYPO" in name_upper:
                subtypes.add("pan")

            # Extract evidence type
            if "_DE_" in name_upper or "LUMINAL" in name_upper or "BASAL" in name_upper or "HER2" in name_upper:
                evidence_types.add("expression")
            if "MUTATION" in name_upper:
                evidence_types.add("mutation")
            if "METH" in name_upper:
                evidence_types.add("methylation")

        result["subtype_coverage"] = ",".join(sorted(subtypes)) if subtypes else pd.NA
        result["evidence_types"] = ",".join(sorted(evidence_types)) if evidence_types else pd.NA

    return result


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


def _csv_field_tokens(val: Any) -> set[str]:
    if val is None or (isinstance(val, (float, np.floating)) and np.isnan(val)):
        return set()
    try:
        if pd.isna(val):
            return set()
    except (TypeError, ValueError):
        pass
    s = str(val).strip()
    if not s:
        return set()
    return {x.strip() for x in s.split(",") if x.strip()}


# ═══════════════════════════════════════════════════════════════════════
# Step 1a — Genomic context + ranking metric (v2)
# ═══════════════════════════════════════════════════════════════════════

_REFGENE_LABELS = {
    "TSS200",
    "TSS1500",
    "5'UTR",
    "1stExon",
    "Body",
    "3'UTR",
    "ExonBnd",
    "Intergenic",
}
_CPG_LABELS = {"Island", "Shore", "Shelf", "OpenSea"}


def context_weight(contexts: Iterable[str], table: dict[str, float]) -> float:
    """Multiplicative genomic-context weight for one probe."""
    cs = {c.strip() for c in contexts if isinstance(c, str) and c.strip()}
    refg = cs & _REFGENE_LABELS
    cpgs = cs & _CPG_LABELS
    default_gene = float(table.get("DEFAULT", 0.5))
    w_gene = max((float(table.get(c, default_gene)) for c in refg), default=default_gene)
    # Missing CpG relation is treated as neutral (1.0), not a penalty.
    w_cpg = max((float(table.get(c, 1.0)) for c in cpgs), default=1.0)
    return float(w_gene * w_cpg)


def _read_probe_keyed_table(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(p)
    sep = "\t" if p.suffix.lower() in {".tsv", ".tab"} else ","
    return pd.read_csv(p, sep=sep)


def read_probe_deltabeta(path: str | Path) -> pd.DataFrame:
    """Read a probe-keyed Δβ table into DataFrame[Probe, deltaBeta]."""
    from . import network_construction

    df = _read_probe_keyed_table(path)
    if "Probe" not in df.columns:
        raise ValueError("deltabeta table must include column 'Probe'")
    candidates = network_construction.detect_numeric_columns(path, exclude_id_like=True)
    value_col = None
    for c in ("deltaBeta", "delta_beta", "DeltaBeta", "delta"):
        if c in df.columns:
            value_col = c
            break
    if value_col is None:
        value_col = candidates[0] if candidates else None
    if value_col is None:
        raise ValueError("Could not detect deltaBeta numeric column in deltabeta table")
    out = df[["Probe", value_col]].copy()
    out = out.rename(columns={value_col: "deltaBeta"})
    out["deltaBeta"] = pd.to_numeric(out["deltaBeta"], errors="coerce")
    out = out.dropna(subset=["Probe"])
    return out


def read_probe_context(path: str | Path) -> pd.DataFrame:
    """Read a probe-context sidecar into DataFrame[Probe, RefGene_Group, CpG_Relation]."""
    df = _read_probe_keyed_table(path)
    if "Probe" not in df.columns:
        raise ValueError("probe context table must include column 'Probe'")
    keep: list[str] = ["Probe"]
    for col in ("RefGene_Group", "RefGene Group", "RefGeneGroup"):
        if col in df.columns:
            df = df.rename(columns={col: "RefGene_Group"})
            keep.append("RefGene_Group")
            break
    for col in ("CpG_Relation", "CpG Relation", "CpGRelation", "Relation_to_UCSC_CpG_Island"):
        if col in df.columns:
            df = df.rename(columns={col: "CpG_Relation"})
            keep.append("CpG_Relation")
            break
    if "RefGene_Group" not in df.columns and "CpG_Relation" not in df.columns:
        raise ValueError("probe context table must include 'RefGene_Group' and/or 'CpG_Relation'")
    return df[keep].copy()


def _split_context_field(val: object) -> list[str]:
    if val is None:
        return []
    try:
        if pd.isna(val):
            return []
    except Exception:
        pass
    s = str(val).strip()
    if not s:
        return []
    # Illumina annotations typically use ';' separators, but allow commas too.
    s = s.replace(",", ";")
    return [x.strip() for x in s.split(";") if x.strip()]


def build_probe_level_metric(
    deltabeta_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    context_weights: dict[str, float],
    *,
    probe_context_path: str | Path | None = None,
) -> pd.DataFrame:
    """Join probe-level Δβ + genomic context into a probe-gene metric table."""
    if "Probe" not in deltabeta_df.columns or "deltaBeta" not in deltabeta_df.columns:
        raise ValueError("deltabeta_df must have columns ['Probe','deltaBeta']")
    if "Probe" not in probe_gene_map.columns or "Gene" not in probe_gene_map.columns:
        raise ValueError("probe_gene_map must have columns ['Probe','Gene']")

    ctx_df: pd.DataFrame | None = None
    if {"RefGene_Group", "CpG_Relation"} & set(probe_gene_map.columns):
        cols = ["Probe"]
        if "RefGene_Group" in probe_gene_map.columns:
            cols.append("RefGene_Group")
        if "CpG_Relation" in probe_gene_map.columns:
            cols.append("CpG_Relation")
        ctx_df = probe_gene_map[cols].drop_duplicates("Probe")
    elif probe_context_path is not None:
        ctx_df = read_probe_context(probe_context_path)

    base = deltabeta_df.merge(
        probe_gene_map[["Probe", "Gene"]].dropna().drop_duplicates(),
        on="Probe",
        how="inner",
    )
    if ctx_df is not None:
        base = base.merge(ctx_df, on="Probe", how="left")

    def _w(row: pd.Series) -> float:
        contexts: list[str] = []
        if "RefGene_Group" in row:
            contexts.extend(_split_context_field(row.get("RefGene_Group")))
        if "CpG_Relation" in row:
            contexts.extend(_split_context_field(row.get("CpG_Relation")))
        return context_weight(contexts, context_weights) if contexts else float(context_weights.get("DEFAULT", 0.5))

    base = base.copy()
    base["deltaBeta"] = pd.to_numeric(base["deltaBeta"], errors="coerce")
    base = base.dropna(subset=["Gene", "deltaBeta"])
    base["w_c"] = base.apply(_w, axis=1)
    base["weighted_delta"] = base["w_c"].astype(float) * base["deltaBeta"].astype(float)
    return base[["Probe", "Gene", "deltaBeta", "w_c", "weighted_delta"]].copy()


def build_gene_ranking(
    probe_table: pd.DataFrame,
    *,
    aggregation: str = "weighted_mean",
) -> pd.Series:
    """Aggregate probes to genes; return gene-indexed ranking metric sorted descending."""
    if probe_table.empty:
        return pd.Series(dtype=float)
    df = probe_table.copy()
    df["Gene"] = df["Gene"].astype("string").str.upper()
    df = df.dropna(subset=["Gene"])
    if aggregation == "weighted_signed_max":
        df["abs_weighted"] = (df["weighted_delta"].astype(float)).abs()
        idx = df.groupby("Gene")["abs_weighted"].idxmax()
        out = df.loc[idx].set_index("Gene")["weighted_delta"].astype(float)
    else:  # weighted_mean
        eps = 1e-12
        num = df.groupby("Gene")["weighted_delta"].sum()
        den = df.groupby("Gene")["w_c"].sum().astype(float) + eps
        out = (num / den).astype(float)
    out = out.replace([np.inf, -np.inf], np.nan).dropna()
    out = out.sort_values(ascending=False)
    out.name = "rank_metric"
    return out


# ═══════════════════════════════════════════════════════════════════════
# Step 1b — GSEA prerank (v2)
# ═══════════════════════════════════════════════════════════════════════


def run_gsea_step1(
    rnk: pd.Series,
    gene_sets: dict[str, list[str]],
    config: PipelineConfig,
) -> pd.DataFrame:
    """Run GSEA prerank and return standardized per-pathway columns."""
    rnk = rnk.dropna()
    if rnk.empty or not gene_sets:
        return pd.DataFrame(
            columns=[
                "Pathway",
                "bc_es",
                "bc_nes",
                "bc_gsea_pval",
                "bc_gsea_qval",
                "bc_leading_edge",
            ]
        )
    rnk = rnk.sort_values(ascending=False)
    pre = gseapy.prerank(
        rnk=rnk,
        gene_sets=gene_sets,
        weighted_score_type=config.gsea_weight,
        min_size=config.gsea_min_size,
        max_size=config.gsea_max_size,
        permutation_num=config.gsea_permutation_n,
        seed=config.gsea_seed,
        no_plot=True,
        verbose=False,
        outdir=None,
    )
    df = pre.res2d.reset_index(drop=True).rename(
        columns={
            "Term": "Pathway",
            "ES": "bc_es",
            "NES": "bc_nes",
            "NOM p-val": "bc_gsea_pval",
            "FDR q-val": "bc_gsea_qval",
            "Lead_genes": "bc_leading_edge",
        }
    )
    keep = ["Pathway", "bc_es", "bc_nes", "bc_gsea_pval", "bc_gsea_qval", "bc_leading_edge"]
    for col in keep:
        if col not in df.columns:
            df[col] = np.nan if col != "Pathway" else pd.NA
    return df[keep].copy()


# ═══════════════════════════════════════════════════════════════════════
# Step 1c — Topology multiplier (v2)
# ═══════════════════════════════════════════════════════════════════════


def _root_distance_weights(g: "object") -> dict[str, float]:
    import networkx as nx

    if not isinstance(g, nx.DiGraph) or len(g) == 0:
        return {}
    sources = [n for n in g.nodes if g.in_degree(n) == 0]
    if not sources:
        sources = list(g.nodes)
    raw: dict[str, float] = {}
    for n in g.nodes:
        best = None
        for s in sources:
            try:
                d = nx.shortest_path_length(g, s, n)
            except Exception:
                continue
            best = d if best is None else min(best, d)
        raw[n] = 1.0 / (1.0 + float(best if best is not None else 1e9))
    return raw


def compute_topology_weights(
    pathway_genes: list[str],
    *,
    edges: list["object"],
    metric: str = "out_degree_centrality",
    use_signed: bool = True,
) -> dict[str, float]:
    """Per-gene topology weight in [0, 1] on the pathway-induced directed graph."""
    import networkx as nx

    genes = [g.upper() for g in pathway_genes if isinstance(g, str) and g.strip()]
    g = nx.DiGraph()
    g.add_nodes_from(genes)
    gene_set = set(genes)

    for e in edges or []:
        try:
            a = str(getattr(e, "a")).upper()
            b = str(getattr(e, "b")).upper()
        except Exception:
            continue
        if a not in gene_set or b not in gene_set:
            continue

        directed = bool(getattr(e, "directed", False))
        acting_on = getattr(e, "acting_on", None)
        if directed and acting_on:
            tgt = str(acting_on).upper()
            src = a if tgt == b else b
        else:
            src, tgt = a, b

        itype = str(getattr(e, "interaction_type", "") or "")
        sign = -1.0 if (use_signed and itype == "inhibition") else 1.0
        g.add_edge(src, tgt, weight=sign)

    if len(g) == 0:
        return {x.upper(): 0.0 for x in pathway_genes}

    if metric == "betweenness":
        raw = nx.betweenness_centrality(g)
    elif metric == "root_distance":
        raw = _root_distance_weights(g)
    else:  # out degree (centrality)
        if use_signed:
            raw = {n: abs(g.out_degree(n, weight="weight")) for n in g.nodes}
        else:
            raw = nx.out_degree_centrality(g)

    if not raw:
        return {x.upper(): 0.0 for x in pathway_genes}
    mx = max(raw.values()) or 1.0
    return {str(n).upper(): float(v) / float(mx) for n, v in raw.items()}


def pathway_topology_multiplier(
    weights: dict[str, float],
    leading_edge: list[str],
    alpha: float,
) -> float:
    if not leading_edge:
        return float(1.0 - alpha)
    vals = [float(weights.get(g.upper(), 0.0)) for g in leading_edge if isinstance(g, str) and g.strip()]
    if not vals:
        return float(1.0 - alpha)
    return float((1.0 - alpha) + alpha * (sum(vals) / len(vals)))


def _fetch_pathway_edges(genes_union: list[str], cfg: PipelineConfig) -> list["object"]:
    from . import network_construction

    genes = [g.upper() for g in genes_union if isinstance(g, str) and g.strip()]
    if not genes:
        return []

    cache_root = Path(cfg.cache_dir) / "networks"
    cache = network_construction.NetworkCache(cache_root)

    edges: list[network_construction.Edge] = []
    edges.extend(
        network_construction.fetch_string_edges(
            genes,
            direct_only=False,
            score_cutoff=cfg.topo_score_cutoff,
            cache=cache,
            species=9606,
            timeout_s=30.0,
            max_per_call=200,
        )
    )
    edges.extend(
        network_construction.fetch_string_actions(
            genes,
            score_cutoff=cfg.topo_score_cutoff,
            cache=cache,
            cache_root=cache_root,
            species=9606,
            timeout_s=30.0,
            max_per_call=200,
        )
    )
    acc_map = network_construction.fetch_uniprot_accessions(genes, cache=cache, timeout_s=20.0)
    edges.extend(
        network_construction.fetch_reactome_edges(
            genes,
            cache=cache,
            timeout_s=30.0,
            accession_map=acc_map,
        )
    )
    return edges


# ═══════════════════════════════════════════════════════════════════════
# Step 1d — Multiplicative BC relevance (v2)
# ═══════════════════════════════════════════════════════════════════════


def compute_bc_relevance_v2(
    *,
    gsea_row: pd.Series,
    gate: dict[str, Any] | None,
    annotation_hits: int,
    topology_multiplier: float,
    config: PipelineConfig,
) -> dict[str, float]:
    q = float(gsea_row.get("bc_gsea_qval", 1.0) or 1.0)
    nes = float(gsea_row.get("bc_nes", 0.0) or 0.0)

    s_q = min(-np.log10(q + 1e-12), float(config.bc_neg_log_q_cap)) / float(config.bc_neg_log_q_cap)
    s_n = min(abs(nes), float(config.bc_nes_cap)) / float(config.bc_nes_cap)
    s_stat = float(s_q * s_n)

    n_sub = len(_csv_field_tokens(gate.get("subtype_coverage") if gate else None))
    n_evi = len(_csv_field_tokens(gate.get("evidence_types") if gate else None))
    c_sub = 1.0 - float(np.exp(-float(config.bc_pen_subtype_alpha) * n_sub))
    c_evi = 1.0 - float(np.exp(-float(config.bc_pen_evidence_alpha) * n_evi))
    c_ann = 1.0 - float(np.exp(-float(config.bc_pen_annotation_alpha) * float(annotation_hits)))
    p_bio = max(float(config.bc_pen_floor), float(c_sub * c_evi * c_ann))

    score = float(s_stat * float(topology_multiplier) * p_bio)
    return {
        "bc_stat_strength": float(s_stat),
        "bc_context_penalty": float(p_bio),
        "bc_topology_multiplier": float(topology_multiplier),
        "bc_score_v2": float(score),
    }


def compute_bc_relevance_score_and_pass(
    gate: dict[str, Any] | None,
    config: PipelineConfig,
) -> tuple[float, bool]:
    """Composite BC relevance score and strict pass flag for Step 2 gating."""
    if gate is None:
        return 0.0, False

    best_q = float(gate["best_q"])
    best_k = int(gate.get("best_k", 0))
    sig_count = int(gate["sig_count"])
    evidence = _csv_field_tokens(gate.get("evidence_types"))
    subtype_n = len(_csv_field_tokens(gate.get("subtype_coverage")))

    q_safe = max(best_q, 1e-300)
    s_q_raw = float(-np.log10(q_safe))
    s_q_cap = float(config.bc_s_q_cap) if config.bc_s_q_cap and config.bc_s_q_cap > 0 else float("inf")
    s_q = min(s_q_raw, s_q_cap)
    k_gate = max(config.bc_k_gate, 1)
    s_k = min(best_k / k_gate, 3.0)

    score = (
        config.bc_w_q * s_q
        + config.bc_w_k * s_k
        + config.bc_w_sigcount * float(sig_count)
        + config.bc_w_evidence * float(len(evidence))
        + config.bc_w_subtype * float(subtype_n)
    )

    pass_q = best_q <= config.bc_q_gate
    pass_k = best_k >= config.bc_k_gate
    pass_expr = "expression" in evidence
    pass_mut = (not config.bc_require_mutation) or ("mutation" in evidence)
    # Pathway must have at least one evidence type (expression OR mutation)
    pass_evidence = pass_expr or pass_mut
    passed = pass_q and pass_k and pass_evidence and sig_count > 0

    return score, passed


def compute_breast_cancer_relevance(
    pathway_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig,
) -> pd.DataFrame:
    """Step 1: test pathways for disease-database overlap, annotate with broader context.

    Gating sources (TCGA-BRCA derived sets) drive ``bc_relevance_score`` and
    ``bc_relevance_pass`` (strict q/k/evidence gates). All pathways with genes
    in the background are retained in the table. Step 2 (PubMed) runs only on
    pathways with ``bc_relevance_score > bc_step2_min_score`` (default 5).
    Annotation sources are tested and recorded without affecting the composite score.

    Only pathways with no gene list or no genes in the background are removed.
    """
    # ── Load both tiers ──
    logger.info("Loading gating sources (disease databases) …")
    gating_sets = _load_gene_set_sources(
        BC_GATING_SOURCES, config.species, "gating", config=config,
    )
    if not gating_sets:
        raise RuntimeError("Step 1 failed: no gating gene sets available")

    logger.info("Loading annotation sources …")
    annot_sets = _load_gene_set_sources(
        BC_ANNOTATION_SOURCES, config.species, "annotation", config=config,
    )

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

        gate = _run_overlap_tests(
            pathway_genes, gating_in_bg, background_size,
            config.fdr_correction_method, config.overlap_pvalue_threshold,
            extract_metadata=True,  # Extract subtype and evidence type metadata
        )

        record: dict[str, Any] = {"Pathway": pathway_name}

        if gate is not None:
            # New columns (primary)
            record["bc_relevance_best_qval"] = gate["best_q"]
            record["bc_relevance_hits"] = gate.get("sig_sets", gate["best_set"])
            record["subtype_coverage"] = gate.get("subtype_coverage", pd.NA)
            record["evidence_types"] = gate.get("evidence_types", pd.NA)
            record["bc_relevance_best_k"] = gate.get("best_k", 0)
            record["bc_relevance_best_set_size"] = gate.get("best_set_size", 0)
            record["bc_relevance_pathway_genes_bg"] = gate.get("pathway_size_bg", len(pathway_genes))

            bc_score, bc_pass = compute_bc_relevance_score_and_pass(gate, config)
            record["bc_relevance_score"] = bc_score
            record["bc_relevance_pass"] = bc_pass

            # Old columns (backward compatibility)
            record["Num_Significant_BC_Overlaps"] = gate["sig_count"]
            record["Best_Overlap_Qvalue"] = gate["best_q"]
            record["Best_BC_Reference_Set"] = gate["best_set"]
            record["Best_Overlap_Genes"] = gate["best_genes"]
        else:
            # New columns
            record["bc_relevance_best_qval"] = np.nan
            record["bc_relevance_hits"] = pd.NA
            record["subtype_coverage"] = pd.NA
            record["evidence_types"] = pd.NA
            record["bc_relevance_best_k"] = 0
            record["bc_relevance_best_set_size"] = 0
            record["bc_relevance_pathway_genes_bg"] = len(pathway_genes)
            record["bc_relevance_score"] = 0.0
            record["bc_relevance_pass"] = False

            # Old columns
            record["Num_Significant_BC_Overlaps"] = 0
            record["Best_Overlap_Qvalue"] = np.nan
            record["Best_BC_Reference_Set"] = pd.NA
            record["Best_Overlap_Genes"] = pd.NA

        annot = _run_overlap_tests(
            pathway_genes, annot_in_bg, background_size,
            config.fdr_correction_method, config.overlap_pvalue_threshold,
            extract_metadata=False,  # Annotation sources don't need metadata
        )
        if annot is not None:
            record["annotation_hits"] = annot.get("sig_sets", annot["best_set"])
            record["Num_Annotation_Overlaps"] = annot["sig_count"]
            record["Best_Annotation_Set"] = annot["best_set"]
        else:
            record["annotation_hits"] = pd.NA
            record["Num_Annotation_Overlaps"] = 0
            record["Best_Annotation_Set"] = pd.NA

        results.append(record)

        # Log result with new format
        bc_hits = record.get("bc_relevance_hits", pd.NA)
        n_bc_hits = record["Num_Significant_BC_Overlaps"]
        n_annot_hits = record["Num_Annotation_Overlaps"]
        subtype = record.get("subtype_coverage", "")
        evidence = record.get("evidence_types", "")

        log_msg = f"  {pathway_name} — {n_bc_hits} BC overlaps"
        if n_bc_hits > 0 and subtype and not pd.isna(subtype):
            log_msg += f" (subtypes: {subtype}; evidence: {evidence})"
        log_msg += f", {n_annot_hits} annotation overlaps"
        log_msg += (
            f" | bc_score={record.get('bc_relevance_score', 0):.3f} "
            f"pass={record.get('bc_relevance_pass', False)}"
        )

        logger.info(log_msg)

    overlap_df = pd.DataFrame(results)
    pathway_df = pathway_df.merge(overlap_df, on="Pathway", how="inner")

    # ── v2 scoring (GSEA + topology + multiplicative penalty) ──
    engine = (config.bc_score_engine or "v1").strip().lower()
    if engine not in {"v1", "v2"}:
        logger.warning("Unknown bc_score_engine=%r; falling back to v1", config.bc_score_engine)
        engine = "v1"

    # Always preserve v1 score for audit continuity.
    pathway_df = pathway_df.copy()
    pathway_df["bc_score_v1"] = pd.to_numeric(pathway_df.get("bc_relevance_score", 0.0), errors="coerce").fillna(0.0)
    pathway_df["bc_score_engine"] = engine

    # Default empty v2 columns (filled only when we successfully run v2).
    for col, default in [
        ("bc_score_v2", 0.0),
        ("bc_stat_strength", 0.0),
        ("bc_context_penalty", float(config.bc_pen_floor)),
        ("bc_topology_multiplier", 1.0),
        ("bc_es", np.nan),
        ("bc_nes", np.nan),
        ("bc_gsea_pval", np.nan),
        ("bc_gsea_qval", np.nan),
        ("bc_leading_edge", pd.NA),
        ("bc_relevance_pass_v2", False),
    ]:
        if col not in pathway_df.columns:
            pathway_df[col] = default

    deltabeta_path = config.deltabeta_path
    if engine == "v2" and not deltabeta_path:
        logger.warning("bc_score_engine=v2 requested but no deltabeta_path provided; using v1 scoring only")
        engine = "v1"
        pathway_df["bc_score_engine"] = engine

    if engine == "v2" and deltabeta_path:
        try:
            deltabeta_df = read_probe_deltabeta(deltabeta_path)
            probe_tbl = build_probe_level_metric(
                deltabeta_df,
                probe_gene_map,
                config.context_weights,
                probe_context_path=config.probe_context_path,
            )
            gene_rnk = build_gene_ranking(probe_tbl, aggregation=config.probe_aggregation)
        except Exception as exc:
            logger.warning("v2 ranking metric build failed (%s); using v1 scoring only", exc)
            gene_rnk = pd.Series(dtype=float)

        if gene_rnk is not None and not gene_rnk.empty:
            gene_sets = {
                str(row.Pathway): [g.strip().upper() for g in str(row.Genes).split(",") if g.strip()]
                for _, row in pathway_df.iterrows()
                if isinstance(row.Genes, str) and row.Genes.strip()
            }
            try:
                gsea_df = run_gsea_step1(gene_rnk, gene_sets, config)
            except Exception as exc:
                logger.warning("GSEA prerank failed (%s); using v1 scoring only", exc)
                gsea_df = pd.DataFrame(columns=["Pathway"])

            if not gsea_df.empty and "Pathway" in gsea_df.columns:
                pathway_df = pathway_df.merge(gsea_df, on="Pathway", how="left", suffixes=("", "_gsea"))

                # Batched topology edge fetch over union of leading-edge genes.
                edge_pool: list[object] = []
                if bool(config.topo_enabled):
                    union_genes: set[str] = set()
                    for le in pathway_df["bc_leading_edge"].dropna().astype("string"):
                        # gseapy Lead_genes is ';'-separated
                        union_genes.update({g.strip().upper() for g in str(le).split(";") if g.strip()})
                    if union_genes:
                        try:
                            edge_pool = _fetch_pathway_edges(sorted(union_genes), config)
                        except Exception as exc:
                            logger.warning("Topology edge fetch failed (%s); continuing without topology", exc)
                            edge_pool = []

                # Compute v2 score per pathway.
                topo_alpha = float(config.topo_alpha)
                for idx, row in pathway_df.iterrows():
                    le = [
                        g.strip().upper()
                        for g in str(row.get("bc_leading_edge", "") or "").split(";")
                        if g.strip()
                    ]
                    if bool(config.topo_enabled) and edge_pool and le:
                        weights = compute_topology_weights(
                            pathway_genes=le,
                            edges=edge_pool,
                            metric=str(config.topo_metric),
                            use_signed=bool(config.topo_use_signed),
                        )
                        t_mult = pathway_topology_multiplier(weights, le, topo_alpha)
                    else:
                        t_mult = 1.0

                    gate_summary = {
                        "subtype_coverage": row.get("subtype_coverage"),
                        "evidence_types": row.get("evidence_types"),
                    }
                    annot_hits = int(row.get("Num_Annotation_Overlaps", 0) or 0)
                    v2 = compute_bc_relevance_v2(
                        gsea_row=row,
                        gate=gate_summary,
                        annotation_hits=annot_hits,
                        topology_multiplier=t_mult,
                        config=config,
                    )
                    for k, v in v2.items():
                        pathway_df.at[idx, k] = v
                    pathway_df.at[idx, "bc_topology_multiplier"] = float(t_mult)
                    pathway_df.at[idx, "bc_relevance_pass_v2"] = bool(
                        (v2["bc_stat_strength"] >= 0.10) and (v2["bc_context_penalty"] >= 0.10)
                    )

                pathway_df["bc_score_engine"] = "v2"
                pathway_df["bc_score_v2"] = pd.to_numeric(pathway_df["bc_score_v2"], errors="coerce").fillna(0.0)
                pathway_df["bc_stat_strength"] = pd.to_numeric(pathway_df["bc_stat_strength"], errors="coerce").fillna(0.0)
                pathway_df["bc_context_penalty"] = pd.to_numeric(pathway_df["bc_context_penalty"], errors="coerce").fillna(float(config.bc_pen_floor))
                pathway_df["bc_topology_multiplier"] = pd.to_numeric(pathway_df["bc_topology_multiplier"], errors="coerce").fillna(1.0)

                # Alias the headline score for downstream steps / exports.
                pathway_df["bc_relevance_score"] = pathway_df["bc_score_v2"]

    n_after = len(pathway_df)
    logger.info(
        "Step 1 complete — %d / %d pathways retained (only gene-less pathways removed)",
        n_after, n_before,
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
    cache = PubMedCache(Path(config.cache_dir))
    gene_records: list[dict[str, Any]] = []
    pathway_records: list[dict[str, Any]] = []

    for _, row in pathway_df.iterrows():
        pathway_name = row["Pathway"]
        genes_raw = row["Genes"]

        if not isinstance(genes_raw, str) or not genes_raw.strip():
            pathway_records.append({
                "Pathway": pathway_name,
                "Discovery_Score": np.nan,
                "Epigenetic_Gap_Ratio": np.nan,
                "Total_General_Citations": 0,
                "Total_Epigenetic_Citations": 0,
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
            "Discovery_Score": discovery_score,
            "Epigenetic_Gap_Ratio": gap_ratio,
            "Total_General_Citations": total_general,
            "Total_Epigenetic_Citations": total_epigenetic,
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
# Step 4 — Integration, ranking, export
# ═══════════════════════════════════════════════════════════════════════

# Primary columns in ranking CSV (see integrate_and_rank)
_LEAD_RANKING_COLUMNS = [
    "Final_Rank",
    "Pathway",
    "Pi_Score",
    "q_value",
    "bc_relevance_score",
    "Discovery_Score",
    "Genes",
]

_TAIL_COLUMN_ORDER = [
    "Mean_Absolute_Correlation",
    "Median_Absolute_Correlation",
    "Min_Pairwise_Correlation",
    "Num_Strong_Pairs",
    "Cohesion_Status",
    "Cohesion_Pvalue",
    "Epigenetic_Gap_Ratio",
    "Total_General_Citations",
    "Total_Epigenetic_Citations",
    "bc_relevance_pass",
    "bc_relevance_best_qval",
    "bc_relevance_best_k",
    "bc_relevance_best_set_size",
    "bc_relevance_pathway_genes_bg",
    "bc_relevance_hits",
    "subtype_coverage",
    "evidence_types",
    "annotation_hits",
    "Num_Significant_BC_Overlaps",
    "Best_Overlap_Qvalue",
    "Best_BC_Reference_Set",
    "Best_Overlap_Genes",
    "Num_Annotation_Overlaps",
    "Best_Annotation_Set",
    # v2 (multiplicative) BC scoring — appended (no reordering of legacy columns)
    "bc_score_v2",
    "bc_stat_strength",
    "bc_context_penalty",
    "bc_topology_multiplier",
    "bc_nes",
    "bc_es",
    "bc_gsea_pval",
    "bc_gsea_qval",
    "bc_leading_edge",
    "bc_score_engine",
    "bc_score_v1",
    "bc_relevance_pass_v2",
]


RANKING_MODES = ("pi", "q")


def integrate_and_rank(
    pathway_df: pd.DataFrame,
    ranking_mode: str = "pi",
    *,
    filter_by_qvalue: bool = True,
) -> pd.DataFrame:
    """Optionally filter on BC overlap q <= 0.05 and rank pathways.

    Parameters
    ----------
    ranking_mode : {"pi", "q"}, default "pi"
        ``"pi"`` (z-scores branch): sort by ``Pi_Score`` desc, then
        ``bc_relevance_score`` (or ``Discovery_Score``) desc.
        ``"q"`` (all-pathways branch): sort by ``q_value`` ascending (more
        significant first), then ``bc_relevance_score`` desc, then
        ``Discovery_Score`` desc. ``Pi_Score`` is preserved (NaN allowed) so
        the on-disk schema stays consistent across branches.
    filter_by_qvalue : bool, default True
        When True (the default used for the headline ranking outputs), drop
        pathways whose BC-overlap q-value exceeds 0.05. When False, every
        input pathway is kept so callers can emit an unfiltered ORA dump.
    """
    if ranking_mode not in RANKING_MODES:
        raise ValueError(
            f"ranking_mode must be one of {RANKING_MODES}, got {ranking_mode!r}"
        )

    qval_col = "bc_relevance_best_qval" if "bc_relevance_best_qval" in pathway_df.columns else "Best_Overlap_Qvalue"

    if filter_by_qvalue and qval_col in pathway_df.columns:
        n_before = len(pathway_df)
        pathway_df = pathway_df[
            pathway_df[qval_col].le(0.05)
        ].copy()
        logger.info(
            "Q-value filter: kept %d / %d pathways with %s <= 0.05",
            len(pathway_df), n_before, qval_col,
        )

    if "Pi_Score" not in pathway_df.columns:
        pathway_df = pathway_df.copy()
        pathway_df["Pi_Score"] = np.nan

    if "bc_relevance_best_qval" in pathway_df.columns:
        pathway_df = pathway_df.copy()
        pathway_df["q_value"] = pathway_df["bc_relevance_best_qval"]
    elif "Best_Overlap_Qvalue" in pathway_df.columns:
        pathway_df = pathway_df.copy()
        pathway_df["q_value"] = pathway_df["Best_Overlap_Qvalue"]
    else:
        pathway_df = pathway_df.copy()
        pathway_df["q_value"] = np.nan

    sort_cols: list[str] = []
    ascending: list[bool] = []
    if ranking_mode == "pi":
        if "Pi_Score" in pathway_df.columns:
            sort_cols.append("Pi_Score")
            ascending.append(False)
        if "bc_relevance_score" in pathway_df.columns:
            sort_cols.append("bc_relevance_score")
            ascending.append(False)
        elif "Discovery_Score" in pathway_df.columns:
            sort_cols.append("Discovery_Score")
            ascending.append(False)
    else:  # ranking_mode == "q"
        if "q_value" in pathway_df.columns:
            sort_cols.append("q_value")
            ascending.append(True)
        if "bc_relevance_score" in pathway_df.columns:
            sort_cols.append("bc_relevance_score")
            ascending.append(False)
        if "Discovery_Score" in pathway_df.columns:
            sort_cols.append("Discovery_Score")
            ascending.append(False)

    if sort_cols:
        pathway_df = pathway_df.sort_values(sort_cols, ascending=ascending)
        logger.info(
            "Rank sort order (%s): %s (asc=%s)",
            ranking_mode,
            ", ".join(sort_cols),
            ", ".join(str(a) for a in ascending),
        )

    pathway_df = pathway_df.reset_index(drop=True)
    pathway_df["Final_Rank"] = pathway_df.index + 1

    lead = [c for c in _LEAD_RANKING_COLUMNS if c in pathway_df.columns]
    tail_pref = [c for c in _TAIL_COLUMN_ORDER if c in pathway_df.columns]
    seen = set(lead)
    tail_pref = [c for c in tail_pref if c not in seen]
    seen.update(tail_pref)
    remaining = [c for c in pathway_df.columns if c not in seen]
    pathway_df = pathway_df[lead + tail_pref + remaining]

    return pathway_df


_DIRECTION_LABELS: tuple[tuple[str, str], ...] = (
    ("activated", "ACTIVATED"),
    ("inhibited", "INHIBITED"),
)


def split_by_direction(pathway_df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Split a ranking DataFrame by Pi_Score sign into activated / inhibited / neutral.

    Activated (Pi_Score > 0) preserves the input descending Pi_Score order so the
    strongest upregulated signal is at the top. Inhibited (Pi_Score < 0) is
    re-sorted by Pi_Score ascending so the strongest downregulated signal is at
    the top. Neutral covers exact zero / NaN Pi_Score (significant by p-value
    but non-directional).

    Each returned frame has Final_Rank re-numbered from 1.
    """
    if pathway_df.empty or "Pi_Score" not in pathway_df.columns:
        return {}

    pi = pd.to_numeric(pathway_df["Pi_Score"], errors="coerce")

    groups: dict[str, pd.DataFrame] = {
        "activated": pathway_df.loc[pi > 0].copy(),
        "inhibited": pathway_df.loc[pi < 0].copy(),
        "neutral": pathway_df.loc[(pi == 0) | pi.isna()].copy(),
    }

    if not groups["inhibited"].empty:
        sort_cols = ["Pi_Score"]
        ascending = [True]
        if "bc_relevance_score" in groups["inhibited"].columns:
            sort_cols.append("bc_relevance_score")
            ascending.append(False)
        groups["inhibited"] = groups["inhibited"].sort_values(sort_cols, ascending=ascending)

    out: dict[str, pd.DataFrame] = {}
    for label, sub in groups.items():
        if sub.empty:
            continue
        sub = sub.reset_index(drop=True)
        if "Final_Rank" in sub.columns:
            sub["Final_Rank"] = sub.index + 1
        out[label] = sub
    return out


def export_results(
    pathway_df: pd.DataFrame,
    config: PipelineConfig,
    source_label: str = "",
    *,
    output_basename: str = "pathway_discovery_ranking",
) -> None:
    """Write ranked pathways to CSV (combined + activated/inhibited splits).

    The combined CSV preserves all results in a single ranking. The split CSVs
    keep the same columns but separate pathways by Pi_Score direction so the
    biological interpretation stays clear: activated pathways represent
    upregulated signal (primary discovery focus) and inhibited pathways
    represent downregulated signal (distinct biological meaning). Neutral
    pathways (Pi_Score == 0 or NaN) are kept in the combined ranking only and
    are not split out into a separate CSV.

    Output filenames follow ``<output_basename>[_<source_label>][_<DIRECTION>].csv``.
    """
    out_dir = Path(config.results_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = f"_{source_label}" if source_label else ""

    ranking_path = out_dir / f"{output_basename}{suffix}.csv"
    pathway_df.to_csv(ranking_path, index=False)
    logger.info("Ranking CSV saved to %s", ranking_path)

    splits = split_by_direction(pathway_df)
    for label, token in _DIRECTION_LABELS:
        sub = splits.get(label)
        if sub is None or sub.empty:
            logger.info("  %s: 0 pathways (no split CSV written)", token)
            continue
        path = out_dir / f"{output_basename}{suffix}_{token}.csv"
        sub.to_csv(path, index=False)
        logger.info("  %s: %d pathways → %s", token, len(sub), path)

    logger.info("Top 5 pathways (combined):")
    for _, row in pathway_df.head(5).iterrows():
        pi = row.get("Pi_Score", "N/A")
        disc = row.get("Discovery_Score", "N/A")
        if isinstance(pi, float):
            pi = f"{pi:.4f}"
        if isinstance(disc, float):
            disc = f"{disc:.2f}"
        logger.info(
            "  #%d  %s  (Pi=%-10s  Discovery=%-8s)",
            row.get("Final_Rank", "?"), row["Pathway"], pi, disc,
        )

    activated = splits.get("activated")
    if activated is not None and not activated.empty:
        logger.info("Top 5 ACTIVATED pathways (Pi_Score > 0):")
        for _, row in activated.head(5).iterrows():
            pi = row.get("Pi_Score", "N/A")
            if isinstance(pi, float):
                pi = f"{pi:.4f}"
            logger.info(
                "  #%d  %s  (Pi=%s)",
                row.get("Final_Rank", "?"), row["Pathway"], pi,
            )

    inhibited = splits.get("inhibited")
    if inhibited is not None and not inhibited.empty:
        logger.info("Top 5 INHIBITED pathways (Pi_Score < 0):")
        for _, row in inhibited.head(5).iterrows():
            pi = row.get("Pi_Score", "N/A")
            if isinstance(pi, float):
                pi = f"{pi:.4f}"
            logger.info(
                "  #%d  %s  (Pi=%s)",
                row.get("Final_Rank", "?"), row["Pathway"], pi,
            )


# ═══════════════════════════════════════════════════════════════════════
# Orchestrator
# ═══════════════════════════════════════════════════════════════════════

def run_pipeline(
    pathway_df: pd.DataFrame,
    probe_gene_map: pd.DataFrame,
    config: PipelineConfig | None = None,
    beta_matrix: pd.DataFrame | None = None,
    source_label: str = "",
    *,
    ranking_mode: str = "pi",
    output_basename: str = "pathway_discovery_ranking",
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
        Probes × samples. May be Illumina **β** in ``[0, 1]`` or **Δβ** (signed
        differences); Step 3 uses correlations on these values. Non-finite
        ``inf`` values are rejected; ``NaN`` is allowed. If *None*, Step 3 is
        skipped.
    source_label : str, optional
        Label appended to output filenames (e.g. ``"paired"`` or ``"np"``).
    ranking_mode : {"pi", "q"}, default "pi"
        Final-stage ranking strategy. Use ``"pi"`` for the z-scores branch
        (Pi-based ordering) and ``"q"`` for the all-pathways branch (q-value
        based ordering).
    output_basename : str, default "pathway_discovery_ranking"
        Basename for the ranking CSVs (e.g. ``"discovery_pathways"`` produces
        ``discovery_pathways.csv`` plus ``discovery_pathways_<DIRECTION>.csv``).

    Returns
    -------
    DataFrame with all original columns plus enrichment, literature gap,
    (optionally co-methylation), and ranking columns.
    """
    if config is None:
        config = PipelineConfig()

    setup_logging()
    validate_inputs(pathway_df, beta_matrix, probe_gene_map)

    # Retune Step-2 gating default for v2 (bounded [0,1]) while preserving v1 legacy default.
    engine = (config.bc_score_engine or "v1").strip().lower()
    if engine == "v2" and float(config.bc_step2_min_score) == 2.5:
        config.bc_step2_min_score = 0.15

    logger.info("=" * 60)
    logger.info("Step 1 — Breast-cancer relevance filter")
    logger.info("=" * 60)
    pathway_df = compute_breast_cancer_relevance(pathway_df, probe_gene_map, config)

    eligible = pathway_df["bc_relevance_score"] > config.bc_step2_min_score
    n_kept = int(eligible.sum())
    logger.info(
        "Step 2 gating: kept %d/%d pathways with bc_relevance_score > %s",
        n_kept,
        len(pathway_df),
        config.bc_step2_min_score,
    )

    logger.info("=" * 60)
    logger.info("Step 2 — PubMed literature gap mining")
    logger.info("=" * 60)
    sub = pathway_df.loc[eligible].copy()
    gap_cols = [
        "Discovery_Score",
        "Epigenetic_Gap_Ratio",
        "Total_General_Citations",
        "Total_Epigenetic_Citations",
    ]
    if sub.empty:
        audit_df = pd.DataFrame(
            columns=[
                "Pathway",
                "Gene",
                "General_BC_Citations",
                "Epigenetic_BC_Citations",
            ]
        )
        for col in gap_cols:
            pathway_df[col] = np.nan
        logger.info("Step 2 — no eligible pathways; gap columns set to NaN")
    else:
        sub_scored, audit_df = compute_epigenetic_gap(sub, config)
        pathway_df = pathway_df.merge(
            sub_scored[["Pathway"] + gap_cols],
            on="Pathway",
            how="left",
        )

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

    out_dir = Path(config.results_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = f"_{source_label}" if source_label else ""

    # Unfiltered ORA dump: every input pathway with all computed columns.
    # This bypasses the bc_relevance_score gate (rows excluded from Step 2 keep
    # NaN gap columns) and the q <= 0.05 filter applied to the headline ranking.
    all_ranked = integrate_and_rank(
        pathway_df,
        ranking_mode=ranking_mode,
        filter_by_qvalue=False,
    )
    all_ora_path = out_dir / f"all_ora_pathways{suffix}.csv"
    all_ranked.to_csv(all_ora_path, index=False)
    logger.info(
        "All ORA pathways CSV (unfiltered, %d rows) saved to %s",
        len(all_ranked), all_ora_path,
    )

    all_gsea_path = out_dir / f"all_gsea_pathways{suffix}.csv"
    all_ranked.to_csv(all_gsea_path, index=False)
    logger.info(
        "All GSEA pathways CSV (unfiltered, %d rows) saved to %s",
        len(all_ranked), all_gsea_path,
    )

    pathway_df = integrate_and_rank(pathway_df, ranking_mode=ranking_mode)
    export_results(pathway_df, config, source_label, output_basename=output_basename)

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


def _load_real_inputs() -> dict[str, tuple[pd.DataFrame, pd.DataFrame]]:
    """Build per-source pathway DataFrames from IPA files and load probe-gene map."""
    from build_pathway_df import (
        IPA_SOURCES, GENE_REFERENCE_PATH, build_pathway_table, load_gene_reference,
    )

    input_dir = Path("input/post-filter-inputs")
    probe_gene_map = pd.read_csv(input_dir / "probe_gene_map.tsv", sep="\t")
    logger.info("Loaded %d probe-gene mappings", len(probe_gene_map))

    gene_ref = load_gene_reference(GENE_REFERENCE_PATH)

    datasets: dict[str, tuple[pd.DataFrame, pd.DataFrame]] = {}
    for label, filepath in IPA_SOURCES.items():
        pathway_df = build_pathway_table(filepath)
        pathway_df["Genes"] = pathway_df["Pathway"].map(lambda pw: gene_ref.get(pw, ""))

        has_genes = pathway_df["Genes"].str.len() > 0
        logger.info(
            "  %s: %d pathways (%d with gene lists, %d without)",
            label, len(pathway_df), has_genes.sum(), (~has_genes).sum(),
        )
        datasets[label] = (pathway_df, probe_gene_map)

    return datasets


if __name__ == "__main__":
    setup_logging()

    datasets = _load_real_inputs()
    config = PipelineConfig.from_env()

    for label, (pathway_df, probe_gene_map) in datasets.items():
        logger.info("=" * 60)
        logger.info("Running pipeline for: %s", label)
        logger.info("=" * 60)

        result = run_pipeline(pathway_df, probe_gene_map, config, source_label=label)

        print(f"\nFinal ranked table — {label} ({len(result)} pathways):")
        cols = ["Final_Rank", "Pathway", "Pi_Score"]
        if "Discovery_Score" in result.columns:
            cols.append("Discovery_Score")
        print(result[cols].to_string(index=False))
