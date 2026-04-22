"""Validation script for TCGA-BRCA derived gene sets.

Checks that gene sets contain expected BC-relevant genes and validates
positive/negative controls for pathway enrichment.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import pandas as pd

# Add src to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from data_acquisition import build_tcga_brca_gene_sets

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger(__name__)


# Expected genes in various TCGA-BRCA gene sets
EXPECTED_BC_OVEREXPRESSED = {
    "ERBB2", "MKI67", "TOP2A", "FOXM1", "CCNB1", "AURKA", "BIRC5",
    "UBE2C", "MELK", "ESR1", "PGR", "FOXA1", "GATA3",
}

EXPECTED_BC_DOWNREGULATED = {
    "ADIPOQ", "LPL", "PLIN1", "CIDEC",  # Adipocyte genes (downregulated in tumor)
}

EXPECTED_RECURRENT_MUTATIONS = {
    "PIK3CA", "TP53", "CDH1", "GATA3", "MAP3K1", "MAP2K4",
    "PTEN", "AKT1", "ERBB2", "ESR1", "NCOR1", "TBX3",
}


def validate_gene_set_contents(gene_sets: dict[str, list[str]]) -> dict[str, bool]:
    """Validate that gene sets contain expected BC-relevant genes.

    Parameters
    ----------
    gene_sets : dict[str, list[str]]
        TCGA-BRCA derived gene sets

    Returns
    -------
    dict[str, bool]
        Validation results per check
    """
    results = {}

    logger.info("=" * 60)
    logger.info("Validating TCGA-BRCA gene set contents")
    logger.info("=" * 60)

    # Check 1: DE-related sets should contain known BC overexpressed genes
    #
    # NOTE: Many canonical BC markers are subtype-specific (e.g., ERBB2 for HER2,
    # ESR1/PGR/FOXA1/GATA3 for luminal). A strict "pan-cancer DE_UP contains all"
    # gate is brittle, so we check across pan + subtype UP sets.
    up_sets_union: set[str] = set()
    for key in [
        "TCGA_BRCA_DE_UP",
        "TCGA_BRCA_LUMINAL_A_UP",
        "TCGA_BRCA_LUMINAL_B_UP",
        "TCGA_BRCA_BASAL_UP",
        "TCGA_BRCA_HER2_UP",
    ]:
        if key in gene_sets:
            up_sets_union |= set(gene_sets[key])

    if up_sets_union:
        found = EXPECTED_BC_OVEREXPRESSED & up_sets_union
        n_found = len(found)
        n_expected = len(EXPECTED_BC_OVEREXPRESSED)

        logger.info("\n[Check 1] DE-related UP sets should contain known BC overexpressed genes")
        logger.info("  Expected genes: %s", ", ".join(sorted(EXPECTED_BC_OVEREXPRESSED)))
        logger.info("  Found: %d / %d (%s)", n_found, n_expected, ", ".join(sorted(found)))

        # Require a meaningful fraction but allow subtype-specificity.
        results["de_up_contains_expected"] = n_found >= n_expected * 0.4  # At least 40%
    else:
        logger.warning("  No DE-related UP gene sets found")
        results["de_up_contains_expected"] = False

    # Check 2: RECURRENT_MUTATIONS should contain known BC driver genes
    if "TCGA_BRCA_RECURRENT_MUTATIONS" in gene_sets:
        recurrent = set(gene_sets["TCGA_BRCA_RECURRENT_MUTATIONS"])
        found = EXPECTED_RECURRENT_MUTATIONS & recurrent
        n_found = len(found)
        n_expected = len(EXPECTED_RECURRENT_MUTATIONS)

        logger.info("\n[Check 2] TCGA_BRCA_RECURRENT_MUTATIONS should contain known BC drivers")
        logger.info("  Expected genes: %s", ", ".join(sorted(EXPECTED_RECURRENT_MUTATIONS)))
        logger.info("  Found: %d / %d (%s)", n_found, n_expected, ", ".join(sorted(found)))

        results["mutations_contain_expected"] = n_found >= n_expected * 0.5
    else:
        logger.warning("  TCGA_BRCA_RECURRENT_MUTATIONS not found in gene sets")
        results["mutations_contain_expected"] = False

    # Check 3: Gene set sizes are reasonable
    logger.info("\n[Check 3] Gene set sizes are reasonable")
    size_checks = {}

    for set_name, genes in gene_sets.items():
        n_genes = len(genes)
        logger.info("  %s: %d genes", set_name, n_genes)

        # DE sets should have 100-5000 genes
        if "_DE_" in set_name or "LUMINAL" in set_name or "BASAL" in set_name or "HER2" in set_name:
            size_checks[set_name] = 100 <= n_genes <= 5000

        # Mutation set size depends on whether we fetch all mutations or only drivers.
        # For the current pipeline, we expect a smaller driver-focused set.
        elif "MUTATION" in set_name:
            size_checks[set_name] = 5 <= n_genes <= 500

        # Methylation sets should have 100-3000 genes
        elif "METH" in set_name:
            size_checks[set_name] = 100 <= n_genes <= 3000

    all_sizes_ok = all(size_checks.values()) if size_checks else False
    results["gene_set_sizes_reasonable"] = all_sizes_ok
    logger.info("  Size checks passed: %d / %d", sum(size_checks.values()), len(size_checks))

    # Check 4: Subtype-specific sets exist
    logger.info("\n[Check 4] Subtype-specific gene sets exist")
    expected_subtypes = ["LUMINAL_A", "LUMINAL_B", "BASAL", "HER2"]
    found_subtypes = []

    for subtype in expected_subtypes:
        up_exists = any(subtype in name for name in gene_sets.keys() if "_UP" in name)
        down_exists = any(subtype in name for name in gene_sets.keys() if "_DOWN" in name)

        if up_exists and down_exists:
            found_subtypes.append(subtype)
            logger.info("  ✓ %s (UP and DOWN sets found)", subtype)
        else:
            logger.warning("  ✗ %s (missing UP or DOWN set)", subtype)

    results["subtype_sets_exist"] = len(found_subtypes) >= 3  # At least 3 of 4 subtypes

    # Summary
    logger.info("\n" + "=" * 60)
    logger.info("Validation Summary")
    logger.info("=" * 60)

    for check, passed in results.items():
        status = "✓ PASS" if passed else "✗ FAIL"
        logger.info("  %s  %s", status, check)

    all_passed = all(results.values())
    logger.info("\nOverall: %s", "✓ ALL CHECKS PASSED" if all_passed else "✗ SOME CHECKS FAILED")

    return results


def validate_positive_controls() -> None:
    """Document expected outcomes for positive control pathways.

    These pathways are well-established in BC biology and should score well
    in Step 1 enrichment tests.
    """
    logger.info("\n" + "=" * 60)
    logger.info("Positive Controls (should pass Step 1 gate)")
    logger.info("=" * 60)

    positive_controls = {
        "PI3K/AKT Signaling": [
            "PIK3CA (most frequently mutated gene in BC, ~35%)",
            "Should match: TCGA_BRCA_RECURRENT_MUTATIONS, TCGA_BRCA_DE_UP",
            "Expected evidence: expression, mutation",
        ],
        "Estrogen Receptor Signaling": [
            "ER+ is ~70% of BC cases",
            "Should match: TCGA_BRCA_DE_UP, TCGA_BRCA_LUMINAL_A_UP",
            "Expected evidence: expression",
            "Expected subtype: pan, luminal_a",
        ],
        "BRCA1/BRCA2 DNA Damage Response": [
            "Hereditary BC hallmark",
            "Should match: TCGA_BRCA_DE_UP (DNA repair genes)",
            "Expected evidence: expression",
        ],
        "p53 Signaling": [
            "TP53 mutations in >50% of TNBC",
            "Should match: TCGA_BRCA_RECURRENT_MUTATIONS, TCGA_BRCA_BASAL_UP",
            "Expected evidence: expression, mutation",
            "Expected subtype: basal, pan",
        ],
        "CDH1 / E-cadherin": [
            "CDH1 mutations in lobular BC (~15%)",
            "Should match: TCGA_BRCA_RECURRENT_MUTATIONS",
            "Expected evidence: mutation",
        ],
    }

    for pathway, expectations in positive_controls.items():
        logger.info("\n%s:", pathway)
        for expectation in expectations:
            logger.info("  - %s", expectation)


def validate_step1_bc_scoring_smoke() -> bool:
    """Sanity-check composite BC relevance score and strict pass logic."""
    from pathway_discovery import PipelineConfig, compute_bc_relevance_score_and_pass

    cfg = PipelineConfig()

    logger.info("\n" + "=" * 60)
    logger.info("Step 1 BC relevance score / pass smoke test")
    logger.info("=" * 60)

    positive = {
        "best_q": 1e-5,
        "best_k": 15,
        "sig_count": 3,
        "evidence_types": "expression,mutation",
        "subtype_coverage": "luminal_a,basal,pan",
    }
    s_pos, p_pos = compute_bc_relevance_score_and_pass(positive, cfg)
    if not p_pos or s_pos <= cfg.bc_step2_min_score:
        logger.error(
            "  Expected positive control to pass with score >= threshold; "
            "score=%.4f pass=%s",
            s_pos,
            p_pos,
        )
        return False
    logger.info("  Positive-style gate: score=%.4f pass=%s", s_pos, p_pos)

    checks = [
        (
            "high q should fail",
            {**positive, "best_q": 0.5},
        ),
        (
            "low overlap k should fail",
            {**positive, "best_k": 2},
        ),
        (
            "mutation-only evidence should fail (expression required)",
            {**positive, "evidence_types": "mutation"},
        ),
        (
            "zero significant overlaps should fail",
            {**positive, "sig_count": 0},
        ),
    ]
    for label, gate in checks:
        _, p = compute_bc_relevance_score_and_pass(gate, cfg)
        if p:
            logger.error("  %s — incorrectly passed", label)
            return False
        logger.info("  %s — correctly failed", label)

    strict = PipelineConfig(bc_require_mutation=True)
    mut_only = {**positive, "evidence_types": "expression"}
    _, p = compute_bc_relevance_score_and_pass(mut_only, strict)
    if p:
        logger.error("  bc_require_mutation: should fail without mutation evidence")
        return False
    logger.info("  bc_require_mutation gate — correctly failed without mutation")

    logger.info("  Step 1 BC scoring smoke test: PASS")
    return True


def validate_negative_controls() -> None:
    """Document expected outcomes for negative control pathways.

    These pathways should NOT pass the Step 1 gate (q > 0.05).
    """
    logger.info("\n" + "=" * 60)
    logger.info("Negative Controls (should NOT pass Step 1 gate)")
    logger.info("=" * 60)

    negative_controls = {
        "Neurodegenerative Disease Pathways": [
            "Alzheimer's disease",
            "Parkinson's disease",
            "Expected: No overlap with TCGA-BRCA gene sets",
        ],
        "Cardiac Ion Channel Pathways": [
            "Voltage-gated sodium/potassium channels",
            "Expected: No overlap with TCGA-BRCA gene sets",
        ],
        "Olfactory Receptor Signaling": [
            "Olfactory receptors (OR family)",
            "Expected: No overlap with TCGA-BRCA gene sets",
        ],
        "Male Reproductive System Pathways": [
            "Spermatogenesis, testis-specific genes",
            "Expected: No overlap with TCGA-BRCA gene sets",
        ],
    }

    for pathway, expectations in negative_controls.items():
        logger.info("\n%s:", pathway)
        for expectation in expectations:
            logger.info("  - %s", expectation)


def main():
    """Run validation suite for TCGA-BRCA gene sets."""
    logger.info("TCGA-BRCA Gene Set Validation Suite")
    logger.info("=" * 60)

    # Build or load gene sets
    logger.info("\nBuilding/loading TCGA-BRCA gene sets...")
    try:
        gene_sets = build_tcga_brca_gene_sets(
            cache_dir="data/tcga_brca",
            output_dir="data/reference_gene_sets",
            include_methylation=False,
            rebuild=False,
        )
    except Exception as e:
        logger.error("Failed to build gene sets: %s", e)
        logger.info("\nTo build gene sets, run:")
        logger.info("  python -c 'from src.data_acquisition import build_tcga_brca_gene_sets; "
                   "build_tcga_brca_gene_sets(rebuild=True)'")
        return 1

    if not gene_sets:
        logger.error("No gene sets were built")
        return 1

    logger.info("Loaded %d gene sets", len(gene_sets))

    # Run validation checks
    results = validate_gene_set_contents(gene_sets)
    results["step1_bc_scoring_smoke"] = validate_step1_bc_scoring_smoke()

    # Document positive/negative controls
    validate_positive_controls()
    validate_negative_controls()

    # Exit with status code
    all_passed = all(results.values())
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
