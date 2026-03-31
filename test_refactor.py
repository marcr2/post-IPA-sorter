#!/usr/bin/env python3
"""Test script for Step 1 refactor - builds gene sets and runs validation.

Usage:
    python test_refactor.py
"""

import logging
import sys
from pathlib import Path

# Add src to path
sys.path.insert(0, str(Path(__file__).parent / "src"))

from data_acquisition import build_tcga_brca_gene_sets

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger(__name__)


def main():
    """Build TCGA-BRCA gene sets."""
    logger.info("=" * 70)
    logger.info("Step 1 Refactor: Building TCGA-BRCA Gene Sets")
    logger.info("=" * 70)
    logger.info("")
    logger.info("This will:")
    logger.info("  1. Download TCGA-BRCA expression data from UCSC Xena (~50MB)")
    logger.info("  2. Download TCGA-BRCA mutations from cBioPortal (~10MB)")
    logger.info("  3. Compute differential expression (tumor vs. normal)")
    logger.info("  4. Compute subtype-specific DE (Luminal A/B, HER2, Basal)")
    logger.info("  5. Compute recurrently mutated genes")
    logger.info("  6. Save gene sets as .gmt files")
    logger.info("")
    logger.info("Total download size: ~60MB (without methylation)")
    logger.info("Estimated time: 5-15 minutes (depending on connection speed)")
    logger.info("")

    proceed = input("Proceed with download? [y/N]: ")
    if proceed.lower() not in ['y', 'yes']:
        logger.info("Cancelled by user")
        return 1

    try:
        gene_sets = build_tcga_brca_gene_sets(
            cache_dir="data/tcga_brca",
            output_dir="data/reference_gene_sets",
            include_methylation=False,  # Skip methylation (~2GB download)
            rebuild=True,  # Force fresh download
        )

        logger.info("")
        logger.info("=" * 70)
        logger.info("SUCCESS: Gene sets built successfully!")
        logger.info("=" * 70)
        logger.info("")
        logger.info("Gene sets created:")
        for set_name, genes in sorted(gene_sets.items()):
            logger.info("  %-50s  %5d genes", set_name, len(genes))

        logger.info("")
        logger.info("Files saved to: data/reference_gene_sets/")
        logger.info("")
        logger.info("Next steps:")
        logger.info("  1. Run validation:  python validation/validate_tcga_gene_sets.py")
        logger.info("  2. Test pipeline:   python src/pathway_discovery.py")
        logger.info("")

        return 0

    except Exception as e:
        logger.error("Failed to build gene sets: %s", e, exc_info=True)
        logger.info("")
        logger.info("Troubleshooting:")
        logger.info("  - Check internet connection")
        logger.info("  - UCSC Xena may be temporarily down - try again later")
        logger.info("  - Check firewall settings")
        logger.info("")
        return 1


if __name__ == "__main__":
    sys.exit(main())
