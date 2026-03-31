#!/usr/bin/env python3
"""Create demo TCGA-BRCA gene sets for testing when downloads fail.

This creates biologically realistic gene sets based on known BC biology,
allowing you to test the refactor without downloading real TCGA data.
"""

import json
import logging
import sys
from datetime import datetime
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger(__name__)


def create_demo_gene_sets() -> dict[str, list[str]]:
    """Create demo gene sets based on known BC biology."""

    # Known BC-relevant genes from literature
    demo_gene_sets = {
        # Pan-cancer differential expression
        "TCGA_BRCA_DE_UP": [
            # Proliferation markers
            "MKI67", "TOP2A", "FOXM1", "CCNB1", "AURKA", "BIRC5", "UBE2C",
            "MELK", "CDC20", "CCNE1", "CENPF", "MYBL2", "BUB1", "TTK",
            # HER2 signaling
            "ERBB2", "GRB7", "PGAP3", "STARD3",
            # ER signaling (Luminal)
            "ESR1", "PGR", "GATA3", "FOXA1", "XBP1", "TFF1", "RERG",
            # Cell cycle
            "CDK1", "CDK2", "CDK4", "CDK6", "CCND1", "CCNA2",
            # DNA repair
            "BRCA1", "BRCA2", "RAD51", "CHEK1", "CHEK2",
            # Additional proliferation
            "PLK1", "CENPE", "NCAPG", "KIF20A", "PRC1", "ASPM",
        ],

        "TCGA_BRCA_DE_DOWN": [
            # Adipocyte markers (downregulated in tumor)
            "ADIPOQ", "LPL", "PLIN1", "CIDEC", "LEP", "FABP4",
            # Tumor suppressors
            "CDKN1A", "CDKN1B", "CDKN2A", "CDKN2B", "RB1",
            # Differentiation markers
            "KRT5", "KRT14", "KRT17",
            # Stromal markers
            "COL1A1", "COL1A2", "COL3A1", "VIM",
        ],

        # Luminal A (ER+, low proliferation)
        "TCGA_BRCA_LUMINAL_A_UP": [
            "ESR1", "PGR", "GATA3", "FOXA1", "XBP1", "TFF1", "RERG",
            "BCL2", "NAT1", "ERBB3", "ERBB4", "CA12", "STC2",
        ],

        "TCGA_BRCA_LUMINAL_A_DOWN": [
            "KRT5", "KRT14", "KRT17", "EGFR", "VIM",
        ],

        # Luminal B (ER+, high proliferation)
        "TCGA_BRCA_LUMINAL_B_UP": [
            "ESR1", "PGR", "GATA3", "FOXA1",  # ER markers
            "MKI67", "CCNB1", "AURKA", "TOP2A",  # Proliferation
            "ERBB2", "GRB7",  # HER2 (some Luminal B)
        ],

        "TCGA_BRCA_LUMINAL_B_DOWN": [
            "KRT5", "KRT14", "KRT17",
        ],

        # Basal-like (TNBC subtype)
        "TCGA_BRCA_BASAL_UP": [
            # Basal markers
            "KRT5", "KRT14", "KRT17", "KRT6B", "EGFR", "VIM",
            # Proliferation (high in Basal)
            "MKI67", "TOP2A", "FOXM1", "CCNB1", "AURKA",
            # p53 pathway (often mutated)
            "TP53", "CDKN2A", "MDM2",
            # DNA damage response
            "BRCA1", "RAD51", "CHEK1", "PARP1",
        ],

        "TCGA_BRCA_BASAL_DOWN": [
            # ER/PR (triple-negative)
            "ESR1", "PGR", "ERBB2",
            # Luminal markers
            "GATA3", "FOXA1", "XBP1",
        ],

        # HER2-enriched
        "TCGA_BRCA_HER2_UP": [
            # HER2 amplicon
            "ERBB2", "GRB7", "PGAP3", "STARD3", "TCAP", "PNMT", "PERLD1",
            # Proliferation
            "MKI67", "TOP2A", "CCNB1", "AURKA",
            # Often ER-negative
        ],

        "TCGA_BRCA_HER2_DOWN": [
            "ADIPOQ", "LPL", "PLIN1",
        ],

        # Recurrently mutated genes
        "TCGA_BRCA_RECURRENT_MUTATIONS": [
            # Most common BC driver mutations
            "PIK3CA",  # ~35% frequency
            "TP53",  # ~35%
            "CDH1",  # ~15% (lobular)
            "GATA3",  # ~13%
            "MAP3K1",  # ~10%
            "MAP2K4",  # ~7%
            "PTEN",  # ~7%
            "AKT1",  # ~4%
            "ERBB2",  # ~3%
            "ESR1",  # ~3%
            "NCOR1",  # ~3%
            "TBX3",  # ~3%
            "RUNX1",  # ~3%
            "CBFB",  # ~2%
            "SF3B1",  # ~2%
        ],
    }

    return demo_gene_sets


def write_gmt(gene_sets: dict[str, list[str]], output_dir: Path) -> None:
    """Write gene sets to GMT format."""
    output_dir.mkdir(parents=True, exist_ok=True)

    for set_name, genes in gene_sets.items():
        gmt_path = output_dir / f"{set_name}.gmt"
        with open(gmt_path, 'w') as f:
            line = f"{set_name}\t{set_name}\t" + "\t".join(genes) + "\n"
            f.write(line)
        logger.info("  Wrote %s (%d genes)", gmt_path.name, len(genes))


def main():
    """Create demo gene sets."""
    logger.info("=" * 70)
    logger.info("Creating Demo TCGA-BRCA Gene Sets")
    logger.info("=" * 70)
    logger.info("")
    logger.info("This creates demo gene sets based on known BC biology.")
    logger.info("Use this for testing when TCGA downloads fail.")
    logger.info("")
    logger.info("NOTE: These are NOT real TCGA-BRCA data, but are biologically")
    logger.info("realistic gene lists curated from BC literature.")
    logger.info("")

    proceed = input("Create demo gene sets? [y/N]: ")
    if proceed.lower() not in ['y', 'yes']:
        logger.info("Cancelled")
        return 1

    output_dir = Path("data/reference_gene_sets")

    # Create gene sets
    logger.info("Creating demo gene sets...")
    gene_sets = create_demo_gene_sets()

    # Write GMT files
    logger.info("Writing GMT files to %s...", output_dir)
    write_gmt(gene_sets, output_dir)

    # Create manifest
    manifest = {
        "version": "demo-1.0.0",
        "created_at": datetime.now().isoformat(),
        "tcga_brca_data_source": "DEMO_CURATED_FROM_LITERATURE",
        "note": "Demo gene sets for testing. NOT real TCGA data.",
        "gene_sets": {
            name: {
                "n_genes": len(genes),
                "source": "literature_curated",
            }
            for name, genes in gene_sets.items()
        },
    }

    manifest_path = output_dir / "manifest.json"
    with open(manifest_path, 'w') as f:
        json.dump(manifest, f, indent=2)

    logger.info("Wrote manifest to %s", manifest_path)

    logger.info("")
    logger.info("=" * 70)
    logger.info("Demo gene sets created successfully!")
    logger.info("=" * 70)
    logger.info("")
    logger.info("Gene sets created:")
    for name, genes in sorted(gene_sets.items()):
        logger.info("  %-50s  %3d genes", name, len(genes))

    logger.info("")
    logger.info("Files saved to: %s", output_dir)
    logger.info("")
    logger.info("Next steps:")
    logger.info("  1. Run validation:  python validation/validate_tcga_gene_sets.py")
    logger.info("  2. Test pipeline:   python src/pathway_discovery.py")
    logger.info("")
    logger.info("NOTE: For production use, download real TCGA data when possible.")
    logger.info("      See DOWNLOAD_DATA.md for manual download instructions.")
    logger.info("")

    return 0


if __name__ == "__main__":
    sys.exit(main())
