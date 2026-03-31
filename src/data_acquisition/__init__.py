"""TCGA-BRCA data acquisition and gene-set derivation for pathway discovery pipeline."""

from .tcga_brca import (
    build_tcga_brca_gene_sets,
    download_tcga_brca_expression,
    download_tcga_brca_mutations,
    compute_de_genes,
    compute_recurrently_mutated_genes,
)

__all__ = [
    "build_tcga_brca_gene_sets",
    "download_tcga_brca_expression",
    "download_tcga_brca_mutations",
    "compute_de_genes",
    "compute_recurrently_mutated_genes",
]
