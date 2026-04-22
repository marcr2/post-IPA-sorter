"""Download and label breast cancer relevant pathways from MSigDB.

Uses gseapy to download pathway collections from MSigDB and labels
pathways as BC-relevant or not based on pathway names.
"""

from __future__ import annotations

import logging
from pathlib import Path

import gseapy

logger = logging.getLogger(__name__)


# MSigDB libraries and specific pathways to download
MSIGDB_BC_PATHWAYS = {
    "KEGG_2021_Human": [
        "Estrogen signaling pathway",
        "ErbB signaling pathway",
        "p53 signaling pathway",
        "PI3K-Akt signaling pathway",
        "MAPK signaling pathway",
        "Focal adhesion",
        "Cell cycle",
        "Apoptosis",
        "JAK-STAT signaling pathway",
        "TGF-beta signaling pathway",
        "Notch signaling pathway",
        "VEGF signaling pathway",
    ],
    "Reactome_2022": [
        "Estrogen-dependent gene expression",
        "ESR-mediated signaling",
        "Signaling by ERBB2",
        "Signaling by ERBB4",
        "PI3K/AKT Signaling in Cancer",
        "TP53 Regulates Transcription of DNA Repair Genes",
        "DNA Damage Response",
        "Homologous recombination repair",
        "G1/S Transition",
        "Mitotic G2-G2/M phases",
    ],
    "MSigDB_Hallmark_2020": [
        "Estrogen Response Early",
        "Estrogen Response Late",
        "Apoptosis",
        "p53 Pathway",
        "PI3K AKT MTOR Signaling",
        "Epithelial Mesenchymal Transition",
        "G2M Checkpoint",
        "E2F Targets",
        "MYC Targets V1",
        "MYC Targets V2",
        "Hypoxia",
        "Angiogenesis",
        "TGF Beta Signaling",
        "Notch Signaling",
    ]
}

# Keywords that indicate BC relevance
BC_KEYWORDS = [
    "estrogen", "breast", "brca", "erbb", "her2", "mammary",
    "esr1", "esr2", "pgr", "progesterone", "luminal", "basal",
    "triple negative", "tnbc"
]


def is_bc_relevant(pathway_name: str) -> bool:
    """Check if pathway name suggests BC relevance.

    Parameters
    ----------
    pathway_name : str
        Pathway name to check

    Returns
    -------
    bool
        True if pathway name contains BC-related keywords
    """
    name_lower = pathway_name.lower()
    return any(keyword in name_lower for keyword in BC_KEYWORDS)


def download_msigdb_pathways(
    libraries: list[str] | None = None,
    cache_dir: Path | str | None = None,
    organism: str = "Human",
    force_download: bool = False,
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Download BC-relevant pathways from MSigDB via gseapy.

    Parameters
    ----------
    libraries : list[str], optional
        MSigDB library names to download. If None, downloads default set.
    cache_dir : Path | str, optional
        Directory to cache downloaded pathways. If None, uses gseapy default.
    organism : str, default="Human"
        Organism name
    force_download : bool, default=False
        If True, re-download even if cached

    Returns
    -------
    pathways : dict[str, list[str]]
        Dict mapping pathway names to gene lists
    labels : dict[str, str]
        Dict mapping pathway names to labels ("bc_relevant" or "not_bc_relevant")
    """
    if libraries is None:
        libraries = list(MSIGDB_BC_PATHWAYS.keys())

    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        cache_dir.mkdir(parents=True, exist_ok=True)

    all_pathways = {}
    labels = {}

    for library in libraries:
        logger.info("Downloading MSigDB library: %s", library)

        try:
            # Download library using gseapy
            gene_sets = gseapy.get_library(name=library, organism=organism)

            logger.info("  Downloaded %d pathways from %s", len(gene_sets), library)

            # Filter to specific pathways if defined
            if library in MSIGDB_BC_PATHWAYS:
                target_pathways = MSIGDB_BC_PATHWAYS[library]
                # Try to match pathway names (case-insensitive, fuzzy match)
                for pathway_name, genes in gene_sets.items():
                    for target in target_pathways:
                        if target.lower() in pathway_name.lower():
                            prefixed_name = f"MSIGDB_{library}_{pathway_name}"
                            all_pathways[prefixed_name] = genes
                            labels[prefixed_name] = "bc_relevant"
                            logger.info("    ✓ %s (%d genes)", pathway_name, len(genes))
                            break
            else:
                # Add all pathways and label based on keywords
                for pathway_name, genes in gene_sets.items():
                    prefixed_name = f"MSIGDB_{library}_{pathway_name}"
                    all_pathways[prefixed_name] = genes

                    if is_bc_relevant(pathway_name):
                        labels[prefixed_name] = "bc_relevant"
                        logger.info("    ✓ %s (BC-relevant, %d genes)", pathway_name, len(genes))
                    else:
                        labels[prefixed_name] = "not_bc_relevant"
                        logger.info("    - %s (not BC-relevant, %d genes)", pathway_name, len(genes))

        except Exception as e:
            logger.warning("  Failed to download %s: %s", library, e)
            continue

    logger.info("Downloaded %d total pathways from MSigDB", len(all_pathways))
    bc_count = sum(1 for label in labels.values() if label == "bc_relevant")
    logger.info("  %d BC-relevant, %d not BC-relevant", bc_count, len(labels) - bc_count)

    return all_pathways, labels


def download_and_cache_pathways(
    output_dir: Path | str,
    libraries: list[str] | None = None,
) -> tuple[Path, Path, dict[str, str]]:
    """Download MSigDB pathways and cache as GMT files.

    Parameters
    ----------
    output_dir : Path | str
        Directory to save GMT files
    libraries : list[str], optional
        MSigDB libraries to download

    Returns
    -------
    bc_relevant_gmt : Path
        Path to BC-relevant pathways GMT file
    not_bc_relevant_gmt : Path
        Path to non-BC-relevant pathways GMT file
    labels : dict[str, str]
        Pathway labels
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Download pathways
    pathways, labels = download_msigdb_pathways(
        libraries=libraries,
        cache_dir=output_dir,
    )

    # Split into BC-relevant and not BC-relevant
    bc_relevant = {name: genes for name, genes in pathways.items()
                   if labels[name] == "bc_relevant"}
    not_bc_relevant = {name: genes for name, genes in pathways.items()
                       if labels[name] == "not_bc_relevant"}

    # Write GMT files
    from src.data_acquisition.utils import write_gmt

    bc_gmt_path = output_dir / "msigdb_bc_relevant.gmt"
    not_bc_gmt_path = output_dir / "msigdb_not_bc_relevant.gmt"

    write_gmt(bc_relevant, bc_gmt_path, description="BC-relevant MSigDB pathway")
    write_gmt(not_bc_relevant, not_bc_gmt_path, description="Non-BC-relevant MSigDB pathway")

    logger.info("Saved %d BC-relevant pathways to %s", len(bc_relevant), bc_gmt_path)
    logger.info("Saved %d non-BC-relevant pathways to %s", len(not_bc_relevant), not_bc_gmt_path)

    return bc_gmt_path, not_bc_gmt_path, labels
