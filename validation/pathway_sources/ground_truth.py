"""Curated positive and negative control pathways for backtesting.

Positive controls are known breast cancer pathways that should score highly.
Negative controls are pathways unrelated to breast cancer that should score low.
"""

from __future__ import annotations


def get_positive_controls() -> dict[str, list[str]]:
    """Return curated positive control pathways (known BC pathways).

    These pathways are strongly associated with breast cancer based on
    well-established literature and should pass BC relevance scoring.

    Returns
    -------
    dict[str, list[str]]
        Dict mapping pathway names to gene lists
    """
    return {
        # KEGG pathway: Breast cancer (hsa05224)
        "KEGG_BREAST_CANCER_HSA05224": [
            # Growth factor receptors
            "EGFR", "ERBB2", "FGFR1", "IGF1R",
            # RAS/RAF/MAPK signaling
            "HRAS", "KRAS", "NRAS", "BRAF", "RAF1", "MAP2K1", "MAP2K2",
            "MAPK1", "MAPK3", "GRB2", "SOS1", "SHC1",
            # PI3K/AKT signaling
            "PIK3CA", "PIK3CB", "PIK3R1", "AKT1", "AKT2", "AKT3",
            "PTEN", "MTOR", "RPS6KB1",
            # Wnt/β-catenin signaling
            "WNT1", "WNT2", "WNT3", "WNT5A", "FZD7", "APC", "AXIN1",
            "GSK3B", "CTNNB1", "TCF7", "LEF1", "LRP6",
            # Notch signaling
            "NOTCH1", "NOTCH2", "NOTCH3", "JAG1", "DLL1", "HES1", "HEY1",
            # Cell cycle
            "CCND1", "CDK4", "CDK6", "CDKN1A", "RB1", "E2F1", "E2F2",
            # Hormone receptors
            "ESR1", "ESR2", "PGR",
            # Transcription/DNA repair
            "TP53", "BRCA1", "BRCA2", "MYC", "FOS", "JUN",
            # Apoptosis
            "BAX", "BAK1",
            # DNA damage response
            "GADD45A", "GADD45B"
        ],
    }


def get_negative_controls() -> dict[str, list[str]]:
    """Return curated negative control pathways (non-BC pathways).

    These pathways are unrelated to breast cancer and should fail
    BC relevance scoring.

    Returns
    -------
    dict[str, list[str]]
        Dict mapping pathway names to gene lists
    """
    return {
        # KEGG pathway: Prostate cancer (map05215)
        "KEGG_PROSTATE_CANCER_MAP05215": [
            "GSTP1", "NKX3-1", "PTEN", "CDKN1B", "AR",
            "ERG", "TMPRSS2", "ETV5", "SLC45A3", "ZEB1", "ZEB2",
            "TP53", "HOXB13", "SPINK1"
        ],
    }


def get_all_ground_truth_pathways() -> tuple[dict[str, list[str]], dict[str, str]]:
    """Get all ground truth pathways with labels.

    Returns
    -------
    pathways : dict[str, list[str]]
        All pathways (positive + negative controls)
    labels : dict[str, str]
        Pathway name -> label ("positive" or "negative")
    """
    positive = get_positive_controls()
    negative = get_negative_controls()

    pathways = {**positive, **negative}
    labels = {
        **{name: "positive" for name in positive},
        **{name: "negative" for name in negative}
    }

    return pathways, labels
