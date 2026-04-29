"""Curated positive and negative control pathways for backtesting.

Positive controls are known breast cancer pathways that should score highly.
Negative controls are pathways unrelated to breast cancer that should score low.

The full panel below (8 positives + 12 negatives) is the rigorously curated
20-pathway control set used to investigate ``bc_relevance_score`` thresholds.
The ``legacy`` helpers expose the original 1-positive / 1-negative pair for
backward compatibility with older backtests.
"""

from __future__ import annotations


# ─────────────────────────────────────────────────────────────────────
# Expanded 20-pathway control panel (canonical)
# ─────────────────────────────────────────────────────────────────────
#
# Positive controls — pathways with strong, well-established breast-cancer
# relevance (KEGG, hallmark estrogen / ERBB2, BRCA signaling, etc.).
_POSITIVE_CONTROLS: dict[str, list[str]] = {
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
        # Apoptosis / DNA damage
        "BAX", "BAK1", "GADD45A", "GADD45B",
    ],
    "HALLMARK_ESTROGEN_RESPONSE_EARLY": [
        "ABAT", "ABCA3", "ABHD2", "ABLIM1", "ADCY1", "ADCY9", "AFF1",
        "AGR2", "AGR3", "AKAP1", "ANXA9", "AR", "AREG", "ASB13", "BAG1",
        "CA12", "CALB2", "CCND1", "CD44", "CDH1", "CISH", "CLDN7", "DLC1",
        "EGR3", "ELF1", "ELF3", "ELOVL2", "ESR1", "FKBP4", "FOS", "FOXC1",
        "GATA3", "GREB1", "IGFBP4", "KRT19", "MYC", "NRIP1", "PGR",
        "PMAIP1", "PRSS23", "SLC1A4", "SLC22A5", "TFAP2C", "TFF1", "TFF3",
        "TPD52L1", "TPM1", "TPM2", "XBP1",
    ],
    "HALLMARK_ESTROGEN_RESPONSE_LATE": [
        "ABAT", "ABCA3", "ADCY1", "AFF1", "AGR2", "ANXA9", "AR", "AREG",
        "ASS1", "BCL2", "CA12", "CCND1", "CD44", "CDH1", "CELSR2", "CISH",
        "CLDN7", "CYP4F11", "DCXR", "DLC1", "EFNA3", "EGR3", "ELOVL2",
        "ESR1", "ESRP2", "FAM102A", "FAM134B", "FASN", "FCMR", "FKBP4",
        "FLNB", "FOS", "GFRA1", "GREB1", "IGFBP4", "KCNK15", "KIF20A",
        "KRT13", "KRT15", "KRT19", "MAPT", "MYB", "MYBL2", "MYC", "NPY1R",
        "NRIP1", "PDZK1", "PGR", "PMAIP1", "PRLR", "PRSS23", "RET",
        "SLC1A4", "SLC1A5", "SLC22A5", "SLC7A2", "TFF1", "TFF3", "TIPARP",
        "TPBG", "TPD52L1", "XBP1",
    ],
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING": [
        "ACTR2", "ACTR3", "ADCY2", "AKT1", "AKT1S1", "AP2M1", "ARF1",
        "ARHGDIA", "ARPC3", "ATF1", "CAB39", "CDK1", "CDK2", "CDK4",
        "CDKN1A", "CDKN1B", "CLTC", "CSNK2B", "CXCR4", "DAPP1", "DDIT3",
        "DUSP3", "ECSIT", "EGFR", "EIF4E", "FASLG", "FGF17", "FGF22",
        "GNGT1", "GRB2", "GSK3B", "HRAS", "HSP90B1", "IL2RG", "IL4",
        "IRAK4", "ITPR2", "LCK", "MAP2K3", "MAP2K6", "MAPK1", "MAPK3",
        "MAPK8", "MAPK9", "MAPKAP1", "MKNK2", "MTOR", "MYD88", "NCK1",
        "NFKBIB", "NGF", "NRAS", "PAK4", "PDK1", "PFN1", "PIK3R3", "PIN1",
        "PITX2", "PLA2G12A", "PLCB1", "PLCG1", "PPP2R1A", "PRKAA2",
        "PRKAR2A", "PRKCB", "PTEN", "PTPN11", "RAC1", "RAF1", "RALB",
        "RIPK1", "RIT1", "RPS6KA1", "RPS6KA3", "RPTOR", "SFN", "SLA",
        "SLC2A1", "SMAD2", "SQSTM1", "STAT2", "TBK1", "TCL1A", "THEM4",
        "TIAM1", "TNFRSF1A", "TRAF2", "TRIB3", "TRIP10", "TSC2", "UBE2D3",
        "UBE2N", "VAV3", "YWHAB", "YWHAE",
    ],
    "HALLMARK_P53_PATHWAY": [
        "ABAT", "ABCC5", "ACVR1B", "ADA", "AEN", "ALDH4A1", "ANG",
        "APAF1", "APP", "ATF3", "ATP6V1D", "BAX", "BCL2L1", "BLCAP",
        "BMP2", "BTG1", "BTG2", "CASP1", "CASP4", "CASP6", "CCND2",
        "CCND3", "CCNG1", "CCNK", "CD81", "CD82", "CDKN1A", "CDKN2A",
        "CDKN2AIP", "CDKN2B", "CGREF1", "CMBL", "CSRNP2", "CTSD", "CTSF",
        "CYFIP2", "DCXR", "DDB2", "DDIT3", "DDIT4", "DEF6", "DGKA", "DKK1",
        "DRAM1", "EPHA2", "EPS8L2", "ERCC5", "FAS", "FBXO22", "FDXR",
        "FOS", "FOXO3", "GADD45A", "GADD45B", "GLS2", "GM2A", "H1-0",
        "HBEGF", "HDAC3", "HEXIM1", "HINT1", "HMOX1", "HRAS", "IER3",
        "IER5", "IFI30", "IL1A", "INHBB", "IRAK1", "ISCU", "ITGB4",
        "JAG2", "JUN", "KIF13B", "KRT17", "LIF", "LRMP", "MAPKAPK3",
        "MDM2", "MGMT", "MKNK2", "MXD1", "MXD4", "NDRG1", "NHLH2",
        "NINJ1", "NOL8", "NOTCH1", "NUDT15", "NUDT19", "NUPR1", "OSGIN1",
        "PCNA", "PDGFA", "PERP", "PHLDA3", "PITPNC1", "PLK2", "PMAIP1",
        "POLH", "PPM1D", "PPP1R15A", "PRKAB1", "PRMT2", "PSRC1", "PTPN14",
        "PTPRE", "PVT1", "RAP2B", "RB1", "RCHY1", "RGS16", "RHBDF2",
        "RPS27L", "RRAD", "RRM2B", "S100A10", "S100A4", "SAT1", "SCO2",
        "SDC1", "SEC61A2", "SERPINB5", "SERTAD3", "SESN1", "SESN2",
        "SLC19A2", "SLC35D1", "SLC3A2", "SLC7A11", "SOCS1", "SP1",
        "STEAP3", "STOM", "TAP1", "TCHP", "TGFA", "TGFB1", "TIGAR",
        "TM4SF1", "TNFRSF10B", "TNFRSF10C", "TOB1", "TP53I3", "TPRKB",
        "TRAFD1", "TRIAP1", "TRIB3", "TSC22D2", "TSPYL2", "TXNIP", "UPP1",
        "VAMP8", "VDR", "WWP1", "XPC", "ZBTB16", "ZFP36L1", "ZMAT3",
        "ZNF365",
    ],
    "REACTOME_ESR_MEDIATED_SIGNALING": [
        "ESR1", "ESR2", "PGR", "AR", "GREB1", "TFF1", "MYC", "CCND1",
        "BCL2", "FOXA1", "GATA3", "EP300", "SP1", "JUN", "FOS",
        "NCOA1", "NCOA2", "NCOA3", "NRIP1", "PIK3CA", "AKT1", "MTOR",
        "MAPK1", "MAPK3", "BRCA1", "ERBB2", "RPS6KB1",
    ],
    "REACTOME_SIGNALING_BY_ERBB2": [
        "ERBB2", "ERBB3", "EGFR", "GRB2", "SHC1", "SOS1", "PIK3CA",
        "PIK3R1", "AKT1", "MAPK1", "MAPK3", "MAP2K1", "MAP2K2", "BRAF",
        "RAF1", "HRAS", "KRAS", "PTK2", "SRC", "STAT3", "STAT5A",
        "MYC", "CCND1", "BAD", "BCL2L11", "CDKN1A", "CDKN1B",
    ],
    "BRCA1_BRCA2_DNA_DAMAGE_RESPONSE": [
        "BRCA1", "BRCA2", "RAD51", "RAD51AP1", "RAD51B", "RAD51C",
        "RAD51D", "RAD52", "RAD54B", "RAD54L", "ATM", "ATR", "CHEK1",
        "CHEK2", "TP53", "PALB2", "FANCD2", "BARD1", "BRIP1", "MRE11",
        "NBN", "RBBP8", "FANCM", "BLM",
    ],
}

# Negative controls — pathways from non-breast cancers, non-cancer
# tissue-specific signaling, and clearly unrelated biology.
_NEGATIVE_CONTROLS: dict[str, list[str]] = {
    "KEGG_PROSTATE_CANCER_MAP05215": [
        "GSTP1", "NKX3-1", "PTEN", "CDKN1B", "AR",
        "ERG", "TMPRSS2", "ETV5", "SLC45A3", "ZEB1", "ZEB2",
        "TP53", "HOXB13", "SPINK1",
    ],
    "KEGG_HEPATOCELLULAR_CARCINOMA": [
        "TERT", "CTNNB1", "AXIN1", "APC", "TP53", "ARID1A", "ARID2",
        "BAP1", "RPS6KA3", "KEAP1", "NFE2L2", "ALB", "CDKN2A", "RB1",
        "MET", "IGF2", "JAK1", "STAT3", "SMAD2", "SMAD4",
    ],
    "KEGG_GLIOMA_MAP05214": [
        "EGFR", "PDGFRA", "PIK3CA", "PIK3R1", "PTEN", "TP53", "MDM2",
        "CDK4", "CDK6", "RB1", "CDKN2A", "CDKN2B", "NF1", "IDH1", "IDH2",
        "ATRX", "TERT", "MGMT",
    ],
    "KEGG_PANCREATIC_CANCER_HSA05212": [
        "KRAS", "TP53", "CDKN2A", "SMAD4", "BRCA2", "PALB2", "STK11",
        "MLH1", "MSH2", "ATM", "TGFB1", "TGFBR1", "TGFBR2",
        "RAF1", "MAPK1", "MAPK3",
    ],
    "KEGG_RENAL_CELL_CARCINOMA": [
        "VHL", "HIF1A", "HIF2A", "EPAS1", "VEGFA", "VEGFB", "VEGFC",
        "FLT1", "KDR", "PDGFB", "MET", "TFE3", "TFEB", "PBRM1", "BAP1",
        "SETD2", "MTOR", "PIK3CA",
    ],
    "ALZHEIMERS_DISEASE_PATHWAY": [
        "APP", "PSEN1", "PSEN2", "APOE", "TREM2", "MAPT", "BACE1",
        "BACE2", "APBB1", "APBB2", "ADAM10", "ADAM17", "NCSTN", "APH1A",
        "APH1B", "PEN2", "BIN1", "CR1", "CLU", "PICALM", "MS4A4E",
        "CD33", "ABCA7", "EPHA1",
    ],
    "PARKINSONS_DISEASE_PATHWAY": [
        "SNCA", "PARK7", "LRRK2", "PINK1", "PRKN", "VPS35", "DJ1",
        "ATP13A2", "GBA", "MAPT", "DNAJC6", "FBXO7", "SYNJ1", "PLA2G6",
        "DCTN1", "EIF4G1", "GIGYF2", "HTRA2",
    ],
    "MUSCLE_CONTRACTION_KEGG_HSA04260": [
        "ACTC1", "ACTN2", "MYH6", "MYH7", "MYL2", "MYL3", "MYL4",
        "MYBPC3", "TPM1", "TPM2", "TNNI3", "TNNT2", "TNNC1", "TTN",
        "DMD", "DES", "VIM", "CACNA1C", "CACNA1D", "RYR2",
    ],
    "TASTE_TRANSDUCTION_HSA04742": [
        "TAS1R1", "TAS1R2", "TAS1R3", "TAS2R1", "TAS2R3", "TAS2R4",
        "TAS2R5", "TAS2R7", "TAS2R8", "GNAT3", "PLCB2", "TRPM5",
        "ITPR3", "PKD2L1", "PKD1L3", "GUCY1A2", "GUCY1B2",
    ],
    "OLFACTORY_TRANSDUCTION": [
        "OR1A1", "OR1A2", "OR2A1", "OR2A2", "OR2B6", "OR2L13", "OR4D1",
        "OR4N4", "OR5A1", "OR5K1", "OR6B2", "OR7E24", "GNAL", "ADCY3",
        "PDE1C", "CNGA2", "CNGA4", "CNGB1",
    ],
    "RANDOM_NEGATIVE_GENESET_A": [
        "HBA1", "HBA2", "HBB", "HBE1", "HBG1", "HBG2", "MB", "TF",
        "ALB", "TTR", "ORM1", "AFP", "RBP4", "TFRC",
    ],
    "RANDOM_NEGATIVE_GENESET_B": [
        "RHO", "OPN1LW", "OPN1MW", "OPN1SW", "GUCA1A", "PDE6A", "PDE6B",
        "RPE65", "ABCA4", "RP1", "USH2A", "CNGA1", "CNGB1", "RDH8",
        "RDH12", "GNAT1", "GNAT2",
    ],
}

# Legacy 1+1 pair — kept as a backwards-compatible subset for older
# backtests that hard-coded these names.
_LEGACY_POSITIVE_NAMES = ("KEGG_BREAST_CANCER_HSA05224",)
_LEGACY_NEGATIVE_NAMES = ("KEGG_PROSTATE_CANCER_MAP05215",)


def get_positive_controls() -> dict[str, list[str]]:
    """Return curated positive control pathways (known BC pathways).

    Returns
    -------
    dict[str, list[str]]
        Dict mapping pathway names to gene lists. Includes the full
        8-pathway expanded panel (KEGG, Hallmark, Reactome, BRCA-DDR).
    """
    return {name: list(genes) for name, genes in _POSITIVE_CONTROLS.items()}


def get_negative_controls() -> dict[str, list[str]]:
    """Return curated negative control pathways (non-BC pathways).

    Returns
    -------
    dict[str, list[str]]
        Dict mapping pathway names to gene lists. Includes the full
        12-pathway expanded panel (other cancers, neurodegeneration,
        unrelated tissue biology).
    """
    return {name: list(genes) for name, genes in _NEGATIVE_CONTROLS.items()}


def get_legacy_positive_controls() -> dict[str, list[str]]:
    """Return the original 1-pathway positive subset for backward compat."""
    return {n: list(_POSITIVE_CONTROLS[n]) for n in _LEGACY_POSITIVE_NAMES}


def get_legacy_negative_controls() -> dict[str, list[str]]:
    """Return the original 1-pathway negative subset for backward compat."""
    return {n: list(_NEGATIVE_CONTROLS[n]) for n in _LEGACY_NEGATIVE_NAMES}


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
