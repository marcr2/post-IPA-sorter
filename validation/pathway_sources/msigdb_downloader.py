"""Download and label breast cancer relevant pathways from MSigDB / Enrichr.

Historically this module used ``gseapy.get_library`` to fetch pathway
collections, but on gseapy 1.1.13 + Python 3.14 that call raises
``TypeError: a bytes-like object is required, not 'str'`` and the
exception was silently swallowed by the optimizer — yielding N=2 runs
and meaningless tunings.

This rewrite calls the Enrichr REST endpoint directly:

    https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=...

which is exactly what ``gseapy.get_library`` does internally, just
without the broken decoding step. The response is GMT-style text:

    <set_name>\t<description>\t<gene1>\t<gene2>\t...\n
"""

from __future__ import annotations

import logging
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

logger = logging.getLogger(__name__)


# Enrichr endpoint — same URL gseapy uses internally.
ENRICHR_LIBRARY_URL = (
    "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName={library}"
)
_REQUEST_TIMEOUT = 60  # seconds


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


def fetch_enrichr_library(library: str, timeout: float = _REQUEST_TIMEOUT) -> dict[str, list[str]]:
    """Fetch a single Enrichr / MSigDB library by name.

    Parameters
    ----------
    library : str
        Library name (e.g. ``"MSigDB_Hallmark_2020"``).
    timeout : float
        HTTP request timeout in seconds.

    Returns
    -------
    dict[str, list[str]]
        Mapping of pathway name → gene list.

    Raises
    ------
    RuntimeError
        If the HTTP request fails or returns an empty body.
    """
    url = ENRICHR_LIBRARY_URL.format(library=urllib.parse.quote(library, safe=""))
    logger.info("Fetching Enrichr library %s", library)
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            raw = resp.read()
    except urllib.error.URLError as exc:
        raise RuntimeError(
            f"Failed to fetch Enrichr library {library!r} from {url}: {exc}"
        ) from exc

    text = raw.decode("utf-8", errors="replace")
    if not text.strip():
        raise RuntimeError(f"Enrichr returned an empty body for library {library!r}")

    pathways: dict[str, list[str]] = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        set_name = parts[0]
        # Enrichr's GMT-style format is: name <TAB> description <TAB> gene1 <TAB> gene2 ...
        # The "description" column is often empty (just a leading TAB),
        # so we treat anything past parts[0] as candidate gene tokens
        # except the first one which is the description placeholder.
        # Enrichr commonly emits empty descriptions; treat all non-empty
        # tokens after the first as genes.
        candidate_genes = [g.strip() for g in parts[1:] if g.strip()]
        # Drop trailing comma-suffixed weights that some libraries embed
        # ("GENE,1.0") and keep only the symbol.
        genes = [g.split(",", 1)[0] for g in candidate_genes if g.split(",", 1)[0]]
        if not genes:
            continue
        pathways[set_name] = genes

    if not pathways:
        raise RuntimeError(
            f"Enrichr response for library {library!r} did not contain any "
            f"parseable gene sets (response length: {len(text)} bytes)."
        )

    return pathways


def download_msigdb_pathways(
    libraries: list[str] | None = None,
    cache_dir: Path | str | None = None,
    organism: str = "Human",
    force_download: bool = False,
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Download BC-relevant pathways from MSigDB / Enrichr.

    Parameters
    ----------
    libraries : list[str], optional
        MSigDB / Enrichr library names. If None, downloads default set.
    cache_dir : Path | str, optional
        Directory to cache downloaded pathways. Currently used only as
        a hint for the GMT-emitting wrapper.
    organism : str, default="Human"
        Kept for backward compatibility; ignored by the Enrichr endpoint
        (Enrichr exposes per-library naming, not a generic organism arg).
    force_download : bool, default=False
        Reserved for future caching support; currently always re-fetches.

    Returns
    -------
    pathways : dict[str, list[str]]
        Dict mapping pathway names to gene lists
    labels : dict[str, str]
        Dict mapping pathway names to ``"bc_relevant"`` or ``"not_bc_relevant"``
    """
    del organism, force_download  # currently unused by the REST path

    if libraries is None:
        libraries = list(MSIGDB_BC_PATHWAYS.keys())

    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        cache_dir.mkdir(parents=True, exist_ok=True)

    all_pathways: dict[str, list[str]] = {}
    labels: dict[str, str] = {}

    for library in libraries:
        try:
            gene_sets = fetch_enrichr_library(library)
        except Exception as e:
            logger.warning("  Failed to download %s: %s", library, e)
            continue

        logger.info("  Downloaded %d pathways from %s", len(gene_sets), library)

        if library in MSIGDB_BC_PATHWAYS:
            target_pathways = MSIGDB_BC_PATHWAYS[library]
            for pathway_name, genes in gene_sets.items():
                for target in target_pathways:
                    if target.lower() in pathway_name.lower():
                        prefixed_name = f"MSIGDB_{library}_{pathway_name}"
                        all_pathways[prefixed_name] = genes
                        labels[prefixed_name] = "bc_relevant"
                        logger.info("    ✓ %s (%d genes)", pathway_name, len(genes))
                        break
        else:
            for pathway_name, genes in gene_sets.items():
                prefixed_name = f"MSIGDB_{library}_{pathway_name}"
                all_pathways[prefixed_name] = genes

                if is_bc_relevant(pathway_name):
                    labels[prefixed_name] = "bc_relevant"
                    logger.info("    ✓ %s (BC-relevant, %d genes)", pathway_name, len(genes))
                else:
                    labels[prefixed_name] = "not_bc_relevant"
                    logger.info("    - %s (not BC-relevant, %d genes)", pathway_name, len(genes))

    logger.info("Downloaded %d total pathways from MSigDB / Enrichr", len(all_pathways))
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

    pathways, labels = download_msigdb_pathways(
        libraries=libraries,
        cache_dir=output_dir,
    )

    bc_relevant = {name: genes for name, genes in pathways.items()
                   if labels[name] == "bc_relevant"}
    not_bc_relevant = {name: genes for name, genes in pathways.items()
                       if labels[name] == "not_bc_relevant"}

    from src.data_acquisition.utils import write_gmt

    bc_gmt_path = output_dir / "msigdb_bc_relevant.gmt"
    not_bc_gmt_path = output_dir / "msigdb_not_bc_relevant.gmt"

    write_gmt(bc_relevant, bc_gmt_path, description="BC-relevant MSigDB pathway")
    write_gmt(not_bc_relevant, not_bc_gmt_path, description="Non-BC-relevant MSigDB pathway")

    logger.info("Saved %d BC-relevant pathways to %s", len(bc_relevant), bc_gmt_path)
    logger.info("Saved %d non-BC-relevant pathways to %s", len(not_bc_relevant), not_bc_gmt_path)

    return bc_gmt_path, not_bc_gmt_path, labels
