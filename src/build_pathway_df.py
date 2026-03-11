"""Build pathway_df.tsv and update probe_gene_map.tsv for the discovery pipeline.

Reads the two IPA CSV exports, finds overlapping pathways that pass the
significance filters, computes Pi_Score, looks up gene lists from public
pathway databases via gseapy, and converts Entrez IDs to HGNC symbols.

Outputs
-------
    input/post-filter-inputs/pathway_df.tsv
    input/post-filter-inputs/probe_gene_map.tsv   (updated with HGNC symbols)
"""

from __future__ import annotations

import logging
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import gseapy
import numpy as np
import pandas as pd
from Bio import Entrez
from dotenv import load_dotenv
import os

load_dotenv()

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger(__name__)

# ── IPA data paths ──────────────────────────────────────────────────
IPA_FILES = {
    "ny_np_strict": "input/dmp_data_IPA/dmp_ny_np_strict.csv",
    "ny_paired_strict": "input/dmp_data_IPA/dmp_ny_paired_strict.csv",
}

OUTPUT_DIR = Path("input/post-filter-inputs")
P_THRESHOLD = 0.05
Z_THRESHOLD = 1.5

PATHWAY_LIBRARIES = [
    "KEGG_2021_Human",
    "Reactome_2022",
    "Reactome_Pathways_2024",
    "WikiPathway_2023_Human",
    "WikiPathways_2024_Human",
    "BioPlanet_2019",
    "BioCarta_2016",
    "NCI-Nature_2016",
    "Elsevier_Pathway_Collection",
    "Panther_2016",
    "MSigDB_Hallmark_2020",
    "HumanCyc_2016",
    "GO_Biological_Process_2023",
]


# ═══════════════════════════════════════════════════════════════════════
# 1. Load IPA data, filter, find overlap, compute Pi_Score
# ═══════════════════════════════════════════════════════════════════════

def load_and_filter_ipa(filepath: str) -> pd.DataFrame:
    """Read an IPA CSV, keep rows passing p < 0.05 and |z| > 1.5."""
    df = pd.read_csv(filepath)
    df["P-value"] = pd.to_numeric(df["P-value"], errors="coerce")
    df["Activation z-score"] = pd.to_numeric(
        df["Activation z-score"].replace("- -", pd.NA), errors="coerce",
    )
    df = df.dropna(subset=["P-value", "Activation z-score"])
    df = df[(df["P-value"] < P_THRESHOLD) & (df["Activation z-score"].abs() > Z_THRESHOLD)]
    return df


def build_overlap_with_pi(ipa_files: dict[str, str]) -> pd.DataFrame:
    """Find overlapping pathways and compute Pi_Score.

    For pathways in both datasets, picks the row with higher |z|
    (ties broken by lower p), matching filter_initial.py's logic.
    """
    frames: dict[str, pd.DataFrame] = {}
    pathway_sets: dict[str, set[str]] = {}

    for label, path in ipa_files.items():
        df = load_and_filter_ipa(path)
        frames[label] = df
        pathway_sets[label] = set(df["Pathway"].str.strip())
        logger.info("  %s: %d pathways pass filters", label, len(pathway_sets[label]))

    overlap = set.intersection(*pathway_sets.values())
    logger.info("Overlap: %d pathways", len(overlap))

    combined = pd.concat(frames.values(), ignore_index=True)
    combined = combined[combined["Pathway"].str.strip().isin(overlap)].copy()
    combined["Pathway"] = combined["Pathway"].str.strip()

    best: dict[str, dict[str, Any]] = {}
    for _, row in combined.iterrows():
        name = row["Pathway"]
        z = abs(row["Activation z-score"])
        p = row["P-value"]
        if name not in best or z > abs(best[name]["z"]) or (
            z == abs(best[name]["z"]) and p < best[name]["p"]
        ):
            best[name] = {"z": row["Activation z-score"], "p": p}

    records = []
    for pathway, vals in sorted(best.items()):
        z, p = vals["z"], vals["p"]
        pi_score = -np.log10(p) * z
        records.append({"Pathway": pathway, "Pi_Score": round(pi_score, 4)})

    return pd.DataFrame(records)


# ═══════════════════════════════════════════════════════════════════════
# 2. Download pathway gene-set libraries and build lookup
# ═══════════════════════════════════════════════════════════════════════

def _normalize(name: str) -> str:
    """Lowercase, strip parenthetical tags, remove filler words."""
    name = re.sub(r"\s*\(Enhanced\)", "", name, flags=re.IGNORECASE)
    name = name.lower().strip()
    name = re.sub(r"[^a-z0-9 /\-]", " ", name)
    name = re.sub(r"\s+", " ", name).strip()
    return name


def _tokenize(name: str) -> set[str]:
    stop = {"signaling", "pathway", "in", "of", "the", "and", "by", "via"}
    tokens = set(re.split(r"[\s/\-]+", _normalize(name)))
    return tokens - stop


def download_gene_set_libraries(
    library_names: list[str],
) -> dict[str, dict[str, set[str]]]:
    """Download pathway libraries from Enrichr via gseapy."""
    libraries: dict[str, dict[str, set[str]]] = {}
    for lib_name in library_names:
        try:
            lib = gseapy.get_library(name=lib_name, organism="Human")
            libraries[lib_name] = {name: set(genes) for name, genes in lib.items()}
            logger.info("  Loaded %s: %d gene sets", lib_name, len(lib))
        except Exception:
            logger.warning("  Could not load %s — skipping", lib_name)
    return libraries


def build_name_index(
    libraries: dict[str, dict[str, set[str]]],
) -> list[tuple[str, str, set[str], set[str]]]:
    """Build a flat list of (lib, set_name, genes, name_tokens) for matching."""
    index = []
    for lib_name, gene_sets in libraries.items():
        for set_name, genes in gene_sets.items():
            tokens = _tokenize(set_name)
            index.append((lib_name, set_name, genes, tokens))
    return index


def _word_boundary_contains(haystack: str, needle: str) -> bool:
    """True if *needle* appears in *haystack* at word boundaries on both sides."""
    return bool(re.search(r"\b" + re.escape(needle) + r"\b", haystack))


def match_pathway(
    ipa_name: str,
    name_index: list[tuple[str, str, set[str], set[str]]],
    threshold: float = 0.35,
) -> tuple[str, str, set[str], float] | None:
    """Find the best matching gene set for an IPA pathway name.

    Uses Jaccard similarity on name tokens, with a bonus for whole-word
    substring containment.
    """
    ipa_tokens = _tokenize(ipa_name)
    ipa_norm = _normalize(ipa_name)

    if not ipa_tokens:
        return None

    best: tuple[str, str, set[str], float] | None = None
    best_score = threshold

    for lib_name, set_name, genes, set_tokens in name_index:
        if not set_tokens:
            continue

        intersection = ipa_tokens & set_tokens
        union = ipa_tokens | set_tokens
        jaccard = len(intersection) / len(union)

        set_norm = _normalize(set_name)
        if _word_boundary_contains(set_norm, ipa_norm) or _word_boundary_contains(ipa_norm, set_norm):
            jaccard = max(jaccard, 0.7)

        if jaccard > best_score:
            best_score = jaccard
            best = (lib_name, set_name, genes, jaccard)

    return best


# ═══════════════════════════════════════════════════════════════════════
# 3. Entrez ID → HGNC symbol conversion
# ═══════════════════════════════════════════════════════════════════════

def convert_entrez_to_symbols(
    entrez_ids: list[str],
    email: str,
    api_key: str | None = None,
    batch_size: int = 200,
) -> dict[str, str]:
    """Batch-convert Entrez gene IDs to HGNC symbols via NCBI E-utilities."""
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    mapping: dict[str, str] = {}
    unique_ids = sorted(set(str(i) for i in entrez_ids if str(i).isdigit()))
    total = len(unique_ids)

    for start in range(0, total, batch_size):
        batch = unique_ids[start : start + batch_size]
        logger.info(
            "  Converting Entrez IDs %d–%d of %d …",
            start + 1, min(start + batch_size, total), total,
        )

        for attempt in range(3):
            try:
                handle = Entrez.efetch(
                    db="gene", id=",".join(batch), rettype="docsum", retmode="xml",
                )
                raw = handle.read()
                handle.close()

                if isinstance(raw, bytes):
                    raw = raw.decode("utf-8")

                root = ET.fromstring(raw)
                for doc in root.findall(".//DocumentSummary"):
                    uid = doc.get("uid", "")
                    name_el = doc.find("Name")
                    if uid and name_el is not None and name_el.text:
                        mapping[uid] = name_el.text

                time.sleep(0.34)
                break
            except Exception as exc:
                wait = 2 ** attempt
                logger.warning(
                    "  Entrez efetch failed (attempt %d): %s — retrying in %ds",
                    attempt + 1, exc, wait,
                )
                time.sleep(wait)

    logger.info("  Converted %d / %d Entrez IDs to symbols", len(mapping), total)
    return mapping


# ═══════════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════════

def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    email = os.getenv("ENTREZ_EMAIL", "your@email.com")
    api_key = os.getenv("ENTREZ_API_KEY") or None

    # ── Step 1: overlapping pathways + Pi_Score ──
    logger.info("Loading IPA data and computing Pi_Scores …")
    pathway_df = build_overlap_with_pi(IPA_FILES)
    logger.info("  %d pathways with Pi_Scores", len(pathway_df))

    # ── Step 2: download gene-set libraries ──
    logger.info("Downloading pathway gene-set libraries …")
    libraries = download_gene_set_libraries(PATHWAY_LIBRARIES)
    name_index = build_name_index(libraries)
    logger.info("  %d total gene sets indexed", len(name_index))

    # ── Step 3: match IPA pathways → gene lists ──
    logger.info("Matching IPA pathway names to public databases …")
    gene_lists: list[str] = []
    match_sources: list[str] = []
    unmatched: list[str] = []

    for _, row in pathway_df.iterrows():
        result = match_pathway(row["Pathway"], name_index)
        if result is not None:
            lib, set_name, genes, score = result
            gene_lists.append(", ".join(sorted(genes)))
            match_sources.append(f"{lib}::{set_name} ({score:.2f})")
            logger.info("  ✓ %s → %s::%s (%.2f)", row["Pathway"], lib, set_name, score)
        else:
            gene_lists.append("")
            match_sources.append("")
            unmatched.append(row["Pathway"])
            logger.warning("  ✗ %s — no match found", row["Pathway"])

    pathway_df["Genes"] = gene_lists
    pathway_df["Match_Source"] = match_sources

    matched = pathway_df["Genes"].str.len() > 0
    logger.info(
        "Matched %d / %d pathways (%d unmatched)",
        matched.sum(), len(pathway_df), len(unmatched),
    )

    if unmatched:
        logger.info("Unmatched pathways:")
        for name in unmatched:
            logger.info("    %s", name)

    # ── Step 4: convert probe_gene_map Entrez → HGNC ──
    logger.info("Converting probe_gene_map Entrez IDs to HGNC symbols …")
    probe_map = pd.read_csv(OUTPUT_DIR / "probe_gene_map.tsv", sep="\t", dtype=str)

    if "Entrez_ID" in probe_map.columns:
        entrez_col = probe_map["Entrez_ID"]
        logger.info("  Found existing Entrez_ID column — using it as source")
    else:
        entrez_col = probe_map["Gene"]

    numeric_ids = entrez_col.dropna()
    numeric_ids = numeric_ids[numeric_ids.str.match(r"^\d+$")]

    if numeric_ids.empty:
        logger.info("  No numeric Entrez IDs found (already converted?) — skipping")
    else:
        symbol_map = convert_entrez_to_symbols(
            numeric_ids.tolist(), email, api_key,
        )
        probe_map["Entrez_ID"] = entrez_col
        probe_map["Gene"] = entrez_col.map(symbol_map)
        converted = probe_map["Gene"].notna().sum()
        logger.info(
            "  %d / %d probes now have HGNC symbols", converted, len(probe_map),
        )

    # ── Write outputs ──
    out_pathway = OUTPUT_DIR / "pathway_df.tsv"
    pathway_df[["Pathway", "Genes", "Pi_Score"]].to_csv(
        out_pathway, sep="\t", index=False,
    )
    logger.info("Wrote %s (%d pathways)", out_pathway, len(pathway_df))

    # Keep Match_Source as a side-reference file
    pathway_df.to_csv(
        OUTPUT_DIR / "pathway_df_with_sources.tsv", sep="\t", index=False,
    )

    out_cols = ["Probe", "Gene"]
    if "Entrez_ID" in probe_map.columns:
        out_cols.append("Entrez_ID")
    probe_map[out_cols].to_csv(
        OUTPUT_DIR / "probe_gene_map.tsv", sep="\t", index=False,
    )
    logger.info("Wrote updated probe_gene_map.tsv (%d probes)", len(probe_map))


if __name__ == "__main__":
    main()
