"""Shared utilities for TCGA-BRCA data acquisition."""

from __future__ import annotations

import gzip
import json
import logging
import shutil
from pathlib import Path
from typing import Any

import pandas as pd
import requests

logger = logging.getLogger(__name__)


def download_file(
    url: str,
    output_path: Path | str,
    force: bool = False,
    chunk_size: int = 8192,
) -> Path:
    """Download a file from a URL to local path with progress logging.

    Parameters
    ----------
    url : str
        URL to download from
    output_path : Path | str
        Local path to save file
    force : bool, default=False
        If True, re-download even if file exists
    chunk_size : int, default=8192
        Chunk size for streaming download

    Returns
    -------
    Path
        Path to downloaded file
    """
    output_path = Path(output_path)

    if output_path.exists() and not force:
        logger.info("File already exists: %s (use force=True to re-download)", output_path)
        return output_path

    output_path.parent.mkdir(parents=True, exist_ok=True)

    logger.info("Downloading %s to %s", url, output_path)

    response = requests.get(url, stream=True, timeout=120)
    response.raise_for_status()

    total_size = int(response.headers.get('content-length', 0))
    downloaded = 0

    with open(output_path, 'wb') as f:
        for chunk in response.iter_content(chunk_size=chunk_size):
            if chunk:
                f.write(chunk)
                downloaded += len(chunk)
                if total_size > 0 and downloaded % (10 * 1024 * 1024) == 0:  # Log every 10MB
                    progress = (downloaded / total_size) * 100
                    logger.info("  Progress: %.1f%% (%d / %d MB)",
                              progress, downloaded // (1024*1024), total_size // (1024*1024))

    logger.info("Download complete: %s (%.1f MB)", output_path, output_path.stat().st_size / (1024*1024))
    return output_path


def write_gmt(
    gene_sets: dict[str, list[str]],
    output_path: Path | str,
    description: str | None = None,
) -> None:
    """Write gene sets to GMT (Gene Matrix Transposed) format.

    GMT format: <set_name><TAB><description><TAB><gene1><TAB><gene2>...<TAB><geneN>

    Parameters
    ----------
    gene_sets : dict[str, list[str]]
        Dict mapping set names to gene lists
    output_path : Path | str
        Output .gmt file path
    description : str, optional
        Default description for all sets (if None, uses set name)
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, 'w') as f:
        for set_name, genes in gene_sets.items():
            desc = description or set_name
            line = f"{set_name}\t{desc}\t" + "\t".join(genes) + "\n"
            f.write(line)

    logger.info("Wrote %d gene sets to %s", len(gene_sets), output_path)


def read_gmt(file_path: Path | str) -> dict[str, list[str]]:
    """Read gene sets from GMT format.

    Parameters
    ----------
    file_path : Path | str
        Path to .gmt file

    Returns
    -------
    dict[str, list[str]]
        Dict mapping set names to gene lists
    """
    file_path = Path(file_path)
    gene_sets = {}

    with open(file_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 3:
                continue
            set_name = parts[0]
            genes = parts[2:]  # Skip description field
            gene_sets[set_name] = genes

    logger.info("Read %d gene sets from %s", len(gene_sets), file_path)
    return gene_sets


def load_manifest(manifest_path: Path | str) -> dict[str, Any]:
    """Load gene-set manifest JSON.

    Parameters
    ----------
    manifest_path : Path | str
        Path to manifest.json

    Returns
    -------
    dict
        Manifest data
    """
    manifest_path = Path(manifest_path)
    if not manifest_path.exists():
        return {}

    with open(manifest_path) as f:
        return json.load(f)


def save_manifest(data: dict[str, Any], manifest_path: Path | str) -> None:
    """Save gene-set manifest JSON.

    Parameters
    ----------
    data : dict
        Manifest data
    manifest_path : Path | str
        Path to manifest.json
    """
    manifest_path = Path(manifest_path)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)

    with open(manifest_path, 'w') as f:
        json.dump(data, f, indent=2)

    logger.info("Saved manifest to %s", manifest_path)


def ensure_dir(path: Path | str) -> Path:
    """Ensure directory exists, creating it if necessary.

    Parameters
    ----------
    path : Path | str
        Directory path

    Returns
    -------
    Path
        The directory path
    """
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path
