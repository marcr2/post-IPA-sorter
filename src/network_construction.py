"""Network Construction — pathway → STRING/Reactome network for Cytoscape.

Given a single pathway picked from a Step-1 / Discovery output (any of
``discovery_pathways.csv``, ``overlapping_Pathways.csv``, or a per-source
``<file_label>_Pathways.csv``), this module:

1. Parses the pathway list and autodetects the gene ID type
   (HGNC symbol, Entrez gene ID, Ensembl gene ID), normalizing
   everything to HGNC symbols before any external API call.
2. Fetches direct (and optionally indirect) interactions for those
   genes from STRING and Reactome, with on-disk JSON caching.
3. Pulls Enrichr library memberships (Hallmark, MCF7, Reactome) as
   *node tags only* — explicitly NOT used as edges (Enrichr is
   gene-set-membership, not interaction-level).
4. Looks up subcellular compartments from UniProt + GO-CC and bins
   each gene into NUCLEUS / CYTOPLASM / EXTRACELLULAR / UNKNOWN via
   ``data/compartment_aliases.json``.
5. Merges a user-supplied gene → deltaBeta map (with sign inversion
   to convert the methylation delta into a notional activation delta).
6. Lays the graph out into three horizontal bands so Cytoscape opens
   it pre-organized, with thin "membrane" glyphs between bands.
7. Writes ``network.xgmml`` (primary, carries coords + visual style)
   and a ``network.cyjs`` companion file alongside small audit TSVs.

The orchestrator ``build_network`` returns a ``pipeline.StepResult`` so it
plugs into the same UI / logging machinery used by the rest of the
pipeline.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import logging
import os
import re
import time
import xml.etree.ElementTree as ET
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

import requests

logger = logging.getLogger(__name__)


# ─────────────────────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────────────────────

NUCLEUS = "NUCLEUS"
CYTOPLASM = "CYTOPLASM"
EXTRACELLULAR = "EXTRACELLULAR"
UNKNOWN = "UNKNOWN"
COMPARTMENTS = (EXTRACELLULAR, CYTOPLASM, NUCLEUS, UNKNOWN)

DEFAULT_ALIAS_PATH = Path(__file__).resolve().parent.parent / "data" / "compartment_aliases.json"

STRING_API = "https://string-db.org/api/json/network"
STRING_GET_IDS_API = "https://string-db.org/api/json/get_string_ids"
# STRING's REST API has no ``actions`` method (the URL we used to hit
# ``/api/json/actions`` returned HTTP 404). The mode/action data only
# ships as a per-species bulk download; we cache it locally and scan it.
# v11.0 is the last release that exposes this file publicly.
STRING_ACTIONS_BULK_URL = (
    "https://stringdb-static.org/download/protein.actions.v11.0/"
    "{species}.protein.actions.v11.0.txt.gz"
)
REACTOME_INTERACTORS_API = "https://reactome.org/ContentService/interactors/static/molecules/details"
REACTOME_MAPPING_API = "https://reactome.org/ContentService/data/mapping/UniProt/{acc}/pathways"
REACTOME_PATHWAY_PARTICIPANTS_API = "https://reactome.org/ContentService/data/pathway/{stid}/containedEvents"
UNIPROT_SEARCH_API = "https://rest.uniprot.org/uniprotkb/search"

ENRICHR_LIBRARIES_DEFAULT: tuple[str, ...] = (
    "MSigDB_Hallmark_2020",
    "MCF7_Perturbations_from_GEO_up",
    "MCF7_Perturbations_from_GEO_down",
    "Reactome_Pathways_2024",
)


# ─────────────────────────────────────────────────────────────────────────
# Data classes
# ─────────────────────────────────────────────────────────────────────────


@dataclass
class NetworkConfig:
    """Tunable parameters for ``build_network``."""

    score_cutoff: float = 0.7
    include_indirect: bool = False
    enrichr_libraries: tuple[str, ...] = ENRICHR_LIBRARIES_DEFAULT
    species: int = 9606
    band_width: float = 2400.0
    band_height: float = 600.0
    band_pad: float = 30.0
    seed: int = 42
    invert_methylation_for_activation: bool = True
    # Migration toggle for causal reconstruction rollout.
    # legacy-only: emit classic Cytoscape artifacts only
    # dual-output: emit classic + causal artifacts (default)
    # causal-only: emit causal artifacts only
    network_mode: str = "dual-output"

    timeout_s: float = 30.0
    string_max_genes_per_call: int = 200
    cache_dir: Path | None = None
    out_dir: Path = Path("output")

    entrez_email: str | None = None
    entrez_api_key: str | None = None

    @classmethod
    def from_env(cls) -> NetworkConfig:
        kw: dict[str, object] = {}
        if v := os.getenv("ENTREZ_EMAIL"):
            kw["entrez_email"] = v
        if v := os.getenv("ENTREZ_API_KEY"):
            kw["entrez_api_key"] = v
        return cls(**kw)  # type: ignore[arg-type]


@dataclass(frozen=True)
class PathwayRow:
    name: str
    genes: tuple[str, ...]
    pi_score: float | None = None
    z_score: float | None = None
    p_value: float | None = None
    extra: dict[str, str] = field(default_factory=dict)

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return f"{self.name} ({len(self.genes)} genes)"


@dataclass(frozen=True)
class Edge:
    a: str
    b: str
    source: str
    score: float
    channel: str = ""
    # Specific molecular interaction type from STRING /actions or Reactome
    # PSICQUIC. Controlled vocabulary aligned with STRING's ``mode`` column:
    # ``activation``, ``inhibition``, ``binding``, ``catalysis``,
    # ``expression``, ``ptmod``, ``reaction``, ``association``. Falls back
    # to ``interaction`` when nothing better is known.
    interaction_type: str = "interaction"
    directed: bool = False
    # For directed STRING actions, the gene that is acted upon (target).
    acting_on: str | None = None


@dataclass(frozen=True)
class CausalNode:
    symbol: str
    compartment: str
    role: str
    activation_delta: float | None = None


@dataclass(frozen=True)
class CausalEdge:
    a: str
    interaction_type: str
    directed: bool
    acting_on: str
    b: str
    sign: str
    source_tier: str
    confidence: str
    conflict_flag: bool
    conflict_note: str = ""


@dataclass(frozen=True)
class NormalizationAudit:
    total_tokens: int
    resolved: int
    unresolved: int
    dropped: int


# ─────────────────────────────────────────────────────────────────────────
# Disk-backed JSON cache
# ─────────────────────────────────────────────────────────────────────────


class NetworkCache:
    """Disk cache keyed by a SHA1 of arbitrary JSON-serializable input.

    Mirrors the ``PubMedCache`` pattern in ``pathway_discovery.py`` but
    stores one file per (source, key) so failed entries don't poison a
    monolithic JSON. Each ``source`` becomes a subdirectory.
    """

    def __init__(self, root: str | Path) -> None:
        self._root = Path(root)
        self._root.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def make_key(*parts: object) -> str:
        payload = json.dumps(parts, sort_keys=True, default=str).encode("utf-8")
        return hashlib.sha1(payload).hexdigest()

    def _path(self, source: str, key: str) -> Path:
        d = self._root / source
        d.mkdir(parents=True, exist_ok=True)
        return d / f"{key}.json"

    def get(self, source: str, key: str) -> object | None:
        p = self._path(source, key)
        if not p.is_file():
            return None
        try:
            with p.open("r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:  # pragma: no cover - corrupt cache file
            logger.warning("network cache: dropping unreadable %s", p)
            try:
                p.unlink()
            except OSError:
                pass
            return None

    def put(self, source: str, key: str, value: object) -> None:
        p = self._path(source, key)
        with p.open("w", encoding="utf-8") as f:
            json.dump(value, f)


# ─────────────────────────────────────────────────────────────────────────
# Gene ID autodetection + normalization
# ─────────────────────────────────────────────────────────────────────────


_ENTREZ_RE = re.compile(r"^\d+$")
_ENSEMBL_GENE_RE = re.compile(r"^ENSG\d{6,}(?:\.\d+)?$", re.IGNORECASE)
_UNIPROT_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
    re.IGNORECASE,
)
_SYMBOL_RE = re.compile(r"^[A-Z][A-Z0-9\-./]{0,30}$")


def detect_id_type(token: str) -> str:
    """Classify a single gene-list token.

    Returns one of: ``"entrez"``, ``"ensembl_gene"``, ``"uniprot"``,
    ``"symbol"``, ``"unknown"``.
    """
    t = (token or "").strip()
    if not t:
        return "unknown"
    if _ENTREZ_RE.match(t):
        return "entrez"
    if _ENSEMBL_GENE_RE.match(t):
        return "ensembl_gene"
    if _UNIPROT_RE.match(t):
        # NB: many short HGNC symbols (e.g. "TP53") superficially look
        # UniProt-like; we deliberately gate UniProt detection behind a
        # stricter pattern so plain symbols win the tie.
        return "uniprot"
    if _SYMBOL_RE.match(t.upper()):
        return "symbol"
    return "unknown"


def detect_dominant_id_type(tokens: Iterable[str]) -> str:
    """Return the majority ID type across a list, ignoring blanks/unknowns.

    Useful for one-shot logging ("looks like a list of Entrez IDs"). When
    the list is mixed we still process per-token (see ``normalize_gene_list``).
    """
    counts: dict[str, int] = {}
    for t in tokens:
        kind = detect_id_type(t)
        if kind == "unknown":
            continue
        counts[kind] = counts.get(kind, 0) + 1
    if not counts:
        return "unknown"
    return max(counts.items(), key=lambda kv: kv[1])[0]


def normalize_gene_list(
    genes: Iterable[str],
    *,
    email: str | None = None,
    api_key: str | None = None,
) -> tuple[list[str], dict[str, str]]:
    """Convert a mixed gene-list to a deduped HGNC-symbol list.

    Autodetects each token as ``entrez`` / ``ensembl_gene`` / ``uniprot``
    / ``symbol`` and resolves non-symbol tokens to symbols via NCBI
    Entrez (in batch) where possible. Tokens that cannot be resolved are
    silently dropped from the returned list but recorded in
    ``alias_map`` mapping to the empty string.

    Symbols are upper-cased and de-duplicated while preserving first-seen
    order so the output remains deterministic for caching.
    """
    raw = [str(t).strip() for t in genes]
    raw = [t for t in raw if t]
    alias_map: dict[str, str] = {}

    if not raw:
        return [], alias_map

    by_type: dict[str, list[str]] = {}
    for tok in raw:
        kind = detect_id_type(tok)
        by_type.setdefault(kind, []).append(tok)

    summary = {k: len(v) for k, v in by_type.items()}
    logger.info("gene-id detection: %s", summary)

    if by_type.get("entrez"):
        try:
            from .build_pathway_df import convert_entrez_to_symbols
        except ImportError:  # pragma: no cover - flat layout fallback
            from build_pathway_df import convert_entrez_to_symbols  # type: ignore

        resolved_email = (
            email
            or os.getenv("ENTREZ_EMAIL")
            or "anonymous@example.com"
        )
        resolved_key = api_key or os.getenv("ENTREZ_API_KEY") or None
        entrez_unique = sorted(set(by_type["entrez"]))
        logger.info(
            "Converting %d Entrez IDs → HGNC symbols via NCBI Entrez",
            len(entrez_unique),
        )
        e_map = convert_entrez_to_symbols(entrez_unique, resolved_email, resolved_key)
        for tok in by_type["entrez"]:
            alias_map[tok] = e_map.get(tok, "")

    if by_type.get("ensembl_gene") or by_type.get("uniprot"):
        # Resolve via UniProt search → primary gene name. Cheap-ish for small
        # pathway gene lists (~100 max per pathway). We deliberately do this
        # one-by-one with a polite sleep rather than the bulk UniProt mapping
        # service to avoid an extra dependency on its async polling endpoint.
        for kind in ("ensembl_gene", "uniprot"):
            for tok in by_type.get(kind, []):
                sym = _uniprot_id_to_symbol(tok, kind)
                alias_map[tok] = sym or ""

    for tok in by_type.get("symbol", []):
        alias_map[tok] = tok.upper()

    seen: set[str] = set()
    out: list[str] = []
    for tok in raw:
        sym = alias_map.get(tok, "" if detect_id_type(tok) != "symbol" else tok.upper())
        if not sym:
            continue
        sym = sym.upper()
        if sym not in seen:
            seen.add(sym)
            out.append(sym)
    if not out:
        logger.warning("normalize_gene_list resolved 0/%d tokens to symbols", len(raw))
    else:
        logger.info(
            "normalize_gene_list: resolved %d → %d unique HGNC symbols",
            len(raw), len(out),
        )
    return out, alias_map


def _uniprot_id_to_symbol(token: str, kind: str) -> str | None:
    """Resolve a single Ensembl gene ID or UniProt accession to an HGNC symbol.

    Returns ``None`` on any error (caller drops the token).
    """
    if kind == "ensembl_gene":
        query = f"xref:{token.split('.')[0]}"
    elif kind == "uniprot":
        query = f"accession:{token}"
    else:
        return None
    try:
        r = requests.get(
            UNIPROT_SEARCH_API,
            params={
                "query": f"({query}) AND organism_id:9606",
                "fields": "gene_primary",
                "format": "json",
                "size": 1,
            },
            timeout=15,
        )
        if r.status_code != 200:
            return None
        body = r.json()
        for entry in body.get("results") or []:
            for g in entry.get("genes") or []:
                pn = (g.get("geneName") or {}).get("value")
                if pn:
                    time.sleep(0.05)
                    return pn
        return None
    except Exception as exc:  # pragma: no cover - network noise
        logger.debug("uniprot resolve failed for %s (%s): %s", token, kind, exc)
        return None


# ─────────────────────────────────────────────────────────────────────────
# Pathway file parser
# ─────────────────────────────────────────────────────────────────────────


_GENE_COLUMN_CANDIDATES = ("Genes", "Molecules", "Gene", "molecules", "genes")
_NAME_COLUMN_CANDIDATES = ("Pathway", "Pathways", "name", "pathway")


def parse_pathways_from_output(
    file: str | Path,
    *,
    email: str | None = None,
    api_key: str | None = None,
    normalize_ids: bool = True,
) -> list[PathwayRow]:
    """Parse pathway names + gene lists from any Step-1 / Discovery CSV.

    Accepts (at least) the following schemas:

    * ``discovery_pathways.csv`` -- ``Pathway, ..., Genes, ...``
    * ``overlapping_Pathways.csv`` -- ``Pathway, Z-score, P-value, Molecules``
    * ``<file_label>_Pathways.csv`` -- same as above, single source

    When ``normalize_ids`` is true (default), each pathway's gene list is
    run through :func:`normalize_gene_list` so the dropdown offers HGNC
    symbols regardless of whether the source file used Entrez IDs.
    """
    p = Path(file)
    if not p.is_file():
        raise FileNotFoundError(f"Pathway file not found: {p}")

    sep = "\t" if p.suffix.lower() in {".tsv", ".tab"} else ","
    rows: list[PathwayRow] = []
    with p.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=sep)
        if not reader.fieldnames:
            raise ValueError(f"Empty / headerless pathway file: {p}")

        name_col = _pick_column(reader.fieldnames, _NAME_COLUMN_CANDIDATES)
        gene_col = _pick_column(reader.fieldnames, _GENE_COLUMN_CANDIDATES)
        if name_col is None or gene_col is None:
            raise ValueError(
                f"Could not find pathway/genes columns in {p.name} "
                f"(have: {list(reader.fieldnames)})",
            )

        for raw in reader:
            name = (raw.get(name_col) or "").strip()
            gene_blob = (raw.get(gene_col) or "").strip()
            if not name or not gene_blob:
                continue
            tokens = [t.strip() for t in re.split(r"[,;\s]+", gene_blob) if t.strip()]
            if normalize_ids:
                genes_norm, _ = normalize_gene_list(
                    tokens, email=email, api_key=api_key,
                )
            else:
                genes_norm = sorted({t.upper() for t in tokens})

            rows.append(
                PathwayRow(
                    name=name,
                    genes=tuple(genes_norm),
                    pi_score=_safe_float(raw.get("Pi_Score")),
                    z_score=_safe_float(raw.get("Z-score")),
                    p_value=_safe_float(raw.get("P-value")),
                    extra={k: (v or "") for k, v in raw.items() if k not in (name_col, gene_col)},
                )
            )
    logger.info("Parsed %d pathway rows from %s", len(rows), p)
    return rows


def _pick_column(columns: Iterable[str], candidates: Iterable[str]) -> str | None:
    cols = {c.strip().lower(): c for c in columns}
    for cand in candidates:
        if cand.lower() in cols:
            return cols[cand.lower()]
    return None


def _safe_float(v: object) -> float | None:
    try:
        if v is None or (isinstance(v, str) and not v.strip()):
            return None
        return float(v)
    except (TypeError, ValueError):
        return None


# ─────────────────────────────────────────────────────────────────────────
# STRING fetcher
# ─────────────────────────────────────────────────────────────────────────


def fetch_string_edges(
    genes: list[str],
    *,
    direct_only: bool,
    score_cutoff: float,
    cache: NetworkCache,
    species: int = 9606,
    timeout_s: float = 30.0,
    max_per_call: int = 200,
) -> list[Edge]:
    """Fetch interaction edges from STRING.

    ``direct_only`` toggles ``network_type=physical`` *and* additionally
    drops edges whose only support is text-mining.
    """
    if not genes:
        return []
    network_type = "physical" if direct_only else "functional"
    required_score = int(round(score_cutoff * 1000))
    cache_key = NetworkCache.make_key(
        "string", network_type, required_score, species, sorted(set(genes)),
    )
    if (hit := cache.get("string", cache_key)) is not None:
        logger.info("STRING cache hit (%d edges)", len(hit))
        return [Edge(**e) for e in hit]  # type: ignore[arg-type]

    edges: list[Edge] = []
    chunks = list(_chunked(sorted(set(genes)), max_per_call))
    for i, chunk in enumerate(chunks, start=1):
        logger.info("STRING /network call %d/%d (%d genes)", i, len(chunks), len(chunk))
        try:
            r = requests.post(
                STRING_API,
                data={
                    "identifiers": "%0d".join(chunk),
                    "species": species,
                    "required_score": required_score,
                    "network_type": network_type,
                    "caller_identity": "post-IPA-sorter",
                },
                timeout=timeout_s,
            )
            r.raise_for_status()
            payload = r.json()
        except Exception as exc:
            logger.warning("STRING request failed: %s", exc)
            continue

        for row in payload:
            a = row.get("preferredName_A") or row.get("preferredName_a")
            b = row.get("preferredName_B") or row.get("preferredName_b")
            if not a or not b:
                continue
            score = _to_float(row.get("score"))
            escore = _to_float(row.get("escore"))
            dscore = _to_float(row.get("dscore"))
            tscore = _to_float(row.get("tscore"))
            is_textmining_only = (
                escore == 0.0 and dscore == 0.0 and tscore > 0.0
            )
            channel = "physical" if direct_only else ("functional" if not is_textmining_only else "textmining")
            if direct_only and is_textmining_only:
                continue
            edges.append(
                Edge(
                    a=a.upper(),
                    b=b.upper(),
                    source="STRING" if direct_only or not is_textmining_only else "STRING_indirect",
                    score=score,
                    channel=channel,
                )
            )

    edges = _dedupe_edges(edges)
    cache.put("string", cache_key, [e.__dict__ for e in edges])
    logger.info("STRING returned %d unique edges (%s)", len(edges), network_type)
    return edges


# STRING /actions returns a small controlled vocabulary in the ``mode``
# column that we use directly as ``Edge.interaction_type``. Anything we
# don't recognize is pinned to ``interaction``.
_STRING_MODE_VOCAB = frozenset(
    {
        "activation",
        "inhibition",
        "binding",
        "catalysis",
        "expression",
        "ptmod",
        "reaction",
    }
)


def _resolve_string_ids(
    genes: list[str],
    *,
    cache: NetworkCache,
    species: int = 9606,
    timeout_s: float = 30.0,
    max_per_call: int = 200,
) -> dict[str, str]:
    """Map gene symbols to STRING protein IDs (e.g. ``9606.ENSP00000221138``).

    Calls ``/api/json/get_string_ids`` (the only REST endpoint STRING
    provides for ID resolution). Results are cached on disk under the
    ``string_ids`` namespace so repeat builds for the same gene set don't
    pay the round-trip again.
    """
    if not genes:
        return {}
    sym_set = sorted({g.upper() for g in genes})
    cache_key = NetworkCache.make_key("string_ids", species, sym_set)
    if (hit := cache.get("string_ids", cache_key)) is not None and isinstance(hit, dict):
        return {str(k).upper(): str(v) for k, v in hit.items() if v}

    out: dict[str, str] = {}
    for chunk in _chunked(sym_set, max_per_call):
        try:
            r = requests.post(
                STRING_GET_IDS_API,
                data={
                    "identifiers": "%0d".join(chunk),
                    "species": species,
                    "caller_identity": "post-IPA-sorter",
                    "echo_query": 1,
                },
                timeout=timeout_s,
            )
            r.raise_for_status()
            payload = r.json()
        except Exception as exc:
            logger.warning("STRING get_string_ids failed: %s", exc)
            continue
        for row in payload or []:
            q = (row.get("queryItem") or row.get("preferredName") or "").upper()
            sid = str(row.get("stringId") or "")
            if q and sid:
                out.setdefault(q, sid)
    cache.put("string_ids", cache_key, out)
    logger.info("STRING get_string_ids: resolved %d/%d symbols", len(out), len(sym_set))
    return out


def _download_string_actions_file(
    species: int,
    *,
    cache_root: Path,
    timeout_s: float = 120.0,
) -> Path | None:
    """Download (and cache) STRING's per-species ``protein.actions`` file.

    The file is the only place STRING ships its mode/action annotations
    -- the live REST API has no ``/actions`` method. We keep the gzip
    file alongside the JSON cache and only re-download if missing.
    """
    target_dir = Path(cache_root) / "string_actions"
    target_dir.mkdir(parents=True, exist_ok=True)
    target = target_dir / f"{species}.protein.actions.v11.0.txt.gz"
    if target.is_file() and target.stat().st_size > 0:
        return target
    url = STRING_ACTIONS_BULK_URL.format(species=species)
    logger.info("Downloading STRING actions bulk file: %s", url)
    try:
        with requests.get(url, stream=True, timeout=timeout_s) as r:
            r.raise_for_status()
            tmp = target.with_suffix(target.suffix + ".part")
            with tmp.open("wb") as f:
                for chunk in r.iter_content(chunk_size=64 * 1024):
                    if chunk:
                        f.write(chunk)
            tmp.replace(target)
        logger.info(
            "Downloaded STRING actions bulk file (%.1f MiB)",
            target.stat().st_size / (1024 * 1024),
        )
        return target
    except Exception as exc:
        logger.warning("STRING actions bulk download failed: %s", exc)
        return None


def fetch_string_actions(
    genes: list[str],
    *,
    score_cutoff: float,
    cache: NetworkCache,
    cache_root: Path,
    species: int = 9606,
    timeout_s: float = 30.0,
    max_per_call: int = 200,
) -> list[Edge]:
    """Fetch typed (mode + direction) interactions from STRING.

    STRING's REST API has no ``/actions`` method, so we instead rely on
    the per-species bulk download (``protein.actions.v11.0.txt.gz``):

    1. Resolve gene symbols to STRING protein IDs (``/get_string_ids``).
    2. Lazily download + cache the per-species action file.
    3. Stream-scan it for rows whose endpoints both belong to our gene set.
    4. Aggregate per unordered pair: keep the highest-priority mode and
       its best score; record direction + actor.
    """
    if not genes:
        return []
    required_score = int(round(score_cutoff * 1000))
    cache_key = NetworkCache.make_key(
        "string_actions", required_score, species, sorted(set(genes)),
    )
    if (hit := cache.get("string_actions", cache_key)) is not None:
        logger.info("STRING actions cache hit (%d edges)", len(hit))
        return [Edge(**e) for e in hit]  # type: ignore[arg-type]

    sym_to_sid = _resolve_string_ids(
        genes, cache=cache, species=species, timeout_s=timeout_s,
        max_per_call=max_per_call,
    )
    if not sym_to_sid:
        cache.put("string_actions", cache_key, [])
        return []
    sid_to_sym = {sid: sym for sym, sid in sym_to_sid.items()}

    actions_path = _download_string_actions_file(
        species, cache_root=cache_root, timeout_s=max(120.0, timeout_s),
    )
    if actions_path is None:
        cache.put("string_actions", cache_key, [])
        return []

    by_pair: dict[frozenset[str], dict[str, object]] = {}
    n_rows_scanned = 0
    n_rows_matched = 0
    try:
        with gzip.open(actions_path, mode="rt", encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            try:
                col_a = header.index("item_id_a")
                col_b = header.index("item_id_b")
                col_mode = header.index("mode")
                col_dir = header.index("is_directional")
                col_actor = header.index("a_is_acting")
                col_score = header.index("score")
            except ValueError:
                logger.warning(
                    "STRING actions file has unexpected header: %s", header,
                )
                cache.put("string_actions", cache_key, [])
                return []
            for line in fh:
                n_rows_scanned += 1
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= col_score:
                    continue
                a_sid = parts[col_a]
                b_sid = parts[col_b]
                if a_sid not in sid_to_sym or b_sid not in sid_to_sym:
                    continue
                mode = parts[col_mode].strip().lower()
                if mode not in _STRING_MODE_VOCAB:
                    continue
                try:
                    raw_score = int(parts[col_score])
                except ValueError:
                    continue
                if raw_score < required_score:
                    continue
                n_rows_matched += 1
                is_dir = parts[col_dir].strip().lower() in {"t", "true", "1"}
                a_is_acting = parts[col_actor].strip().lower() in {"t", "true", "1"}
                a_sym = sid_to_sym[a_sid]
                b_sym = sid_to_sym[b_sid]
                if is_dir and not a_is_acting:
                    a_sym, b_sym = b_sym, a_sym
                key = frozenset({a_sym, b_sym})
                cur = by_pair.get(key)
                cand_priority = _type_priority(mode)
                if cur is None or cand_priority > _type_priority(str(cur["mode"])):
                    by_pair[key] = {
                        "a": a_sym,
                        "b": b_sym,
                        "mode": mode,
                        "directed": is_dir,
                        "score": raw_score / 1000.0,
                    }
                elif cand_priority == _type_priority(str(cur["mode"])):
                    if raw_score / 1000.0 > float(cur["score"]):  # type: ignore[arg-type]
                        cur["score"] = raw_score / 1000.0
                    if is_dir and not bool(cur["directed"]):
                        cur["directed"] = True
                        cur["a"] = a_sym
                        cur["b"] = b_sym
    except Exception as exc:  # pragma: no cover - file IO / decompression
        logger.warning("STRING actions scan failed: %s", exc)
        cache.put("string_actions", cache_key, [])
        return []

    edges: list[Edge] = []
    for rec in by_pair.values():
        a_sym = str(rec["a"])
        b_sym = str(rec["b"])
        is_dir = bool(rec["directed"])
        edges.append(
            Edge(
                a=a_sym,
                b=b_sym,
                source="STRING_actions",
                score=float(rec["score"]),  # type: ignore[arg-type]
                channel="action",
                interaction_type=str(rec["mode"]),
                directed=is_dir,
                acting_on=b_sym if is_dir else None,
            )
        )
    cache.put("string_actions", cache_key, [e.__dict__ for e in edges])
    logger.info(
        "STRING actions bulk scan: %d rows -> %d matched -> %d typed edges",
        n_rows_scanned, n_rows_matched, len(edges),
    )
    return edges


def _coerce_bool(v: object) -> bool:
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return bool(v)
    if isinstance(v, str):
        return v.strip().lower() in {"1", "true", "yes", "t"}
    return False


def _dedupe_typed_edges(edges: list[Edge]) -> list[Edge]:
    """Like :func:`_dedupe_edges` but preserves the highest-priority type.

    Keys on the unordered pair so STRING ``/actions`` rows for ``(A,B)`` and
    ``(B,A)`` collapse, while keeping the most specific ``mode``.
    """
    seen: dict[frozenset[str], Edge] = {}
    for e in edges:
        key = frozenset({e.a, e.b})
        keep = seen.get(key)
        if keep is None:
            seen[key] = e
            continue
        if _type_priority(e.interaction_type) > _type_priority(keep.interaction_type):
            seen[key] = e
        elif e.score > keep.score:
            seen[key] = Edge(
                a=keep.a,
                b=keep.b,
                source=keep.source,
                score=e.score,
                channel=keep.channel,
                interaction_type=keep.interaction_type,
                directed=keep.directed,
                acting_on=keep.acting_on,
            )
    return list(seen.values())


# When two databases disagree on the type of the same pair, we pick the
# more *specific* mode. Higher number = stronger / more informative.
_TYPE_PRIORITY: dict[str, int] = {
    "interaction": 0,
    "association": 1,
    "binding": 2,
    "reaction": 3,
    "expression": 4,
    "ptmod": 5,
    "catalysis": 6,
    "inhibition": 7,
    "activation": 7,
}


def _type_priority(t: str) -> int:
    return _TYPE_PRIORITY.get((t or "").lower(), 0)


def _to_float(v: object) -> float:
    try:
        if v is None:
            return 0.0
        return float(v)
    except (TypeError, ValueError):
        return 0.0


def _chunked(items: list[str], n: int) -> Iterator[list[str]]:
    for i in range(0, len(items), n):
        yield items[i : i + n]


def _merge_typed(base: list[Edge], typed: list[Edge]) -> list[Edge]:
    """Fold STRING ``/actions`` typing into the existing edge list.

    For each edge in ``base``, if a ``typed`` edge exists for the same
    unordered pair, copy ``interaction_type`` / ``directed`` / ``acting_on``
    onto the base edge (taking the higher-priority type if the base edge
    already has one). Typed pairs that aren't already present in ``base``
    are appended as new edges -- they're real interactions that the
    ``/network`` endpoint dropped below the score cutoff but are still
    informative now that we know their mode.
    """
    if not typed:
        return list(base)
    by_pair: dict[frozenset[str], Edge] = {
        frozenset({e.a, e.b}): e for e in typed
    }
    out: list[Edge] = []
    seen_pairs: set[frozenset[str]] = set()
    for e in base:
        key = frozenset({e.a, e.b})
        seen_pairs.add(key)
        t = by_pair.get(key)
        if t is None:
            out.append(e)
            continue
        if _type_priority(t.interaction_type) > _type_priority(e.interaction_type):
            new_type = t.interaction_type
            new_directed = t.directed
            new_acting = t.acting_on
        else:
            new_type = e.interaction_type
            new_directed = e.directed or t.directed
            new_acting = e.acting_on or t.acting_on
        out.append(
            Edge(
                a=e.a,
                b=e.b,
                source=e.source,
                score=e.score,
                channel=e.channel,
                interaction_type=new_type,
                directed=new_directed,
                acting_on=new_acting,
            )
        )
    for key, t in by_pair.items():
        if key in seen_pairs:
            continue
        out.append(t)
    return out


def _dedupe_edges(edges: list[Edge]) -> list[Edge]:
    seen: dict[tuple[str, str], Edge] = {}
    for e in edges:
        a, b = sorted((e.a, e.b))
        key = (a, b)
        keep = seen.get(key)
        if keep is None or e.score > keep.score:
            seen[key] = Edge(
                a=a,
                b=b,
                source=e.source,
                score=e.score,
                channel=e.channel,
                interaction_type=e.interaction_type,
                directed=e.directed,
                acting_on=e.acting_on,
            )
    return list(seen.values())


# ─────────────────────────────────────────────────────────────────────────
# Reactome fetcher (by gene; UniProt mapping handled inline)
# ─────────────────────────────────────────────────────────────────────────


def fetch_reactome_edges(
    genes: list[str],
    *,
    cache: NetworkCache,
    timeout_s: float = 30.0,
    accession_map: dict[str, str] | None = None,
) -> list[Edge]:
    """Fetch curated direct interactions from Reactome ContentService.

    The ``/interactors/static/molecules/details`` endpoint demands
    UniProt accessions (HGNC symbols return HTTP 404 with
    ``"No interactors found for accession: <symbol>"``), so callers must
    pass ``accession_map`` -- gene symbol → UniProt accession. Each
    interactor row carries ``alias`` (the partner's gene symbol), which
    we use to keep only edges where both endpoints are in our pathway.
    """
    if not genes:
        return []
    cache_key = NetworkCache.make_key(
        "reactome", sorted(set(genes)),
        sorted((accession_map or {}).items()),
    )
    if (hit := cache.get("reactome", cache_key)) is not None:
        logger.info("Reactome cache hit (%d edges)", len(hit))
        return [Edge(**e) for e in hit]  # type: ignore[arg-type]

    gene_set = {g.upper() for g in genes}
    accession_map = {
        k.upper(): v for k, v in (accession_map or {}).items() if v
    }
    accessions = sorted({v for v in accession_map.values() if v})
    acc_to_sym = {v: k for k, v in accession_map.items()}
    if not accessions:
        cache.put("reactome", cache_key, [])
        return []

    edges: list[Edge] = []
    body = "\n".join(accessions)
    try:
        r = requests.post(
            REACTOME_INTERACTORS_API,
            data=body,
            headers={"Content-Type": "text/plain", "accept": "application/json"},
            timeout=timeout_s,
        )
        if r.status_code == 404:
            logger.info("Reactome /details returned 404 (no hits)")
            cache.put("reactome", cache_key, [])
            return []
        r.raise_for_status()
        payload = r.json()
    except Exception as exc:
        logger.warning("Reactome request failed: %s", exc)
        cache.put("reactome", cache_key, [])
        return []

    entities: list[dict[str, object]] = []
    if isinstance(payload, dict) and "entities" in payload:
        entities = payload.get("entities") or []  # type: ignore[assignment]
    elif isinstance(payload, list):
        entities = payload  # type: ignore[assignment]

    for entity in entities:
        a_acc = str(entity.get("acc") or entity.get("identifier") or "")
        a_sym = acc_to_sym.get(a_acc) or str(entity.get("alias") or "").upper()
        if not a_sym or a_sym not in gene_set:
            continue
        for inter in entity.get("interactors") or []:  # type: ignore[union-attr]
            b_acc = str(inter.get("acc") or "")
            b_sym = (
                acc_to_sym.get(b_acc)
                or str(inter.get("alias") or "").upper()
            )
            if not b_sym or b_sym not in gene_set or b_sym == a_sym:
                continue
            score = _to_float(inter.get("score"))
            psi_type = str(inter.get("interactionType") or "").strip().lower()
            # Reactome's /interactors typically returns ``interactionType``
            # as ``None`` for static molecules even though the docs claim
            # PSICQUIC controlled vocabulary; default to ``binding`` when
            # absent (these edges are all curated physical associations).
            interaction_type = _PSICQUIC_TO_TYPE.get(psi_type, "binding")
            edges.append(
                Edge(
                    a=a_sym,
                    b=b_sym,
                    source="REACTOME",
                    score=score,
                    channel="curated",
                    interaction_type=interaction_type,
                )
            )

    edges = _dedupe_edges(edges)
    cache.put("reactome", cache_key, [e.__dict__ for e in edges])
    logger.info("Reactome returned %d unique edges", len(edges))
    return edges


# PSICQUIC controlled-vocabulary terms (lowercased) returned by Reactome's
# ``/interactors/static/molecules/details`` endpoint, mapped onto the same
# vocabulary STRING uses for ``Edge.interaction_type``. Anything not in
# this map falls back to ``binding`` (Reactome's catalog is overwhelmingly
# physical association).
_PSICQUIC_TO_TYPE: dict[str, str] = {
    "physical association": "binding",
    "association": "association",
    "direct interaction": "binding",
    "phosphorylation reaction": "ptmod",
    "dephosphorylation reaction": "ptmod",
    "ubiquitination reaction": "ptmod",
    "cleavage reaction": "catalysis",
    "enzymatic reaction": "catalysis",
    "transcription": "expression",
    "translation regulation": "expression",
    "covalent binding": "binding",
}


# ─────────────────────────────────────────────────────────────────────────
# Enrichr annotations (node tags only; never edges)
# ─────────────────────────────────────────────────────────────────────────


def fetch_enrichr_annotations(
    genes: list[str],
    *,
    cache: NetworkCache,
    libraries: Iterable[str] = ENRICHR_LIBRARIES_DEFAULT,
) -> dict[str, list[str]]:
    """Tag each gene with the Enrichr libraries / sets it belongs to.

    Returns ``{gene -> ["lib::set", ...]}``. Used purely for node styling
    in Cytoscape -- Enrichr is set-membership, not interaction-level.
    """
    if not genes:
        return {}
    libs = tuple(libraries)
    cache_key = NetworkCache.make_key("enrichr", libs)
    cached_libs = cache.get("enrichr", cache_key)
    libs_dict: dict[str, dict[str, list[str]]]
    if cached_libs is not None and isinstance(cached_libs, dict):
        libs_dict = cached_libs  # type: ignore[assignment]
        logger.info("Enrichr libraries cache hit (%d libs)", len(libs_dict))
    else:
        try:
            import gseapy
        except ImportError:  # pragma: no cover
            logger.warning("gseapy not available -- skipping Enrichr annotations")
            return {}
        libs_dict = {}
        for lib in libs:
            try:
                got = gseapy.get_library(name=lib, organism="Human")
                libs_dict[lib] = {k: list(v) for k, v in got.items()}
                logger.info("  Loaded Enrichr lib %s (%d sets)", lib, len(got))
            except Exception as exc:
                logger.warning("  Enrichr lib %s failed: %s", lib, exc)
        cache.put("enrichr", cache_key, libs_dict)

    annotations: dict[str, list[str]] = {g.upper(): [] for g in genes}
    gene_set = set(annotations)
    for lib_name, sets in libs_dict.items():
        for set_name, members in sets.items():
            members_up = {str(m).upper() for m in members}
            hits = gene_set & members_up
            for g in hits:
                annotations[g].append(f"{lib_name}::{set_name}")
    return annotations


# ─────────────────────────────────────────────────────────────────────────
# UniProt + GO-CC compartments
# ─────────────────────────────────────────────────────────────────────────


def _load_compartment_aliases(path: Path | None = None) -> dict[str, list[str]]:
    p = Path(path) if path else DEFAULT_ALIAS_PATH
    if not p.is_file():
        logger.warning("compartment alias file missing: %s", p)
        return {NUCLEUS: [], CYTOPLASM: [], EXTRACELLULAR: []}
    with p.open("r", encoding="utf-8") as f:
        body = json.load(f)
    return {k: list(v) for k, v in body.items() if not k.startswith("_")}


def fetch_subcellular_compartments(
    genes: list[str],
    *,
    cache: NetworkCache,
    aliases_path: Path | None = None,
    timeout_s: float = 20.0,
) -> dict[str, str]:
    """Resolve each gene to one of NUCLEUS / CYTOPLASM / EXTRACELLULAR / UNKNOWN."""
    if not genes:
        return {}
    aliases = _load_compartment_aliases(aliases_path)
    out: dict[str, str] = {}
    for gene in sorted({g.upper() for g in genes}):
        cache_key = NetworkCache.make_key("uniprot_loc", gene)
        cached = cache.get("uniprot_loc", cache_key)
        if cached is not None:
            out[gene] = str(cached) or UNKNOWN
            continue
        try:
            r = requests.get(
                UNIPROT_SEARCH_API,
                params={
                    "query": f"gene:{gene} AND organism_id:9606 AND reviewed:true",
                    "fields": "cc_subcellular_location,go_c",
                    "format": "json",
                    "size": 1,
                },
                timeout=timeout_s,
            )
            if r.status_code != 200:
                cache.put("uniprot_loc", cache_key, UNKNOWN)
                out[gene] = UNKNOWN
                continue
            body = r.json()
        except Exception as exc:
            logger.debug("uniprot %s lookup failed: %s", gene, exc)
            cache.put("uniprot_loc", cache_key, UNKNOWN)
            out[gene] = UNKNOWN
            continue

        terms: list[str] = []
        for entry in body.get("results") or []:
            for c in entry.get("comments") or []:
                if c.get("commentType") != "SUBCELLULAR LOCATION":
                    continue
                for loc in c.get("subcellularLocations") or []:
                    name = ((loc.get("location") or {}).get("value") or "").strip()
                    if name:
                        terms.append(name)
            for x in entry.get("uniProtKBCrossReferences") or []:
                if x.get("database") == "GO":
                    val = x.get("id") or ""
                    if val:
                        terms.append(val)
                    for prop in x.get("properties") or []:
                        v = prop.get("value") or ""
                        if v.startswith("C:"):
                            terms.append(v[2:])

        compartment = _classify_compartment(terms, aliases)
        cache.put("uniprot_loc", cache_key, compartment)
        out[gene] = compartment

    counts = {c: sum(1 for v in out.values() if v == c) for c in COMPARTMENTS}
    logger.info("compartments: %s", counts)
    return out


# ─────────────────────────────────────────────────────────────────────────
# UniProt accession + molecule-type classification
# ─────────────────────────────────────────────────────────────────────────


def fetch_uniprot_accessions(
    genes: list[str],
    *,
    cache: NetworkCache,
    timeout_s: float = 20.0,
) -> dict[str, str]:
    """Resolve each gene symbol to a single primary UniProt accession.

    Reactome's ``/interactors`` endpoint demands UniProt accessions, so
    we cache one HGNC-symbol → accession lookup per gene. Reviewed
    (Swiss-Prot) entries are preferred. Genes that don't resolve are
    omitted (caller filters by gene set).
    """
    if not genes:
        return {}
    out: dict[str, str] = {}
    for gene in sorted({g.upper() for g in genes}):
        cache_key = NetworkCache.make_key("uniprot_acc", gene)
        cached = cache.get("uniprot_acc", cache_key)
        if cached is not None:
            if cached:
                out[gene] = str(cached)
            continue
        try:
            r = requests.get(
                UNIPROT_SEARCH_API,
                params={
                    "query": (
                        f"gene_exact:{gene} AND organism_id:9606 "
                        "AND reviewed:true"
                    ),
                    "fields": "accession",
                    "format": "json",
                    "size": 1,
                },
                timeout=timeout_s,
            )
            if r.status_code != 200:
                cache.put("uniprot_acc", cache_key, "")
                continue
            body = r.json()
        except Exception as exc:
            logger.debug("uniprot accession lookup %s failed: %s", gene, exc)
            cache.put("uniprot_acc", cache_key, "")
            continue
        results = body.get("results") or []
        if not results:
            cache.put("uniprot_acc", cache_key, "")
            continue
        acc = str(results[0].get("primaryAccession") or "")
        cache.put("uniprot_acc", cache_key, acc)
        if acc:
            out[gene] = acc
    logger.info(
        "uniprot accessions: resolved %d/%d gene symbols",
        len(out), len({g.upper() for g in genes}),
    )
    return out


# Molecule-type classification keys are evaluated in priority order so
# that the most pathway-distinctive trait wins. Rules are applied in
# three tiers:
#
#   1. Strong cytoskeletal (Myosin / Actin-binding / Intermediate
#      filament): wins outright so a virus-receptor-tagged myosin like
#      MYH10 doesn't mis-bucket as a receptor.
#   2. Functional enzyme/regulator classes (growth factor, receptor,
#      kinase, phosphatase, GTPase, protease): the typical signaling
#      bucketing.
#   3. Secondary cytoskeletal traits (Cell junction, Cadherin, Desmosome)
#      which catch desmoplakin / cadherin-class proteins; only applied
#      after enzyme classes so kinases that also live at cell junctions
#      (e.g. PDPK1) keep their kinase shape.
#   4. Transcription factor (DNA-binding / Transcription regulation): the
#      remaining DNA-binding regulators.
#   5. Tertiary cytoskeletal ("Cytoskeleton" / "Cell adhesion"): broad
#      backup before falling through to "other".
#
# Rules avoid the catch-all "Hydrolase" keyword because it overlaps with
# actin's ATP-hydrolysis activity and would mis-bucket actins.
_MOLECULE_TYPE_RULES: tuple[tuple[str, frozenset[str]], ...] = (
    ("cytoskeletal", frozenset({
        "Myosin", "Actin-binding", "Intermediate filament",
    })),
    ("growth_factor", frozenset({"Growth factor", "Cytokine", "Hormone"})),
    ("receptor", frozenset({"Receptor", "G-protein coupled receptor"})),
    ("kinase", frozenset({
        "Kinase", "Serine/threonine-protein kinase",
        "Tyrosine-protein kinase",
    })),
    ("phosphatase", frozenset({"Protein phosphatase"})),
    ("gtpase", frozenset({"GTP-binding"})),
    ("protease", frozenset({
        "Protease", "Metalloprotease", "Serine protease",
        "Aspartyl protease", "Cysteine protease", "Threonine protease",
    })),
    ("cytoskeletal", frozenset({
        "Cell junction", "Cadherin", "Desmosome",
    })),
    ("transcription_factor", frozenset({
        "Transcription regulation", "Activator", "Repressor",
        "DNA-binding",
    })),
    ("cytoskeletal", frozenset({
        "Cytoskeleton", "Cell adhesion",
    })),
)

_MOLECULE_TYPE_TO_SHAPE: dict[str, str] = {
    "growth_factor": "OCTAGON",
    "receptor": "TRIANGLE",
    "transcription_factor": "ROUND_RECTANGLE",
    "kinase": "DIAMOND",
    "phosphatase": "HEXAGON",
    "gtpase": "PARALLELOGRAM",
    "protease": "VEE",
    "cytoskeletal": "ELLIPSE",
    "other": "ELLIPSE",
}


def _classify_molecule_type(keywords: Iterable[str]) -> str:
    kw_set = {k for k in keywords if k}
    for mtype, rule_set in _MOLECULE_TYPE_RULES:
        if kw_set & rule_set:
            return mtype
    return "other"


def fetch_molecule_types(
    genes: list[str],
    *,
    cache: NetworkCache,
    timeout_s: float = 20.0,
) -> dict[str, str]:
    """Classify each gene by its principal molecule type (kinase, TF, ...).

    Uses UniProt's ``keyword`` field as the source of truth; the result
    drives both the ``molecule_type`` node attribute (for downstream
    audit) and the ``shape`` graphics attribute (so Cytoscape draws
    kinases as diamonds, TFs as rounded rectangles, etc.).
    """
    if not genes:
        return {}
    out: dict[str, str] = {}
    for gene in sorted({g.upper() for g in genes}):
        cache_key = NetworkCache.make_key("uniprot_kw", gene)
        cached = cache.get("uniprot_kw", cache_key)
        if cached is not None and isinstance(cached, list):
            out[gene] = _classify_molecule_type(cached)
            continue
        try:
            r = requests.get(
                UNIPROT_SEARCH_API,
                params={
                    "query": (
                        f"gene_exact:{gene} AND organism_id:9606 "
                        "AND reviewed:true"
                    ),
                    "fields": "keyword",
                    "format": "json",
                    "size": 1,
                },
                timeout=timeout_s,
            )
            if r.status_code != 200:
                cache.put("uniprot_kw", cache_key, [])
                out[gene] = "other"
                continue
            body = r.json()
        except Exception as exc:
            logger.debug("uniprot keyword lookup %s failed: %s", gene, exc)
            cache.put("uniprot_kw", cache_key, [])
            out[gene] = "other"
            continue
        names: list[str] = []
        for entry in body.get("results") or []:
            for kw in entry.get("keywords") or []:
                name = kw.get("name") or kw.get("value")
                if name:
                    names.append(str(name))
        cache.put("uniprot_kw", cache_key, names)
        out[gene] = _classify_molecule_type(names)
    counts: dict[str, int] = {}
    for v in out.values():
        counts[v] = counts.get(v, 0) + 1
    logger.info("molecule types: %s", counts)
    return out


def _classify_compartment(terms: Iterable[str], aliases: dict[str, list[str]]) -> str:
    """First-match-wins classifier; matches case-insensitively as substrings."""
    if not terms:
        return UNKNOWN
    blob = " | ".join(t.lower() for t in terms if t)
    for compartment in (NUCLEUS, EXTRACELLULAR, CYTOPLASM):
        for needle in aliases.get(compartment, []):
            if needle.lower() in blob:
                return compartment
    return UNKNOWN


# ─────────────────────────────────────────────────────────────────────────
# deltaBeta map
# ─────────────────────────────────────────────────────────────────────────


# Strict header patterns that almost always denote a gene-identifier column,
# not a numeric value column. Matched case-insensitively against the trimmed
# column name. Used by ``detect_numeric_columns`` so files like
# ``Gene,delta_beta`` (where ``Gene`` actually holds Entrez IDs that float()
# happily parses) don't have ``Gene`` proposed as the value column.
_ID_COLUMN_NAME_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"^(gene|symbol|hgnc|entrez|ensembl|uniprot|name)$", re.IGNORECASE),
    re.compile(r"^(gene|hgnc|entrez|ensembl|uniprot)[_\s\-]?id$", re.IGNORECASE),
    re.compile(
        r"^(gene|hgnc|entrez|ensembl|uniprot)[_\s\-]?(symbol|symbols|name|names)$",
        re.IGNORECASE,
    ),
    re.compile(r"^id$", re.IGNORECASE),
)


def _looks_like_id_column(name: str, *, sample_values: Iterable[str] = ()) -> bool:
    """Return ``True`` when a column almost certainly holds gene identifiers.

    Two independent signals fire:

    * **Header name** matches one of the strict patterns in
      :data:`_ID_COLUMN_NAME_PATTERNS` (e.g. ``Gene``, ``Symbol``,
      ``Entrez_ID``, ``ensembl_gene_id``).
    * **Value shape**: ≥90 % of the non-blank sample values look like
      Ensembl gene IDs or UniProt accessions. (Bare integers are *not*
      flagged on shape alone -- they're ambiguous between Entrez IDs and
      legitimate count/index columns.)
    """
    n = (name or "").strip()
    if any(p.match(n) for p in _ID_COLUMN_NAME_PATTERNS):
        return True
    nonblank = [v.strip() for v in sample_values if v and v.strip()]
    if not nonblank:
        return False
    id_shaped = sum(
        1 for v in nonblank if _ENSEMBL_GENE_RE.match(v) or _UNIPROT_RE.match(v)
    )
    return id_shaped / len(nonblank) >= 0.9


def detect_numeric_columns(
    file: str | Path,
    *,
    exclude_id_like: bool = True,
) -> list[str]:
    """Return numeric column names from a CSV/TSV (best-effort header sniff).

    Both float-shaped and integer-shaped columns are recognized as numeric
    (e.g. ``"-0.31"`` and ``"42"`` both qualify). When ``exclude_id_like``
    is true (the default), columns whose name or values strongly suggest
    a gene-identifier column are dropped -- so a file like
    ``Gene,delta_beta`` won't propose ``Gene`` (whose Entrez IDs parse
    fine as floats) as the value column.

    Within the remaining set, columns containing at least one decimal
    /scientific-notation value are returned **before** integer-only
    columns, since for delta-beta / score / fold-change tables the float
    column is overwhelmingly the desired one.
    """
    p = Path(file)
    if not p.is_file():
        raise FileNotFoundError(p)
    sep = "\t" if p.suffix.lower() in {".tsv", ".tab"} else ","
    sample_rows: list[dict[str, str]] = []
    with p.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=sep)
        if not reader.fieldnames:
            return []
        for i, row in enumerate(reader):
            sample_rows.append(row)
            if i >= 200:
                break
    floats: list[str] = []
    ints: list[str] = []
    for col in reader.fieldnames or []:
        ok = 0
        nz = 0
        has_decimal = False
        sample_values: list[str] = []
        for r in sample_rows:
            v = (r.get(col) or "").strip()
            if not v:
                continue
            nz += 1
            sample_values.append(v)
            try:
                float(v)
            except ValueError:
                continue
            ok += 1
            if "." in v or "e" in v.lower():
                has_decimal = True
        if nz == 0 or ok / nz < 0.9:
            continue
        if exclude_id_like and _looks_like_id_column(col, sample_values=sample_values):
            continue
        (floats if has_decimal else ints).append(col)
    return floats + ints


def read_deltabeta_map(
    file: str | Path,
    *,
    value_column: str | None = None,
    gene_column: str | None = None,
    email: str | None = None,
    api_key: str | None = None,
    normalize_ids: bool = True,
) -> dict[str, float]:
    """Read a gene → deltaBeta map (CSV/TSV).

    The gene column is auto-detected: prefers an explicit ``gene_column`` arg,
    otherwise the first column whose name (case-insensitive) is one of
    ``Gene``, ``Symbol``, ``HGNC``. ``value_column`` may be omitted, in which
    case the first non-ID-like numeric column is used (see
    :func:`detect_numeric_columns`).

    When ``normalize_ids`` is true (default), gene tokens are run through
    :func:`normalize_gene_list` so the returned map is keyed by HGNC
    symbols regardless of whether the source file used Entrez IDs,
    Ensembl gene IDs, or UniProt accessions. This mirrors what
    :func:`parse_pathways_from_output` already does on the pathway-side,
    so the two sides will actually intersect at build time. Tokens that
    fail to resolve are silently dropped (and counted in the audit log).
    """
    p = Path(file)
    if not p.is_file():
        raise FileNotFoundError(p)
    sep = "\t" if p.suffix.lower() in {".tsv", ".tab"} else ","
    raw_pairs: list[tuple[str, float]] = []
    with p.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=sep)
        if not reader.fieldnames:
            return {}
        # Some TSVs have trailing delimiters, which `csv.DictReader` converts
        # into empty-string fieldnames. Ignore those for column picking.
        fieldnames = [c for c in (reader.fieldnames or []) if c and c.strip()]
        gene_col = gene_column or _pick_column(
            fieldnames, ("Gene", "Symbol", "HGNC", "gene", "symbol"),
        )
        if gene_col is None:
            gene_col = fieldnames[0] if fieldnames else (reader.fieldnames[0] if reader.fieldnames else "")
        if value_column is None:
            numeric = detect_numeric_columns(p)
            value_column = numeric[0] if numeric else None
        if value_column is None:
            logger.warning(
                "read_deltabeta_map: no numeric value column found in %s; "
                "continuing without deltaBeta annotations",
                p,
            )
            return {}
        for raw in reader:
            g = (raw.get(gene_col) or "").strip()
            v = (raw.get(value_column) or "").strip()
            if not g or not v:
                continue
            try:
                raw_pairs.append((g, float(v)))
            except ValueError:
                continue

    if not raw_pairs:
        logger.info(
            "read_deltabeta_map: 0 entries from %s (col=%s)", p, value_column,
        )
        return {}

    if not normalize_ids:
        out = {g.upper(): val for g, val in raw_pairs}
        logger.info(
            "read_deltabeta_map: %d entries from %s (col=%s, normalize=off)",
            len(out), p, value_column,
        )
        return out

    tokens = [g for g, _ in raw_pairs]
    _, alias_map = normalize_gene_list(tokens, email=email, api_key=api_key)

    out: dict[str, float] = {}
    unresolved = 0
    duplicates = 0
    for g, val in raw_pairs:
        sym = (alias_map.get(g) or "").upper()
        if not sym:
            unresolved += 1
            continue
        if sym in out:
            duplicates += 1
        out[sym] = val
    logger.info(
        "read_deltabeta_map: %d entries from %s (col=%s, gene_col=%s, "
        "%d unresolved IDs dropped, %d duplicates last-wins)",
        len(out), p, value_column, gene_col, unresolved, duplicates,
    )
    return out


# ─────────────────────────────────────────────────────────────────────────
# Graph assembly + layout
# ─────────────────────────────────────────────────────────────────────────


def build_graph(
    genes: list[str],
    edges: list[Edge],
    *,
    deltabeta: dict[str, float],
    annotations: dict[str, list[str]],
    compartments: dict[str, str],
    molecule_types: dict[str, str] | None = None,
    invert_for_methylation: bool = True,
) -> "object":
    """Construct a ``networkx.Graph`` populated with node + edge attributes."""
    import networkx as nx

    mtypes = molecule_types or {}
    g = nx.Graph()
    for gene in genes:
        gene_u = gene.upper()
        delta = deltabeta.get(gene_u)
        activation = -delta if (delta is not None and invert_for_methylation) else delta
        mtype = mtypes.get(gene_u, "other")
        g.add_node(
            gene_u,
            kind="gene",
            # Store ``None`` (not ``""``) for missing values so downstream
            # XGMML / CYJS writers can emit a real numeric column instead
            # of a sometimes-numeric / sometimes-empty-string column.
            deltaBeta=float(delta) if delta is not None else None,
            activationDelta=float(activation) if activation is not None else None,
            compartment=compartments.get(gene_u, UNKNOWN),
            molecule_type=mtype,
            shape=_MOLECULE_TYPE_TO_SHAPE.get(mtype, "ELLIPSE"),
            tags=annotations.get(gene_u, []),
        )
    for e in edges:
        a, b = e.a.upper(), e.b.upper()
        if a not in g or b not in g:
            continue
        if g.has_edge(a, b):
            existing = g[a][b]
            if e.score > existing.get("score", 0.0):
                existing["score"] = e.score
                existing["source_db"] = e.source
                existing["channel"] = e.channel
            sources = set(existing.get("sources", "").split("|")) if existing.get("sources") else set()
            sources.add(e.source)
            existing["sources"] = "|".join(sorted(s for s in sources if s))
            if _type_priority(e.interaction_type) > _type_priority(
                existing.get("interaction_type", "interaction")
            ):
                existing["interaction_type"] = e.interaction_type
                existing["directed"] = bool(e.directed)
                existing["acting_on"] = e.acting_on or ""
            elif e.directed and not existing.get("directed"):
                existing["directed"] = True
                existing["acting_on"] = e.acting_on or existing.get("acting_on", "")
        else:
            g.add_edge(
                a, b,
                source_db=e.source,
                score=e.score,
                channel=e.channel,
                sources=e.source,
                interaction_type=e.interaction_type,
                directed=bool(e.directed),
                acting_on=e.acting_on or "",
            )
    return g


def apply_compartment_layout(
    g: "object",
    *,
    width: float = 2400.0,
    band_height: float = 600.0,
    band_pad: float = 30.0,
    seed: int = 42,
) -> None:
    """Position nodes into 3 horizontal bands (extracellular / cyto / nucleus).

    Mutates ``g`` in place; sets ``x`` and ``y`` attributes on every gene
    node. Also inserts two non-interactive ``RECTANGLE`` membrane glyphs
    between bands.
    """
    import networkx as nx  # type: ignore

    bands: dict[str, list[str]] = {
        EXTRACELLULAR: [],
        CYTOPLASM: [],
        NUCLEUS: [],
    }
    for n, d in list(g.nodes(data=True)):
        if d.get("kind") != "gene":
            continue
        c = d.get("compartment", UNKNOWN)
        if c == NUCLEUS:
            bands[NUCLEUS].append(n)
        elif c == EXTRACELLULAR:
            bands[EXTRACELLULAR].append(n)
        else:
            bands[CYTOPLASM].append(n)

    y_top = 0.0
    y_mid = band_height + band_pad
    y_bot = 2 * (band_height + band_pad)
    band_y = {EXTRACELLULAR: y_top, CYTOPLASM: y_mid, NUCLEUS: y_bot}

    for compartment, nodes in bands.items():
        if not nodes:
            continue
        sub = g.subgraph(nodes).copy()
        if sub.number_of_nodes() == 1:
            pos = {nodes[0]: (0.5, 0.5)}
        else:
            pos = nx.spring_layout(sub, seed=seed)
        ymin = band_y[compartment] - band_height / 2 + band_pad
        ymax = band_y[compartment] + band_height / 2 - band_pad
        x_extent = width - 2 * band_pad
        x_min, x_max = -x_extent / 2, x_extent / 2
        for n, (px, py) in pos.items():
            x_norm = (px + 1) / 2 if -1.0 <= px <= 1.0 else px
            y_norm = (py + 1) / 2 if -1.0 <= py <= 1.0 else py
            x = x_min + x_norm * x_extent
            y_clamped = ymin + y_norm * (ymax - ymin)
            g.nodes[n]["x"] = float(x)
            g.nodes[n]["y"] = float(y_clamped)

    glyphs = (
        ("__plasma_membrane__", "Plasma Membrane", (y_top + y_mid) / 2),
        ("__nuclear_membrane__", "Nuclear Membrane", (y_mid + y_bot) / 2),
    )
    for nid, label, y in glyphs:
        g.add_node(
            nid,
            kind="membrane",
            label=label,
            shape="RECTANGLE",
            x=0.0,
            y=float(y),
            width=float(width),
            height=8.0,
            interactive=False,
            compartment="MEMBRANE",
        )


# ─────────────────────────────────────────────────────────────────────────
# XGMML / CYJS writers
# ─────────────────────────────────────────────────────────────────────────


def _is_finite(v: float) -> bool:
    return v == v and v not in (float("inf"), float("-inf"))


def _lerp_hex(a: str, b: str, t: float) -> str:
    """Linear-interpolate between two ``#rrggbb`` colors."""
    ar, ag, ab = int(a[1:3], 16), int(a[3:5], 16), int(a[5:7], 16)
    br, bg, bb = int(b[1:3], 16), int(b[3:5], 16), int(b[5:7], 16)
    r = round(ar + (br - ar) * t)
    g = round(ag + (bg - ag) * t)
    b_ = round(ab + (bb - ab) * t)
    return f"#{r:02x}{g:02x}{b_:02x}"


def _gradient_hex(t: float | None) -> str:
    """Three-stop gradient: orange (-1) → near-white (0) → blue (+1)."""
    if t is None:
        return "#cccccc"
    t = max(-1.0, min(1.0, t))
    if t < 0:
        return _lerp_hex("#f5f5f5", "#e66100", -t)
    return _lerp_hex("#f5f5f5", "#1f77b4", t)


def _node_fill(d: dict, vmax: float) -> str:
    """Pick a node fill color from its activationDelta, scaled by ``vmax``."""
    v = d.get("activationDelta")
    if not isinstance(v, (int, float)) or isinstance(v, bool) or not _is_finite(float(v)):
        return "#cccccc"
    if vmax <= 0:
        return "#f5f5f5"
    return _gradient_hex(float(v) / vmax)


def _activation_vmax(g: "object") -> float:
    """Symmetric magnitude used to normalize the activation gradient."""
    mags: list[float] = []
    for _, d in g.nodes(data=True):  # type: ignore[attr-defined]
        v = d.get("activationDelta")
        if isinstance(v, (int, float)) and not isinstance(v, bool) and _is_finite(float(v)):
            mags.append(abs(float(v)))
    return max(mags) if mags else 1.0


def _annotate_gradient_t(g: "object", vmax: float) -> None:
    """Persist per-node ``gradient_t`` so Cytoscape's continuous mapping
    UI can reproduce the gradient on its own.
    """
    g.graph["activation_vmax"] = float(vmax)  # type: ignore[attr-defined]
    if vmax <= 0:
        return
    for _, d in g.nodes(data=True):  # type: ignore[attr-defined]
        v = d.get("activationDelta")
        if isinstance(v, (int, float)) and not isinstance(v, bool) and _is_finite(float(v)):
            d["gradient_t"] = float(v) / vmax


def _emit_att(parent: ET.Element, name: str, value: object) -> None:
    """Emit an XGMML ``<att>`` with the right ``type=`` for Cytoscape.

    Cytoscape uses the ``type`` attribute to decide whether a column is
    numeric (and therefore eligible for continuous mappings) versus a
    string column. Without it, all our ``deltaBeta`` / ``score`` columns
    end up as strings, which is why the original prototype showed
    "numerical values defined as string".
    """
    if value is None:
        return
    if isinstance(value, bool):
        ET.SubElement(
            parent, "att", name=name, type="boolean", value=str(value).lower(),
        )
    elif isinstance(value, int) and not isinstance(value, bool):
        ET.SubElement(parent, "att", name=name, type="integer", value=repr(value))
    elif isinstance(value, float):
        if not _is_finite(value):
            return
        ET.SubElement(parent, "att", name=name, type="real", value=repr(value))
    elif isinstance(value, list):
        ET.SubElement(
            parent, "att", name=name, type="string",
            value=";".join(str(x) for x in value),
        )
    else:
        ET.SubElement(parent, "att", name=name, type="string", value=str(value))


# Edge graphics colors keyed by interaction type. Picked so activation /
# inhibition stand out visually from the bulk physical-association edges.
_EDGE_TYPE_FILL: dict[str, str] = {
    "activation": "#2ca02c",
    "inhibition": "#d62728",
    "binding": "#7f7f7f",
    "catalysis": "#9467bd",
    "ptmod": "#9467bd",
    "expression": "#1f77b4",
    "reaction": "#1f77b4",
    "association": "#bdbdbd",
    "interaction": "#bdbdbd",
}


def _edge_fill(interaction_type: str) -> str:
    return _EDGE_TYPE_FILL.get((interaction_type or "").lower(), "#bdbdbd")


def _edge_target_arrow(interaction_type: str) -> str:
    """XGMML graphics ``targetArrow`` glyph keyed by interaction type."""
    t = (interaction_type or "").lower()
    if t == "inhibition":
        return "T"
    if t == "activation":
        return "Delta"
    return "0"


def write_xgmml(g: "object", out_path: str | Path) -> Path:
    """Write a Cytoscape-compatible XGMML file with embedded coordinates."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    vmax = _activation_vmax(g)
    _annotate_gradient_t(g, vmax)

    root = ET.Element(
        "graph",
        {
            "label": out.stem,
            "directed": "0",
            "xmlns": "http://www.cs.rpi.edu/XGMML",
        },
    )
    _emit_att(root, "activation_vmax", float(vmax))

    for n, d in g.nodes(data=True):
        node = ET.SubElement(root, "node", id=str(n), label=str(d.get("label", n)))
        graphics_attrs = {
            "x": f"{float(d.get('x', 0.0)):.2f}",
            "y": f"{float(d.get('y', 0.0)):.2f}",
            "type": d.get("shape", "ELLIPSE"),
            "fill": _node_fill(d, vmax),
        }
        if d.get("kind") == "membrane":
            graphics_attrs["w"] = f"{float(d.get('width', 1200)):.2f}"
            graphics_attrs["h"] = f"{float(d.get('height', 8)):.2f}"
            graphics_attrs["fill"] = "#cccccc"
        ET.SubElement(node, "graphics", graphics_attrs)
        for k, v in d.items():
            if k in {"x", "y", "shape", "label", "width", "height"}:
                continue
            _emit_att(node, str(k), v)

    for a, b, d in g.edges(data=True):
        interaction_type = str(d.get("interaction_type", "interaction"))
        directed = bool(d.get("directed", False))
        edge = ET.SubElement(root, "edge", source=str(a), target=str(b))
        graphics: dict[str, str] = {
            "width": "2.0",
            "fill": _edge_fill(interaction_type),
        }
        arrow = _edge_target_arrow(interaction_type)
        if directed and arrow != "0":
            graphics["targetArrow"] = arrow
        ET.SubElement(edge, "graphics", graphics)
        for k, v in d.items():
            _emit_att(edge, str(k), v)

    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    tree.write(out, encoding="utf-8", xml_declaration=True)
    return out


def write_vizmap_xml(g: "object", out_path: str | Path) -> Path:
    """Write a Cytoscape ``vizmap.xml`` style sidecar.

    XGMML's per-node ``<graphics fill="…">`` is treated by Cytoscape as a
    bypass override -- it doesn't surface in the Style panel as a
    Continuous Mapping. To get the gradient + per-type shapes + edge
    colors to show up as proper data-driven mappings, the user imports
    this style file via ``File → Import → Styles from File…``.
    """
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    vmax = float(g.graph.get("activation_vmax", _activation_vmax(g)))  # type: ignore[attr-defined]
    if vmax <= 0:
        vmax = 1.0

    root = ET.Element("vizmap", documentVersion="3.0", id="post-IPA-network")
    style = ET.SubElement(root, "visualStyle", name="post-IPA-network")

    network = ET.SubElement(style, "network")
    ET.SubElement(
        network, "visualProperty",
        default="#ffffff", name="NETWORK_BACKGROUND_PAINT",
    )

    node = ET.SubElement(style, "node")
    ET.SubElement(node, "visualProperty", default="40.0", name="NODE_SIZE")
    ET.SubElement(
        node, "visualProperty", default="#000000", name="NODE_LABEL_COLOR",
    )

    shape_vp = ET.SubElement(
        node, "visualProperty", default="ELLIPSE", name="NODE_SHAPE",
    )
    shape_disc = ET.SubElement(
        shape_vp, "discreteMapping",
        attributeName="molecule_type", attributeType="string",
    )
    for mtype, shape in _MOLECULE_TYPE_TO_SHAPE.items():
        ET.SubElement(
            shape_disc, "discreteMappingEntry",
            attributeValue=mtype, value=shape,
        )

    fill_vp = ET.SubElement(
        node, "visualProperty",
        default="#cccccc", name="NODE_FILL_COLOR",
    )
    fill_cont = ET.SubElement(
        fill_vp, "continuousMapping",
        attributeName="activationDelta", attributeType="float",
    )
    for attr_v, color in (
        (-vmax, "#e66100"),
        (0.0, "#f5f5f5"),
        (vmax, "#1f77b4"),
    ):
        ET.SubElement(
            fill_cont, "continuousMappingPoint",
            attrValue=repr(attr_v),
            equalValue=color, greaterValue=color, lesserValue=color,
        )

    edge = ET.SubElement(style, "edge")
    ET.SubElement(edge, "visualProperty", default="2.0", name="EDGE_WIDTH")
    color_vp = ET.SubElement(
        edge, "visualProperty",
        default="#bdbdbd", name="EDGE_STROKE_UNSELECTED_PAINT",
    )
    color_disc = ET.SubElement(
        color_vp, "discreteMapping",
        attributeName="interaction_type", attributeType="string",
    )
    for itype, fill in _EDGE_TYPE_FILL.items():
        ET.SubElement(
            color_disc, "discreteMappingEntry",
            attributeValue=itype, value=fill,
        )
    arrow_vp = ET.SubElement(
        edge, "visualProperty",
        default="NONE", name="EDGE_TARGET_ARROW_SHAPE",
    )
    arrow_disc = ET.SubElement(
        arrow_vp, "discreteMapping",
        attributeName="interaction_type", attributeType="string",
    )
    for itype, arrow in (
        ("activation", "DELTA"),
        ("inhibition", "T"),
    ):
        ET.SubElement(
            arrow_disc, "discreteMappingEntry",
            attributeValue=itype, value=arrow,
        )

    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    tree.write(out, encoding="utf-8", xml_declaration=True)
    return out


def write_cyjs(g: "object", out_path: str | Path) -> Path:
    """Write a Cytoscape.js JSON ``cyjs`` companion file."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    vmax = _activation_vmax(g)
    _annotate_gradient_t(g, vmax)
    nodes = []
    for n, d in g.nodes(data=True):
        data: dict[str, object] = {"id": str(n), "name": str(n)}
        for k, v in d.items():
            if k in {"x", "y"}:
                continue
            if v is None:
                continue
            if isinstance(v, list):
                data[k] = list(v)
            else:
                data[k] = v
        nodes.append(
            {
                "data": data,
                "position": {
                    "x": float(d.get("x", 0.0)),
                    "y": float(d.get("y", 0.0)),
                },
            }
        )
    edges = []
    for i, (a, b, d) in enumerate(g.edges(data=True)):
        data = {"id": f"e{i}", "source": str(a), "target": str(b)}
        for k, v in d.items():
            if v is None:
                continue
            data[k] = list(v) if isinstance(v, list) else v
        edges.append({"data": data})
    body = {
        "format_version": "1.0",
        "generated_by": "post-IPA-sorter:network_construction",
        "activation_vmax": float(vmax),
        "elements": {"nodes": nodes, "edges": edges},
    }
    with out.open("w", encoding="utf-8") as f:
        json.dump(body, f, indent=2)
    return out


# ─────────────────────────────────────────────────────────────────────────
# Audit TSVs
# ─────────────────────────────────────────────────────────────────────────


def write_audit_tables(g: "object", out_dir: Path) -> tuple[Path, Path]:
    nodes_path = out_dir / "network_nodes.tsv"
    edges_path = out_dir / "network_edges.tsv"
    out_dir.mkdir(parents=True, exist_ok=True)

    with nodes_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            [
                "id", "kind", "compartment", "molecule_type", "shape",
                "x", "y", "deltaBeta", "activationDelta", "tags",
            ]
        )
        for n, d in g.nodes(data=True):
            tags = d.get("tags") or []
            w.writerow(
                [
                    n,
                    d.get("kind", ""),
                    d.get("compartment", ""),
                    d.get("molecule_type", ""),
                    d.get("shape", ""),
                    f"{float(d.get('x', 0.0)):.2f}",
                    f"{float(d.get('y', 0.0)):.2f}",
                    _audit_num(d.get("deltaBeta")),
                    _audit_num(d.get("activationDelta")),
                    ";".join(map(str, tags)) if isinstance(tags, list) else str(tags),
                ]
            )

    with edges_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            [
                "a", "b", "source_db", "score", "channel", "sources",
                "interaction_type", "directed", "acting_on",
            ]
        )
        for a, b, d in g.edges(data=True):
            w.writerow(
                [
                    a, b,
                    d.get("source_db", ""),
                    d.get("score", ""),
                    d.get("channel", ""),
                    d.get("sources", ""),
                    d.get("interaction_type", "interaction"),
                    "true" if d.get("directed") else "false",
                    d.get("acting_on", ""),
                ]
            )
    return nodes_path, edges_path


def _audit_num(v: object) -> str:
    """Render a numeric audit-table cell so empties don't masquerade as 0."""
    if v is None:
        return ""
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        if not _is_finite(float(v)):
            return ""
        return repr(float(v))
    return str(v)


# ─────────────────────────────────────────────────────────────────────────
# Causal reconstruction artifacts
# ─────────────────────────────────────────────────────────────────────────

_CAUSAL_EDGE_COLUMNS: tuple[str, ...] = (
    "a",
    "interaction_type",
    "directed",
    "acting_on",
    "b",
    "sign",
    "source_tier",
    "confidence",
    "conflict_flag",
    "conflict_note",
)

_CAUSAL_TYPES: frozenset[str] = frozenset(
    {
        "activation",
        "inhibition",
        "expression",
        "ptmod",
        "catalysis",
        "binding",
        "reaction",
        "association",
        "interaction",
    }
)


def _normalize_network_mode(mode: str | None) -> str:
    m = (mode or "dual-output").strip().lower()
    if m in {"legacy-only", "dual-output", "causal-only"}:
        return m
    logger.warning("Unknown network_mode=%r, defaulting to dual-output", mode)
    return "dual-output"


def _extract_pathway_tokens(
    pathway_file: str | Path, pathway_name: str,
) -> tuple[list[str], dict[str, float | None], dict[str, bool]]:
    p = Path(pathway_file)
    sep = "\t" if p.suffix.lower() in {".tsv", ".tab"} else ","
    with p.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=sep)
        if not reader.fieldnames:
            raise ValueError(f"Empty / headerless pathway file: {p}")
        name_col = _pick_column(reader.fieldnames, _NAME_COLUMN_CANDIDATES)
        gene_col = _pick_column(reader.fieldnames, _GENE_COLUMN_CANDIDATES)
        if name_col is None or gene_col is None:
            raise ValueError(
                f"Could not find pathway/genes columns in {p.name} (have: {list(reader.fieldnames)})"
            )
        for row in reader:
            name = (row.get(name_col) or "").strip()
            if name != pathway_name:
                continue
            gene_blob = (row.get(gene_col) or "").strip()
            tokens = [t.strip() for t in re.split(r"[,;\s]+", gene_blob) if t.strip()]
            metrics = {
                "z_score": _safe_float(row.get("Z-score")),
                "p_value": _safe_float(row.get("P-value")),
                "pi_score": _safe_float(row.get("Pi_Score")),
            }
            availability = {k: v is not None for k, v in metrics.items()}
            return tokens, metrics, availability
    raise ValueError(f"Pathway {pathway_name!r} not found in {pathway_file}")


def _normalize_tokens_with_audit(
    tokens: list[str], *, email: str | None, api_key: str | None,
) -> tuple[list[str], NormalizationAudit]:
    normalized, alias_map = normalize_gene_list(tokens, email=email, api_key=api_key)
    resolved = sum(1 for tok in tokens if (alias_map.get(tok) or "").strip())
    unresolved = max(0, len(tokens) - resolved)
    dropped = max(0, resolved - len(normalized))
    return normalized, NormalizationAudit(
        total_tokens=len(tokens),
        resolved=resolved,
        unresolved=unresolved,
        dropped=dropped,
    )


def _edge_sign(interaction_type: str) -> str:
    t = (interaction_type or "interaction").lower()
    if t == "inhibition":
        return "-"
    if t in {"activation", "expression", "ptmod", "catalysis", "reaction"}:
        return "+"
    return "0"


def _edge_tier(e: Edge) -> str:
    s = (e.source or "").upper()
    if s == "REACTOME":
        return "curated"
    if s == "STRING_ACTIONS":
        return "functional"
    if "TEXT" in (e.channel or "").upper() or "INDIRECT" in s:
        return "text-mining"
    if s.startswith("STRING"):
        return "functional"
    return "inferred"


def _confidence_label(source_tier: str, coherent: bool, sign: str) -> str:
    if source_tier == "curated" and coherent and sign in {"+", "-"}:
        return "high"
    if source_tier in {"curated", "functional"} and coherent:
        return "medium"
    return "low"


def _edge_sort_key(e: CausalEdge) -> tuple[str, str, str, str, int, str, str]:
    return (
        e.a,
        e.b,
        e.interaction_type,
        e.source_tier,
        0 if e.directed else 1,
        e.sign,
        e.acting_on,
    )


def _sanitize_mermaid_id(symbol: str) -> str:
    cleaned = re.sub(r"[^a-zA-Z0-9_]", "_", symbol.strip())
    cleaned = cleaned or "node"
    if cleaned[0].isdigit():
        cleaned = f"g_{cleaned}"
    return cleaned


def _build_causal_reconstruction(
    *,
    genes: list[str],
    edges: list[Edge],
    deltabeta: dict[str, float],
    compartments: dict[str, str],
    invert_for_methylation: bool,
    pathway_metrics: dict[str, float | None],
    pathway_metric_availability: dict[str, bool],
    normalization_audit: NormalizationAudit,
    out_dir: Path,
) -> tuple[dict[str, Path], dict[str, float | int | str]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    node_map: dict[str, CausalNode] = {}
    for gene in sorted({g.upper() for g in genes}):
        delta = deltabeta.get(gene)
        activation = -delta if (delta is not None and invert_for_methylation) else delta
        compartment = compartments.get(gene, UNKNOWN)
        if compartment == EXTRACELLULAR:
            role = "Source"
        elif compartment == NUCLEUS:
            role = "Sink"
        else:
            role = "Intermediate"
        node_map[gene] = CausalNode(
            symbol=gene,
            compartment=compartment,
            role=role,
            activation_delta=activation,
        )

    edge_rows: list[CausalEdge] = []
    for e in edges:
        a = e.a.upper()
        b = e.b.upper()
        if a not in node_map or b not in node_map:
            continue
        interaction_type = (e.interaction_type or "interaction").lower()
        if interaction_type not in _CAUSAL_TYPES:
            interaction_type = "interaction"
        directed = bool(e.directed and e.acting_on in {a, b})
        if directed:
            target = (e.acting_on or "").upper()
            src = b if target == a else a
            dst = target
            acting_on = dst
        else:
            src, dst = sorted((a, b))
            acting_on = "both"
        sign = _edge_sign(interaction_type)
        tier = _edge_tier(e)

        src_obs = node_map[src].activation_delta
        dst_obs = node_map[dst].activation_delta
        coherent = True
        conflict = False
        note = ""
        if sign in {"+", "-"} and isinstance(src_obs, (int, float)) and isinstance(dst_obs, (int, float)):
            expected = float(src_obs) * (1.0 if sign == "+" else -1.0)
            coherent = expected * float(dst_obs) >= 0
            if expected * float(dst_obs) < -0.05:
                conflict = True
                note = "sign_mismatch: possible feedback/context/missing_intermediate"
        confidence = _confidence_label(tier, coherent, sign)
        edge_rows.append(
            CausalEdge(
                a=src,
                interaction_type=interaction_type,
                directed=directed,
                acting_on=acting_on,
                b=dst,
                sign=sign,
                source_tier=tier,
                confidence=confidence,
                conflict_flag=conflict,
                conflict_note=note,
            )
        )

    edge_rows = sorted(edge_rows, key=_edge_sort_key)
    causal_edges_path = out_dir / "causal_edges.tsv"
    with causal_edges_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(list(_CAUSAL_EDGE_COLUMNS))
        for e in edge_rows:
            w.writerow(
                [
                    e.a,
                    e.interaction_type,
                    "true" if e.directed else "false",
                    e.acting_on,
                    e.b,
                    e.sign,
                    e.source_tier,
                    e.confidence,
                    "true" if e.conflict_flag else "false",
                    e.conflict_note,
                ]
            )

    mmd_path = out_dir / "causal_network.mmd"
    by_compartment: dict[str, list[str]] = {k: [] for k in COMPARTMENTS}
    for symbol, node in sorted(node_map.items()):
        by_compartment.setdefault(node.compartment, []).append(symbol)
    with mmd_path.open("w", encoding="utf-8") as f:
        f.write("flowchart LR\n")
        for comp in (EXTRACELLULAR, CYTOPLASM, NUCLEUS, UNKNOWN):
            f.write(f"  subgraph {comp.lower()} [{comp}]\n")
            for symbol in by_compartment.get(comp, []):
                f.write(f"    {_sanitize_mermaid_id(symbol)}[{symbol}]\n")
            f.write("  end\n")
        for e in edge_rows:
            label = f"{e.interaction_type} ({e.sign})"
            if e.conflict_flag:
                label += " conflict"
            f.write(
                f"  {_sanitize_mermaid_id(e.a)} -->|{label}| {_sanitize_mermaid_id(e.b)}\n"
            )

    summary_path = out_dir / "causal_summary.md"
    drivers = sorted(
        node_map.values(),
        key=lambda n: abs(float(n.activation_delta or 0.0)),
        reverse=True,
    )[:5]
    conflicts = [e for e in edge_rows if e.conflict_flag][:5]
    narrative = (
        "Causal reconstruction emphasizes directional flow from extracellular and cytoplasmic "
        "regulators toward nuclear sinks. Activation and inhibition signs are inferred from typed "
        "interaction semantics and compared to methylation-derived activation proxies "
        "(activationDelta=-deltaBeta by default). Conflicts indicate local sign disagreement that "
        "may reflect pathway context, feedback loops, missing intermediates, or post-transcriptional control."
    )
    with summary_path.open("w", encoding="utf-8") as f:
        f.write("# Causal Reconstruction Summary\n\n")
        f.write("## Assumptions\n")
        f.write("- Single selected pathway row is reconstructed per run.\n")
        f.write("- Default methylation inversion is used: activationDelta = -deltaBeta.\n")
        f.write("- Optional pathway-level metrics are nullable and reported for availability.\n\n")
        f.write("## Top Drivers\n")
        for n in drivers:
            f.write(f"- {n.symbol} ({n.role}, activationDelta={_audit_num(n.activation_delta)})\n")
        if not drivers:
            f.write("- none\n")
        f.write("\n## Top Conflicts\n")
        for e in conflicts:
            f.write(f"- {e.a} -> {e.b} [{e.interaction_type}, sign={e.sign}] {e.conflict_note}\n")
        if not conflicts:
            f.write("- none\n")
        f.write("\n## ID Audit\n")
        f.write(
            f"- total_tokens={normalization_audit.total_tokens}, resolved={normalization_audit.resolved}, "
            f"unresolved={normalization_audit.unresolved}, dropped={normalization_audit.dropped}\n"
        )
        f.write("\n## Pathway Metrics Availability\n")
        for k in ("z_score", "p_value", "pi_score"):
            f.write(f"- {k}: {'present' if pathway_metric_availability.get(k) else 'missing'}")
            val = pathway_metrics.get(k)
            if val is not None:
                f.write(f" ({val})")
            f.write("\n")
        f.write("\n## Dominant Flow Narrative\n")
        f.write(narrative + "\n")

    metrics = {
        "resolved_genes": normalization_audit.resolved,
        "unresolved_genes": normalization_audit.unresolved,
        "causal_edges": len(edge_rows),
        "conflict_edges": sum(1 for e in edge_rows if e.conflict_flag),
    }
    outputs = {
        "causal_edges_tsv": causal_edges_path,
        "causal_mermaid": mmd_path,
        "causal_summary": summary_path,
    }
    return outputs, metrics


# ─────────────────────────────────────────────────────────────────────────
# Orchestrator
# ─────────────────────────────────────────────────────────────────────────


def build_network(
    *,
    pathway_file: str | Path,
    pathway_name: str,
    deltabeta_file: str | Path | None,
    out_dir: str | Path,
    annotation_col: str | None = None,
    config: NetworkConfig | None = None,
) -> "object":
    """Build the network and emit XGMML/CYJS/TSV artifacts.

    Returns a :class:`pipeline.StepResult` so this slots into the same
    progress UI / status icons used by Step 1 / Step 2 / Discovery.
    """
    from . import pipeline

    cfg = config or NetworkConfig.from_env()
    network_mode = _normalize_network_mode(cfg.network_mode)
    started = time.time()
    out_dir_p = Path(out_dir)
    out_dir_p.mkdir(parents=True, exist_ok=True)
    cache_root = cfg.cache_dir or (out_dir_p / "cache" / "network")
    cache = NetworkCache(cache_root)

    outputs: dict[str, Path] = {}
    metrics: dict[str, float | int | str] = {}
    ok = True
    try:
        logger.info("[network] step 1/7: parsing pathway file %s", pathway_file)
        raw_tokens, pathway_metrics, pathway_metric_availability = _extract_pathway_tokens(
            pathway_file, pathway_name,
        )
        genes, normalization_audit = _normalize_tokens_with_audit(
            raw_tokens, email=cfg.entrez_email, api_key=cfg.entrez_api_key,
        )
        if not genes:
            raise ValueError(
                f"Pathway {pathway_name!r} resolved to zero genes after normalization."
            )
        metrics["input_genes"] = len(genes)
        metrics["resolved_genes"] = normalization_audit.resolved
        metrics["unresolved_genes"] = normalization_audit.unresolved
        logger.info("[network]   selected pathway %r -> %d genes", pathway_name, len(genes))

        logger.info(
            "[network] step 2/9: fetching STRING edges (direct_only=%s, score_cutoff=%.2f)",
            not cfg.include_indirect, cfg.score_cutoff,
        )
        edges = fetch_string_edges(
            genes,
            direct_only=not cfg.include_indirect,
            score_cutoff=cfg.score_cutoff,
            cache=cache,
            species=cfg.species,
            timeout_s=cfg.timeout_s,
            max_per_call=cfg.string_max_genes_per_call,
        )
        logger.info("[network] step 3/9: fetching STRING actions (typed edges, bulk file)")
        typed = fetch_string_actions(
            genes,
            score_cutoff=cfg.score_cutoff,
            cache=cache,
            cache_root=Path(cache_root),
            species=cfg.species,
            timeout_s=cfg.timeout_s,
            max_per_call=cfg.string_max_genes_per_call,
        )
        logger.info("[network] step 4/9: resolving UniProt accessions (for Reactome)")
        accession_map = fetch_uniprot_accessions(
            genes, cache=cache, timeout_s=cfg.timeout_s,
        )
        logger.info("[network] step 5/9: fetching Reactome edges (UniProt accessions)")
        edges += fetch_reactome_edges(
            genes, cache=cache, timeout_s=cfg.timeout_s,
            accession_map=accession_map,
        )
        edges = _merge_typed(edges, typed)
        metrics["edges_raw"] = len(edges)
        logger.info("[network]   total raw edges: %d", len(edges))

        logger.info("[network] step 6/9: fetching Enrichr annotations")
        annotations = fetch_enrichr_annotations(
            genes, cache=cache, libraries=cfg.enrichr_libraries,
        )
        logger.info(
            "[network] step 7/9: resolving subcellular compartments + molecule types (UniProt)",
        )
        compartments = fetch_subcellular_compartments(
            genes, cache=cache, timeout_s=cfg.timeout_s,
        )
        molecule_types = fetch_molecule_types(
            genes, cache=cache, timeout_s=cfg.timeout_s,
        )

        deltabeta: dict[str, float] = {}
        if deltabeta_file:
            logger.info("[network] reading deltaBeta map: %s", deltabeta_file)
            deltabeta = read_deltabeta_map(
                deltabeta_file,
                value_column=annotation_col,
                email=cfg.entrez_email,
                api_key=cfg.entrez_api_key,
            )
        metrics["deltabeta_genes"] = len(deltabeta)

        graph = None
        if network_mode != "causal-only":
            logger.info("[network] step 8/9: assembling graph + layout")
            graph = build_graph(
                genes,
                edges,
                deltabeta=deltabeta,
                annotations=annotations,
                compartments=compartments,
                molecule_types=molecule_types,
                invert_for_methylation=cfg.invert_methylation_for_activation,
            )
            apply_compartment_layout(
                graph,
                width=cfg.band_width,
                band_height=cfg.band_height,
                band_pad=cfg.band_pad,
                seed=cfg.seed,
            )

            logger.info("[network] step 9/9: writing XGMML / CYJS / vizmap / audit TSVs to %s", out_dir_p)
            xgmml_path = write_xgmml(graph, out_dir_p / "network.xgmml")
            cyjs_path = write_cyjs(graph, out_dir_p / "network.cyjs")
            vizmap_path = write_vizmap_xml(graph, out_dir_p / "network_style.xml")
            nodes_tsv, edges_tsv = write_audit_tables(graph, out_dir_p)
            outputs.update(
                {
                    "xgmml": xgmml_path,
                    "cyjs": cyjs_path,
                    "vizmap": vizmap_path,
                    "nodes_tsv": nodes_tsv,
                    "edges_tsv": edges_tsv,
                    "cache_dir": Path(cache_root),
                }
            )
            metrics["nodes"] = graph.number_of_nodes()
            metrics["edges"] = graph.number_of_edges()
            metrics["typed_edges"] = sum(
                1 for _, _, d in graph.edges(data=True)
                if str(d.get("interaction_type", "interaction")) != "interaction"
            )

        if network_mode != "legacy-only":
            causal_outputs, causal_metrics = _build_causal_reconstruction(
                genes=genes,
                edges=edges,
                deltabeta=deltabeta,
                compartments=compartments,
                invert_for_methylation=cfg.invert_methylation_for_activation,
                pathway_metrics=pathway_metrics,
                pathway_metric_availability=pathway_metric_availability,
                normalization_audit=normalization_audit,
                out_dir=out_dir_p,
            )
            outputs.update(causal_outputs)
            metrics.update(causal_metrics)
        metrics["network_mode"] = network_mode
    except Exception:
        logger.exception("Network construction failed")
        ok = False

    finished = time.time()
    return pipeline.StepResult(
        name="network",
        ok=ok,
        started_at=started,
        finished_at=finished,
        outputs=outputs,
        metrics=metrics,
    )


# Re-exported for the dialog & pipeline wrappers
__all__ = [
    "NetworkConfig",
    "NetworkCache",
    "PathwayRow",
    "Edge",
    "CausalNode",
    "CausalEdge",
    "NormalizationAudit",
    "build_network",
    "parse_pathways_from_output",
    "fetch_string_edges",
    "fetch_string_actions",
    "fetch_reactome_edges",
    "fetch_enrichr_annotations",
    "fetch_subcellular_compartments",
    "fetch_uniprot_accessions",
    "fetch_molecule_types",
    "read_deltabeta_map",
    "detect_numeric_columns",
    "detect_id_type",
    "detect_dominant_id_type",
    "normalize_gene_list",
    "build_graph",
    "apply_compartment_layout",
    "write_xgmml",
    "write_cyjs",
    "write_vizmap_xml",
    "write_audit_tables",
]
