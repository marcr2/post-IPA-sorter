from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable


logger = logging.getLogger(__name__)

GENE_REFERENCE_DIR = Path("input/post-filter-inputs")


# Branch directory names mirror dmp_data_matcher.BRANCH_NAMES.
BRANCH_ZSCORES = "z-scores"
BRANCH_ALL = "all-pathways"
BRANCHES: tuple[str, str] = (BRANCH_ZSCORES, BRANCH_ALL)


@dataclass(frozen=True)
class StepResult:
    name: str
    ok: bool
    started_at: float
    finished_at: float
    outputs: dict[str, Path] = field(default_factory=dict)
    metrics: dict[str, float | int | str] = field(default_factory=dict)

    @property
    def elapsed_s(self) -> float:
        return max(0.0, self.finished_at - self.started_at)


def _ensure_out_dir(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)


def _matching_pathways_count(path: Path) -> int:
    if not path.is_file():
        return 0
    from .build_combined_csv import _read_relevant_pathways

    try:
        return len(_read_relevant_pathways(path))
    except Exception:
        return 0


def _validate_csv_paths(csv_paths: Iterable[Path]) -> list[Path]:
    paths = [Path(p) for p in csv_paths]
    if not 1 <= len(paths) <= 3:
        raise ValueError("Please select 1 to 3 CSV/TSV files.")
    missing = [p for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing input files: {', '.join(str(p) for p in missing)}")
    return paths


def branch_dir(out_dir: Path, branch: str) -> Path:
    """Return the per-branch output subdirectory."""
    if branch not in BRANCHES:
        raise ValueError(f"Unknown branch {branch!r}; expected one of {BRANCHES}.")
    return Path(out_dir) / branch


def per_source_pathways_path(out_dir: Path, branch: str, csv_path: str | Path) -> Path:
    """Return the per-branch ``<file_label>_Pathways.csv`` for a given input."""
    label = Path(csv_path).stem
    return branch_dir(out_dir, branch) / f"{label}_Pathways.csv"


def overlapping_pathways_path(out_dir: Path, branch: str) -> Path:
    """Return the per-branch ``overlapping_Pathways.csv`` (multi-input only)."""
    return branch_dir(out_dir, branch) / "overlapping_Pathways.csv"


def resolve_branch_discovery_input(
    out_dir: Path, branch: str, csv_paths: list[str | Path],
) -> Path:
    """Pick the file that feeds Step 2 / Discovery for this branch.

    For 2–3 inputs we use ``overlapping_Pathways.csv`` (the intersection).
    For a single input there is no overlap, so we fall back to the lone
    ``<file_label>_Pathways.csv`` for that source.
    """
    if len(csv_paths) >= 2:
        return overlapping_pathways_path(out_dir, branch)
    return per_source_pathways_path(out_dir, branch, csv_paths[0])


def run_step1(
    csv_paths: list[str | Path],
    out_dir: Path = Path("output"),
    *,
    p_threshold: float = 0.05,
    z_threshold: float = 1.5,
) -> StepResult:
    """Step 1: derive the two analysis branches and emit per-branch artifacts.

    Writes ``<out_dir>/{z-scores,all-pathways}/`` with:

      * ``<file_label>_Pathways.csv``      (one per input file)
      * ``overlapping_Pathways.csv``       (multi-input only)
      * ``overlapping_pathways_venn.png``  (multi-input only)
    """
    from . import dmp_data_matcher

    started = time.time()
    paths = [Path(p) for p in csv_paths]
    try:
        _ensure_out_dir(out_dir)
        paths = _validate_csv_paths(paths)
        dmp_data_matcher.main(
            [str(p) for p in paths],
            out_dir=out_dir,
            p_threshold=p_threshold,
            z_threshold=z_threshold,
        )
        ok = True
    except Exception:
        logger.exception("Step 1 failed")
        ok = False
    finished = time.time()

    outputs: dict[str, Path] = {}
    metrics: dict[str, float | int | str] = {}
    multi = len(paths) >= 2
    for branch in BRANCHES:
        bdir = branch_dir(out_dir, branch)
        for p in paths:
            outputs[f"{branch}/{p.stem}_pathways"] = per_source_pathways_path(
                out_dir, branch, p,
            )
        if multi:
            outputs[f"{branch}/overlapping_pathways"] = overlapping_pathways_path(
                out_dir, branch,
            )
            outputs[f"{branch}/overlapping_pathways_venn"] = (
                bdir / "overlapping_pathways_venn.png"
            )
        metrics[f"{branch}_pathways"] = _matching_pathways_count(
            resolve_branch_discovery_input(out_dir, branch, paths),
        )

    return StepResult(
        name="step1",
        ok=ok,
        started_at=started,
        finished_at=finished,
        outputs=outputs,
        metrics=metrics,
    )


def _build_zscore_barplot(
    out_dir: Path,
    csv_paths: list[Path],
) -> Path | None:
    """Generate the z-score barplot for the ``z-scores`` branch only.

    For multi-input runs the plot compares the two per-source
    ``<file_label>_Pathways.csv`` files (top-N by |Z|). For single-input
    runs the plot is a single panel from the lone per-source file.
    """
    from . import zscore_pvalue_barplot

    bdir = branch_dir(out_dir, BRANCH_ZSCORES)
    out_plot = bdir / "zscore_barplot.png"

    per_source = [per_source_pathways_path(out_dir, BRANCH_ZSCORES, p) for p in csv_paths]
    missing = [p for p in per_source if not p.is_file()]
    if missing:
        logger.info(
            "Skipping z-score barplot (missing %s).",
            ", ".join(str(m) for m in missing),
        )
        return None

    if len(per_source) == 1:
        zscore_pvalue_barplot.main(
            input_path=str(per_source[0]),
            output_path=str(out_plot),
            single_source=True,
        )
        return out_plot

    # Multi-input: barplot is a 2-source comparison; pick the first two.
    zscore_pvalue_barplot.plot_two_sources(
        source_a=per_source[0],
        source_b=per_source[1],
        output_path=out_plot,
    )
    return out_plot


def run_step2(
    csv_paths: list[str | Path],
    out_dir: Path = Path("output"),
    gene_reference_path: Path | None = None,  # kept for signature compatibility
) -> StepResult:
    """Step 2: build the z-score barplot for the ``z-scores`` branch.

    The intersection / per-source CSVs from Step 1 already carry molecules
    and feed the discovery step directly, so Step 2 no longer materializes
    a separate ``pathway_discovery_input.csv``.
    """
    del gene_reference_path  # accepted for callers, no longer used
    started = time.time()
    outputs: dict[str, Path] = {}
    metrics: dict[str, float | int | str] = {}
    try:
        _ensure_out_dir(out_dir)
        paths = _validate_csv_paths([Path(p) for p in csv_paths])

        plot_path = _build_zscore_barplot(out_dir, csv_paths=paths)
        if plot_path is not None:
            outputs[f"{BRANCH_ZSCORES}/zscore_barplot"] = plot_path

        ok = True
    except Exception:
        logger.exception("Step 2 failed")
        ok = False
    finished = time.time()

    return StepResult(
        name="step2",
        ok=ok,
        started_at=started,
        finished_at=finished,
        outputs=outputs,
        metrics=metrics,
    )


def run_all(
    csv_paths: list[str | Path],
    out_dir: Path = Path("output"),
    on_step: Callable[[StepResult], None] | None = None,
) -> list[StepResult]:
    """Run steps 1–2 sequentially, returning results."""
    results: list[StepResult] = []

    r1 = run_step1(csv_paths=csv_paths, out_dir=out_dir)
    results.append(r1)
    if on_step:
        on_step(r1)
    if not r1.ok:
        return results

    r2 = run_step2(
        csv_paths=csv_paths,
        out_dir=out_dir,
    )
    results.append(r2)
    if on_step:
        on_step(r2)
    return results


def _read_table(path: Path) -> "object":
    import pandas as pd

    suf = path.suffix.lower()
    sep = "\t" if suf in {".tsv", ".tab"} else ","
    return pd.read_csv(path, sep=sep)


def _normalize_pathway_df(df: "object") -> "object":
    """Normalize pathway TSV/CSV schemas for the discovery pipeline.

    Accepts both the legacy Pathway/Pi_Score/Genes layout and the new
    ``Pathway, Z-score, P-value, Molecules`` layout emitted by Step 1. When
    Pi_Score is absent but Z-score and P-value are present, Pi_Score is
    computed as ``-log10(P-value) * Z-score``.
    """
    import numpy as np
    import pandas as pd

    if not isinstance(df, pd.DataFrame):
        return df

    rename: dict[str, str] = {}
    if "Pathways" in df.columns and "Pathway" not in df.columns:
        rename["Pathways"] = "Pathway"
    if "Molecules" in df.columns and "Genes" not in df.columns:
        rename["Molecules"] = "Genes"
    if rename:
        df = df.rename(columns=rename)

    if "Pi_Score" not in df.columns and {"Z-score", "P-value"}.issubset(df.columns):
        df = df.copy()
        z = pd.to_numeric(df["Z-score"], errors="coerce")
        p = pd.to_numeric(df["P-value"], errors="coerce")
        with np.errstate(divide="ignore", invalid="ignore"):
            pi = -np.log10(p) * z
        df["Pi_Score"] = pi.round(4)

    return df


def resolve_gene_reference_path(explicit: str | Path | None = None) -> Path | None:
    """Return the best available pathway→genes reference TSV, if any."""

    def _is_gene_reference(path: Path) -> bool:
        if not path.is_file():
            return False
        if path.parent == GENE_REFERENCE_DIR or "pathway_df" in path.name:
            return True
        try:
            import pandas as pd

            sep = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
            head = pd.read_csv(path, sep=sep, nrows=1)
            cols = set(head.columns)
            return "Pathway" in cols and "Genes" in cols and "Z-score" not in cols
        except Exception:
            return False

    if explicit is not None:
        path = Path(explicit)
        if _is_gene_reference(path):
            return path

    candidates = (
        GENE_REFERENCE_DIR / "pathway_df_with_sources.tsv",
        GENE_REFERENCE_DIR / "ny_pathway_df_with_sources.tsv",
    )
    for path in candidates:
        if path.is_file():
            return path

    if GENE_REFERENCE_DIR.is_dir():
        for path in sorted(GENE_REFERENCE_DIR.glob("*pathway*.tsv")):
            if _is_gene_reference(path):
                return path
    return None


def _load_gene_reference_map(ref_path: Path) -> dict[str, str]:
    """Load pathway → comma-separated gene list mapping from a reference TSV."""
    import pandas as pd

    if not ref_path.is_file():
        return {}
    ref = pd.read_csv(ref_path, sep="\t")
    lookup: dict[str, str] = {}
    for _, row in ref.iterrows():
        genes = row.get("Genes", "")
        pathway = str(row.get("Pathway", "")).strip()
        if pathway and isinstance(genes, str) and genes.strip():
            lookup[pathway] = genes.strip()
    logger.info(
        "Loaded gene reference: %d pathways with gene lists from %s",
        len(lookup),
        ref_path,
    )
    return lookup


def _count_pathways_with_genes(df: "object") -> int:
    """Return how many rows carry a non-empty ``Genes`` value."""
    import pandas as pd

    if not isinstance(df, pd.DataFrame) or "Genes" not in df.columns:
        return 0
    genes = df["Genes"].astype("string").str.strip()
    genes = genes.replace(
        {"": pd.NA, "nan": pd.NA, "NaN": pd.NA, "None": pd.NA, "<NA>": pd.NA}
    )
    return int(genes.dropna().ne("").sum())


def _enrich_pathway_df_with_gene_reference(
    df: "object",
    ref_path: Path,
) -> tuple["object", int]:
    """Fill empty ``Genes`` cells from a pre-built pathway reference TSV.

    Returns
    -------
    tuple
        ``(enriched_df, n_attached)`` where *n_attached* is the number of
        pathways that received gene lists from the reference.
    """
    import pandas as pd

    if not isinstance(df, pd.DataFrame) or "Pathway" not in df.columns:
        return df, 0

    gene_ref = _load_gene_reference_map(ref_path)
    if not gene_ref:
        return df, 0

    out = df.copy()
    if "Genes" not in out.columns:
        out["Genes"] = pd.NA
    out["Genes"] = out["Genes"].astype("object")

    genes = out["Genes"].astype("string").str.strip()
    genes = genes.replace(
        {"": pd.NA, "nan": pd.NA, "NaN": pd.NA, "None": pd.NA, "<NA>": pd.NA}
    )
    missing = genes.isna()
    filled = 0
    for idx in out.index[missing]:
        pathway = str(out.at[idx, "Pathway"]).strip()
        if pathway in gene_ref:
            out.at[idx, "Genes"] = gene_ref[pathway]
            filled += 1

    logger.info(
        "Gene reference %s: attached gene lists to %d/%d pathways",
        ref_path,
        filled,
        len(out),
    )
    return out, filled


def _normalize_probe_gene_map(
    df: "object",
    *,
    entrez_email: str | None = None,
    entrez_api_key: str | None = None,
) -> "object":
    """Normalize probe→gene map schema and clean missing genes.

    Accepts CSV/TSV inputs with either ``Probe``/``Gene`` or ``probe``/``gene``
    columns (case-insensitive). If the ``Gene`` column contains Entrez IDs
    (numeric tokens), converts them to HGNC symbols via NCBI Entrez.
    """
    import pandas as pd

    if not isinstance(df, pd.DataFrame):
        return df

    # Canonicalize column names case-insensitively (probe→Probe, gene→Gene).
    lower_map = {str(c).strip().lower(): c for c in df.columns}
    rename: dict[str, str] = {}
    if "Probe" not in df.columns and "probe" in lower_map:
        rename[lower_map["probe"]] = "Probe"
    if "Gene" not in df.columns and "gene" in lower_map:
        rename[lower_map["gene"]] = "Gene"
    if rename:
        df = df.rename(columns=rename)

    if "Gene" not in df.columns:
        return df

    gene = df["Gene"].astype("string")
    gene = gene.str.strip()
    gene = gene.replace(
        {"": pd.NA, "nan": pd.NA, "NaN": pd.NA, "None": pd.NA, "<NA>": pd.NA}
    )
    df["Gene"] = gene

    non_na = gene.dropna()
    if non_na.empty:
        return df

    is_numeric = non_na.str.match(r"^\d+$")
    frac_numeric = float(is_numeric.mean())
    if frac_numeric >= 0.5:
        import os

        from .build_pathway_df import convert_entrez_to_symbols

        email = entrez_email or os.getenv("ENTREZ_EMAIL", "") or "anonymous@example.com"
        api_key = entrez_api_key or os.getenv("ENTREZ_API_KEY") or None
        numeric_ids = sorted(set(non_na[is_numeric].tolist()))
        logger.info(
            "Probe→gene map: %d/%d values look like Entrez IDs; "
            "converting to HGNC symbols via NCBI Entrez (%d unique).",
            int(is_numeric.sum()),
            len(non_na),
            len(numeric_ids),
        )
        symbol_map = convert_entrez_to_symbols(numeric_ids, email, api_key)

        def _map(v: object) -> object:
            if isinstance(v, str) and v.isdigit():
                return symbol_map.get(v, pd.NA)
            return v

        df["Gene"] = df["Gene"].map(_map)
        converted = int(
            df["Gene"]
            .astype("string")
            .dropna()
            .map(lambda s: not s.isdigit())
            .sum()
        )
        logger.info("  %d rows now carry HGNC symbols", converted)

    return df


def _normalize_beta_matrix(df: "object") -> "object | None":
    """Normalize beta/Δbeta input into a probe-indexed numeric matrix.

    Notes
    -----
    Step 3 expects a probe × samples matrix with probe IDs as the index.
    If the provided table is a DMP-like export (e.g. Probe + deltaBeta only),
    Step 3 will be skipped by returning None.
    """
    import pandas as pd

    if df is None or not isinstance(df, pd.DataFrame):
        return df

    # If Probe is a column (common TSV layout), use it as index.
    if "Probe" in df.columns:
        df = df.set_index("Probe", drop=True)

    # Keep numeric columns only (drop annotation columns).
    num = df.apply(pd.to_numeric, errors="coerce")
    # If we don't have at least 2 numeric sample columns, it's not a usable matrix.
    if num.shape[1] < 2:
        logger.warning(
            "Beta matrix looks like a DMP table (%d numeric column(s)); skipping Step 3 co-methylation.",
            num.shape[1],
        )
        return None

    return num


def run_discovery(
    pathway_df_path: str | Path,
    probe_gene_map_path: str | Path,
    results_dir: str | Path = Path("output"),
    entrez_email: str | None = None,
    entrez_api_key: str | None = None,
    beta_matrix_path: str | Path | None = None,
    gene_reference_path: str | Path | None = None,
    source_label: str = "",
    *,
    ranking_mode: str = "pi",
    output_basename: str = "pathway_discovery_ranking",
) -> StepResult:
    """Run the Pathway Discovery pipeline (hypergeometric + PubMed, optional co-methylation).

    ``ranking_mode`` selects the final ordering strategy: ``"pi"`` (z-scores
    branch) ranks by ``Pi_Score``, ``"q"`` (all-pathways branch) ranks by
    ``q_value``. ``output_basename`` controls the ranking CSV filename.
    """
    from . import pathway_discovery

    started = time.time()
    cfg = pathway_discovery.PipelineConfig.from_env()
    cfg.results_dir = str(results_dir)
    n_pathways = 0
    genes_attached = 0
    pathways_with_genes = 0
    ref_path: Path | None = None
    try:
        pathway_df_path = Path(pathway_df_path)
        probe_gene_map_path = Path(probe_gene_map_path)
        if not pathway_df_path.is_file():
            raise FileNotFoundError(f"Missing pathway TSV: {pathway_df_path}")
        if not probe_gene_map_path.is_file():
            raise FileNotFoundError(f"Missing probe→gene map TSV: {probe_gene_map_path}")

        pathway_df = _normalize_pathway_df(_read_table(pathway_df_path))
        n_pathways = len(pathway_df) if hasattr(pathway_df, "__len__") else 0
        genes_attached = 0
        ref_path = resolve_gene_reference_path(gene_reference_path)
        if ref_path is not None:
            pathway_df, genes_attached = _enrich_pathway_df_with_gene_reference(
                pathway_df, ref_path,
            )
        else:
            logger.warning(
                "No gene reference TSV found under %s; "
                "Discovery needs pathway gene lists in the input or a reference file.",
                GENE_REFERENCE_DIR,
            )
        probe_gene_map = _normalize_probe_gene_map(
            _read_table(probe_gene_map_path),
            entrez_email=entrez_email,
            entrez_api_key=entrez_api_key,
        )

        beta_matrix = None
        if beta_matrix_path is not None:
            beta_matrix_path = Path(beta_matrix_path)
            if not beta_matrix_path.is_file():
                raise FileNotFoundError(f"Missing beta matrix file: {beta_matrix_path}")
            beta_matrix = _normalize_beta_matrix(_read_table(beta_matrix_path))

        if entrez_email:
            cfg.entrez_email = entrez_email
        if entrez_api_key:
            cfg.entrez_api_key = entrez_api_key

        # Some branches (notably "all-pathways") may produce discovery inputs that
        # don't carry gene lists for the selected pathways (e.g. when the
        # gene-reference file doesn't cover those pathway names). The discovery
        # pipeline cannot run without genes, so treat this as a skip rather than
        # a hard failure and still emit an empty ranking CSV at the expected path.
        import pandas as pd

        out_dir = Path(results_dir)
        suffix = f"_{source_label}" if source_label else ""
        ranking_csv = out_dir / f"{output_basename}{suffix}.csv"

        pathways_with_genes = _count_pathways_with_genes(pathway_df)
        has_gene_lists = pathways_with_genes > 0

        if not has_gene_lists:
            logger.warning(
                "Discovery skipped: %s has no gene lists after reference merge "
                "(%d pathways, %d genes attached from reference). "
                "Build a gene reference (GUI: Auto-build…) or place "
                "pathway_df_with_sources.tsv under %s.",
                pathway_df_path,
                n_pathways,
                genes_attached,
                GENE_REFERENCE_DIR,
            )
            ranking_csv.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(columns=["Pathway", "Pi_Score", "Genes"]).to_csv(ranking_csv, index=False)
            ok = True
            n_out = 0
        else:
            if genes_attached:
                logger.info(
                    "Discovery input ready: %d/%d pathways have gene lists "
                    "(%d attached from gene reference).",
                    pathways_with_genes,
                    n_pathways,
                    genes_attached,
                )
            result_df = pathway_discovery.run_pipeline(
                pathway_df=pathway_df,
                probe_gene_map=probe_gene_map,
                config=cfg,
                beta_matrix=beta_matrix,
                source_label=source_label,
                ranking_mode=ranking_mode,
                output_basename=output_basename,
            )
            ok = True
            n_out = len(result_df)
    except Exception:
        logger.exception("Discovery pipeline failed")
        ok = False
        n_out = 0
    finished = time.time()

    out_dir = Path(results_dir)
    suffix = f"_{source_label}" if source_label else ""
    outputs = {
        "ranking_csv": out_dir / f"{output_basename}{suffix}.csv",
        "ranking_csv_activated": out_dir / f"{output_basename}{suffix}_ACTIVATED.csv",
        "ranking_csv_inhibited": out_dir / f"{output_basename}{suffix}_INHIBITED.csv",
        "all_ora_pathways_csv": out_dir / f"all_ora_pathways{suffix}.csv",
        "cache_dir": Path(cfg.cache_dir),
    }
    metrics: dict[str, float | int | str] = {
        "ranked_pathways": n_out,
        "pathways_total": n_pathways,
        "pathways_with_genes": pathways_with_genes,
        "genes_attached": genes_attached,
    }
    if ref_path is not None:
        metrics["gene_reference"] = str(ref_path)
    return StepResult(
        name="discovery",
        ok=ok,
        started_at=started,
        finished_at=finished,
        outputs=outputs,
        metrics=metrics,
    )



def run_network(*, pathway_file, pathway_name, deltabeta_file, out_dir, annotation_col=None, config=None):
    """Build a per-pathway interaction network for Cytoscape.

    Thin wrapper around network_construction.build_network so the network
    step is callable from the dialog and (later) from a CLI with the same
    StepResult shape used by the rest of the pipeline.
    """
    from . import network_construction

    return network_construction.build_network(
        pathway_file=pathway_file,
        pathway_name=pathway_name,
        deltabeta_file=deltabeta_file,
        annotation_col=annotation_col,
        out_dir=out_dir,
        config=config,
    )
