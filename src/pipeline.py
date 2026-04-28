from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable


logger = logging.getLogger(__name__)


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


def _resolve_relevant_pathways_file(path: Path) -> Path:
    """Resolve Step 1 pathway list; allow legacy filename after renames."""
    path = Path(path)
    if path.is_file():
        return path
    parent = path.parent
    alt = (
        parent / "matching_pathways.csv"
        if path.name == "stat_significant_pathways.csv"
        else parent / "stat_significant_pathways.csv"
        if path.name == "matching_pathways.csv"
        else None
    )
    if alt is not None and alt.is_file():
        logger.warning(
            "Using %s (%s was not found). Re-run Step 1 to refresh outputs.",
            alt,
            path,
        )
        return alt
    raise FileNotFoundError(
        f"Missing Step 1 output: {path}. Run Step 1 first (writes stat_significant_pathways.csv)."
    )


def run_step1(
    csv_paths: list[str | Path],
    out_dir: Path = Path("output"),
) -> StepResult:
    """Step 1: compute intersecting pathways and Venn diagrams."""
    from . import dmp_data_matcher

    started = time.time()
    try:
        _ensure_out_dir(out_dir)
        paths = _validate_csv_paths([Path(p) for p in csv_paths])
        dmp_data_matcher.main([str(p) for p in paths], out_dir=out_dir)
        ok = True
    except Exception:
        logger.exception("Step 1 failed")
        ok = False
    finished = time.time()

    outputs = {
        "stat_significant_pathways": out_dir / "stat_significant_pathways.csv",
        "pathways_venn": out_dir / "pathways_venn.png",
        "all_stat_sig_pathways": out_dir / "all_stat_sig_pathways.csv",
        "overlapping_stat_sig_pathways": out_dir / "overlapping_stat_sig_pathways.csv",
        "stat_sig_pathways_venn": out_dir / "stat_sig_pathways_venn.png",
    }
    metrics = {
        "stat_significant_pathways_count": _matching_pathways_count(
            outputs["stat_significant_pathways"],
        ),
    }
    return StepResult(
        name="step1",
        ok=ok,
        started_at=started,
        finished_at=finished,
        outputs=outputs,
        metrics=metrics,
    )


def build_discovery_pathway_csv(
    ipa_path: Path,
    matching_pathways_path: Path,
    output_csv: Path,
    gene_reference_path: Path | None = None,
    p_threshold: float = 0.05,
) -> int:
    """Build Pathway + Pi_Score + Genes CSV for the discovery pipeline (single IPA input).

    Pi_Score matches ``build_pathway_df.build_pathway_table``: best row per pathway
    by |Activation z-score| (tie-break lower P-value), then ``-log10(p) * z``.
    """
    import numpy as np
    import pandas as pd

    from .build_combined_csv import _canonicalize_ipa_table, _load_ipa_table, _read_relevant_pathways

    relevant = _read_relevant_pathways(matching_pathways_path)

    raw = _load_ipa_table(ipa_path)
    df = _canonicalize_ipa_table(raw, ipa_path.name)
    df["Pathway"] = df["Pathway"].astype(str).str.strip()
    df = df[df["Pathway"].isin(relevant)]

    df["P-value"] = pd.to_numeric(df["P-value"], errors="coerce")
    df["Activation z-score"] = pd.to_numeric(df["Activation z-score"], errors="coerce")
    df = df.dropna(subset=["P-value", "Activation z-score"])
    df = df[df["P-value"] < p_threshold]

    has_ipa_genes = "Genes" in df.columns
    best: dict[str, dict[str, float | str]] = {}
    for _, row in df.iterrows():
        name = row["Pathway"]
        z = float(row["Activation z-score"])
        z_abs = abs(z)
        p = float(row["P-value"])
        g_ipa = ""
        if has_ipa_genes:
            raw_g = row.get("Genes", "")
            g_ipa = str(raw_g).strip() if isinstance(raw_g, str) and raw_g.strip() else ""
        if name not in best or z_abs > abs(float(best[name]["z"])) or (
            z_abs == abs(float(best[name]["z"])) and p < float(best[name]["p"])
        ):
            best[name] = {"z": z, "p": p, "genes": g_ipa}

    gene_lookup: dict[str, str] = {}
    ref_path = gene_reference_path or Path("input/post-filter-inputs/pathway_df_with_sources.tsv")
    if ref_path.is_file():
        ref = pd.read_csv(ref_path, sep="\t")
        if "Pathway" in ref.columns and "Genes" in ref.columns:
            for _, row in ref.iterrows():
                g = row.get("Genes", "")
                if isinstance(g, str) and g.strip():
                    gene_lookup[str(row["Pathway"]).strip()] = g.strip()

    rows: list[dict[str, object]] = []
    for pathway in sorted(relevant):
        if pathway in best:
            z, p = float(best[pathway]["z"]), float(best[pathway]["p"])
            pi_score = round(float(-np.log10(p) * z), 4)
        else:
            pi_score = float("nan")
        ref_g = gene_lookup.get(pathway, "").strip()
        ipa_g = str(best[pathway]["genes"]).strip() if pathway in best else ""
        genes_out = ref_g if ref_g else ipa_g
        rows.append({
            "Pathway": pathway,
            "Pi_Score": pi_score,
            "Genes": genes_out,
        })

    out_df = pd.DataFrame(rows)
    n_with_genes = int(out_df["Genes"].astype(str).str.strip().ne("").sum())
    if n_with_genes == 0:
        logger.warning(
            "Discovery input has no gene lists: IPA export needs a Molecules/Genes/Gene Symbols column, "
            "or provide %s with Pathway and Genes columns.",
            ref_path,
        )
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(output_csv, index=False)
    logger.info("Wrote %d pathways to %s (discovery input)", len(out_df), output_csv)
    return len(out_df)


def run_step2(
    csv_paths: list[str | Path],
    matching_pathways: Path = Path("output/stat_significant_pathways.csv"),
    out_dir: Path = Path("output"),
    gene_reference_path: Path | None = None,
) -> StepResult:
    """Step 2: combined CSV + Venn (multi-input), or discovery CSV only (single-input)."""
    from .build_combined_csv import build_combined_csv
    from . import venn_relevant_pathways
    from . import zscore_pvalue_barplot

    started = time.time()
    outputs: dict[str, Path] = {}
    n_rows = 0
    try:
        _ensure_out_dir(out_dir)
        paths = _validate_csv_paths([Path(p) for p in csv_paths])
        rel_pathways = _resolve_relevant_pathways_file(matching_pathways)

        if len(paths) == 1:
            discovery_csv = out_dir / "pathway_discovery_input.csv"
            n_rows = build_discovery_pathway_csv(
                ipa_path=paths[0],
                matching_pathways_path=rel_pathways,
                output_csv=discovery_csv,
                gene_reference_path=gene_reference_path,
            )
            outputs["pathway_discovery_input"] = discovery_csv
            ok = True
        else:
            combined_csv = out_dir / "relevant_pathways_combined.csv"
            n_rows = build_combined_csv(
                csv_files=paths,
                relevant_pathways_path=rel_pathways,
                output_csv=combined_csv,
            )
            venn_relevant_pathways.main(out_dir=out_dir)
            outputs["relevant_pathways_combined"] = combined_csv
            outputs["relevant_pathways_venn"] = out_dir / "relevant_pathways_venn.png"

            # Z-score barplot from Step 1/2 overlapping pathways (no legacy input files).
            overlapping = out_dir / "overlapping_stat_sig_pathways.csv"
            if overlapping.is_file():
                out_plot = out_dir / "zscore_pvalue_barplot.png"
                zscore_pvalue_barplot.main(input_path=str(overlapping), output_path=str(out_plot))
                outputs["zscore_pvalue_barplot"] = out_plot
            else:
                logger.info("Skipping z-score barplot (missing %s).", overlapping)
            ok = True
    except Exception:
        logger.exception("Step 2 failed")
        ok = False
        n_rows = 0
    finished = time.time()

    metrics = {"relevant_combined_rows": n_rows}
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
        matching_pathways=out_dir / "stat_significant_pathways.csv",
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
    """Normalize pathway TSV schemas for the discovery pipeline."""
    import pandas as pd

    if not isinstance(df, pd.DataFrame):
        return df

    # Common alternate headers from IPA exports / user maps
    rename: dict[str, str] = {}
    if "Pathways" in df.columns and "Pathway" not in df.columns:
        rename["Pathways"] = "Pathway"
    if "Molecules" in df.columns and "Genes" not in df.columns:
        rename["Molecules"] = "Genes"
    if rename:
        df = df.rename(columns=rename)
    return df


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
    source_label: str = "",
) -> StepResult:
    """Run the Pathway Discovery pipeline (hypergeometric + PubMed, optional co-methylation)."""
    from . import pathway_discovery

    started = time.time()
    try:
        pathway_df_path = Path(pathway_df_path)
        probe_gene_map_path = Path(probe_gene_map_path)
        if not pathway_df_path.is_file():
            raise FileNotFoundError(f"Missing pathway TSV: {pathway_df_path}")
        if not probe_gene_map_path.is_file():
            raise FileNotFoundError(f"Missing probe→gene map TSV: {probe_gene_map_path}")

        pathway_df = _normalize_pathway_df(_read_table(pathway_df_path))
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

        cfg = pathway_discovery.PipelineConfig.from_env()
        cfg.results_dir = str(results_dir)
        if entrez_email:
            cfg.entrez_email = entrez_email
        if entrez_api_key:
            cfg.entrez_api_key = entrez_api_key

        result_df = pathway_discovery.run_pipeline(
            pathway_df=pathway_df,
            probe_gene_map=probe_gene_map,
            config=cfg,
            beta_matrix=beta_matrix,
            source_label=source_label,
        )
        ok = True
        n_out = len(result_df)
    except Exception:
        logger.exception("Discovery pipeline failed")
        ok = False
        n_out = 0
    finished = time.time()

    out_dir = Path(results_dir)
    outputs = {
        "ranking_csv": out_dir / f"pathway_discovery_ranking{('_' + source_label) if source_label else ''}.csv",
        "cache_dir": Path(cfg.cache_dir),
    }
    metrics = {"ranked_pathways": n_out}
    return StepResult(
        name="discovery",
        ok=ok,
        started_at=started,
        finished_at=finished,
        outputs=outputs,
        metrics=metrics,
    )

