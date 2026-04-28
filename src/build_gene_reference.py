"""Build the pathway -> genes reference TSV consumed by build_pathway_df.

Produces `input/post-filter-inputs/pathway_df_with_sources.tsv` with columns
`Pathway`, `Genes`, `Match_Source`. Pathways are taken from (in priority order):

    1. ``--pathway-list PATH`` if supplied.
    2. ``--ipa-csv PATH`` (repeatable): union of pathways surviving the
       p<0.05 and |z|>1.5 filters across the given IPA CSV/TSV exports.
    3. The two IPA CSVs under ``input/dmp_data_IPA/`` (if both are present).
    4. ``output/stat_significant_pathways.csv``.

Gene lists are resolved via the existing gseapy-backed matching pipeline in
``src/build_pathway_df.py`` so this builder stays a thin wrapper.

Usage
-----
    python -m src.build_gene_reference
    python -m src.build_gene_reference --pathway-list mylist.tsv
    python -m src.build_gene_reference --ipa-csv file1.csv --ipa-csv file2.csv
    python -m src.build_gene_reference --out custom/path.tsv --force
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

from src.build_pathway_df import (
    GENE_REFERENCE_PATH,
    IPA_SOURCES,
    P_THRESHOLD,
    PATHWAY_LIBRARIES,
    Z_THRESHOLD,
    build_name_index,
    download_gene_set_libraries,
    load_gene_reference,
    match_pathway,
)
from src.build_combined_csv import (
    _canonicalize_ipa_table,
    _load_ipa_table,
    _read_relevant_pathways,
)

logger = logging.getLogger(__name__)

DEFAULT_STAT_SIG_PATH = Path("output/stat_significant_pathways.csv")


def _pathways_from_ipa_csvs(paths: list[Path]) -> set[str]:
    """Union of pathways surviving p<P_THRESHOLD and |z|>Z_THRESHOLD across IPA files."""
    out: set[str] = set()
    for p in paths:
        raw = _load_ipa_table(p)
        df = _canonicalize_ipa_table(raw, source_name=p.name)
        df["P-value"] = pd.to_numeric(df.get("P-value"), errors="coerce")
        df["Activation z-score"] = pd.to_numeric(
            df.get("Activation z-score"), errors="coerce",
        )
        df = df.dropna(subset=["P-value", "Activation z-score"])
        mask = (df["P-value"] < P_THRESHOLD) & (
            df["Activation z-score"].abs() > Z_THRESHOLD
        )
        names = {
            str(n).strip()
            for n in df.loc[mask, "Pathway"].tolist()
            if str(n).strip()
        }
        logger.info("  %s: %d pathways pass filters", p, len(names))
        out.update(names)
    return out


def _detect_pathways(
    pathway_list: Path | None,
    ipa_paths: list[Path] | None = None,
) -> tuple[set[str], str]:
    """Resolve the pathway list using the documented priority order."""
    if pathway_list is not None:
        if not pathway_list.is_file():
            raise FileNotFoundError(f"Pathway list not found: {pathway_list}")
        names = _read_relevant_pathways(pathway_list)
        return names, f"--pathway-list {pathway_list}"

    if ipa_paths:
        missing = [p for p in ipa_paths if not p.is_file()]
        if missing:
            raise FileNotFoundError(
                "IPA CSV(s) not found: " + ", ".join(str(p) for p in missing)
            )
        names = _pathways_from_ipa_csvs(ipa_paths)
        return names, f"IPA union ({', '.join(str(p) for p in ipa_paths)})"

    default_ipa = [Path(p) for p in IPA_SOURCES.values()]
    if all(p.is_file() for p in default_ipa):
        names = _pathways_from_ipa_csvs(default_ipa)
        return names, f"IPA union ({', '.join(str(p) for p in default_ipa)})"

    if DEFAULT_STAT_SIG_PATH.is_file():
        names = _read_relevant_pathways(DEFAULT_STAT_SIG_PATH)
        return names, str(DEFAULT_STAT_SIG_PATH)

    tried = [
        "--pathway-list (not supplied)",
        "--ipa-csv (not supplied)",
        *[str(p) for p in default_ipa],
        str(DEFAULT_STAT_SIG_PATH),
    ]
    raise FileNotFoundError(
        "Could not auto-detect a pathway list. Tried:\n  - "
        + "\n  - ".join(tried)
        + "\nPass --pathway-list PATH or --ipa-csv PATH [--ipa-csv PATH …]."
    )


def build_gene_reference(
    out_path: Path = GENE_REFERENCE_PATH,
    pathway_list: Path | None = None,
    ipa_paths: list[Path] | None = None,
    force: bool = False,
) -> Path:
    """Build (or incrementally extend) the gene reference TSV.

    Parameters
    ----------
    out_path
        Destination TSV. Defaults to :data:`GENE_REFERENCE_PATH`.
    pathway_list
        Optional explicit pathway list (CSV/TSV with a Pathway column).
    ipa_paths
        Optional list of IPA CSV/TSV exports to take the pathway union from.
        Used only when ``pathway_list`` is not supplied.
    force
        When ``True``, ignore any existing output and re-match every pathway.
        When ``False`` (default) and ``out_path`` already exists, only
        pathways with an empty ``Genes`` cell are re-matched.

    Returns
    -------
    Path
        The path written to (equal to ``out_path``).
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    pathways, source = _detect_pathways(pathway_list, ipa_paths=ipa_paths)
    logger.info("Pathway source: %s (%d pathways)", source, len(pathways))
    if not pathways:
        raise ValueError(f"Pathway source produced zero pathways: {source}")

    existing: dict[str, tuple[str, str]] = {}
    if out_path.exists() and not force:
        prior = pd.read_csv(out_path, sep="\t")
        for _, row in prior.iterrows():
            name = str(row.get("Pathway", "")).strip()
            if not name:
                continue
            genes = row.get("Genes", "")
            match_src = row.get("Match_Source", "")
            existing[name] = (
                genes.strip() if isinstance(genes, str) else "",
                match_src.strip() if isinstance(match_src, str) else "",
            )
        logger.info(
            "Loaded %d existing rows from %s (incremental mode)",
            len(existing),
            out_path,
        )

    all_pathways = sorted(pathways | set(existing))
    to_match = [
        pw for pw in all_pathways if not existing.get(pw, ("", ""))[0]
    ]
    logger.info(
        "%d pathways total; %d already have genes; %d to resolve",
        len(all_pathways),
        len(all_pathways) - len(to_match),
        len(to_match),
    )

    records: list[dict[str, str]] = []
    if to_match:
        logger.info("Downloading gene-set libraries for matching …")
        libraries = download_gene_set_libraries(PATHWAY_LIBRARIES)
        name_index = build_name_index(libraries)
        logger.info("  %d total gene sets indexed", len(name_index))

        for pw in to_match:
            result = match_pathway(pw, name_index)
            if result is not None:
                lib, set_name, genes, score = result
                genes_csv = ", ".join(sorted(genes))
                match_src = f"{lib}::{set_name} ({score:.2f})"
                existing[pw] = (genes_csv, match_src)
                logger.info("  ✓ %s → %s::%s (%.2f)", pw, lib, set_name, score)
            else:
                existing.setdefault(pw, ("", ""))
                logger.warning("  ✗ %s — no match found", pw)

    for pw in all_pathways:
        genes, match_src = existing.get(pw, ("", ""))
        records.append(
            {"Pathway": pw, "Genes": genes, "Match_Source": match_src}
        )

    df = pd.DataFrame(records, columns=["Pathway", "Genes", "Match_Source"])
    df.to_csv(out_path, sep="\t", index=False)

    matched = (df["Genes"].fillna("").str.len() > 0).sum()
    logger.info(
        "Wrote %s (%d pathways, %d with gene lists)",
        out_path,
        len(df),
        int(matched),
    )
    return out_path


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build the pathway_df_with_sources.tsv gene reference used by "
            "src/build_pathway_df.py."
        ),
    )
    parser.add_argument(
        "--pathway-list",
        type=Path,
        default=None,
        help=(
            "Optional CSV/TSV with a Pathway column. If omitted, the builder "
            "auto-detects a source (--ipa-csv, IPA CSVs, then "
            "stat_significant_pathways.csv)."
        ),
    )
    parser.add_argument(
        "--ipa-csv",
        dest="ipa_csvs",
        type=Path,
        action="append",
        default=None,
        help=(
            f"IPA CSV/TSV export (repeatable). Pathway names are taken from "
            f"the union of rows with p<{P_THRESHOLD:g} and |z|>{Z_THRESHOLD:g}."
        ),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=GENE_REFERENCE_PATH,
        help=f"Output TSV path (default: {GENE_REFERENCE_PATH}).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-match every pathway, ignoring any existing output rows.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    if not logging.getLogger().handlers:
        logging.basicConfig(
            level=logging.INFO,
            format="%(asctime)s  %(levelname)-8s  %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )

    args = _build_arg_parser().parse_args(argv)
    try:
        build_gene_reference(
            out_path=args.out,
            pathway_list=args.pathway_list,
            ipa_paths=args.ipa_csvs,
            force=args.force,
        )
    except FileNotFoundError as exc:
        logger.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
