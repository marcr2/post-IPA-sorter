"""DMP Data Matcher — identify intersecting pathways across CSV datasets.

Reads 2 or 3 CSV files that each contain a pathway column, computes set
intersections, writes the matching pathway names to a text file, and
generates a Venn diagram image.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn2, venn3
from matplotlib_venn.layout.venn2 import DefaultLayoutAlgorithm as Venn2Layout
from matplotlib_venn.layout.venn3 import DefaultLayoutAlgorithm as Venn3Layout


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_pathways(filepath: str, p_threshold: float = 0.05) -> set[str]:
    """Read a CSV and return the unique pathway strings as a set.

    Only pathways with a P-value strictly below *p_threshold* are kept.
    The column lookup is case-insensitive so ``Pathway``, ``pathways``,
    ``PATHWAY``, etc. all resolve correctly.

    Raises
    ------
    FileNotFoundError
        If *filepath* does not exist.
    KeyError
        If no column matching "pathway(s)" is found.
    """
    path = Path(filepath)
    if not path.is_file():
        raise FileNotFoundError(f"CSV file not found: {filepath}")

    df = pd.read_csv(path)

    col_match = [c for c in df.columns if c.strip().lower().rstrip("s") == "pathway"]
    if not col_match:
        raise KeyError(
            f"No 'Pathway' / 'pathways' column in {path.name}. "
            f"Available columns: {list(df.columns)}"
        )

    # Filter by P-value if the column exists
    pval_match = [c for c in df.columns if c.strip().lower().replace("-", "") == "pvalue"]
    if pval_match:
        df[pval_match[0]] = pd.to_numeric(df[pval_match[0]], errors="coerce")
        df = df[df[pval_match[0]] < p_threshold]

    series = df[col_match[0]].dropna().astype(str).str.strip()
    return set(series)


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------

def find_intersections(sets: dict[str, set[str]]) -> set[str]:
    """Return the intersection of all pathway sets."""
    values = list(sets.values())
    result = values[0]
    for s in values[1:]:
        result = result & s
    return result


# ---------------------------------------------------------------------------
# Output — text
# ---------------------------------------------------------------------------

def save_results(matches: set[str], output_path: str) -> None:
    """Print matching pathways and write them to *output_path*."""
    sorted_matches = sorted(matches)

    print(f"\n{'='*60}")
    print(f" Matching pathways across all files ({len(sorted_matches)} found)")
    print(f"{'='*60}")
    for pathway in sorted_matches:
        print(f"  - {pathway}")
    print()

    out = Path(output_path)
    out.write_text("\n".join(sorted_matches) + "\n", encoding="utf-8")
    print(f"Results saved to {out}")


# ---------------------------------------------------------------------------
# Output — Venn diagram
# ---------------------------------------------------------------------------

def generate_venn(sets: dict[str, set[str]], output_path: str) -> None:
    """Create a Venn diagram (2- or 3-set) and save it as an image."""
    labels = list(sets.keys())
    set_values = list(sets.values())

    fig, ax = plt.subplots(figsize=(12, 10))

    if len(set_values) == 2:
        layout = Venn2Layout(fixed_subset_sizes=(1, 1, 1))
        v = venn2(set_values, set_labels=labels, ax=ax, layout_algorithm=layout)
    elif len(set_values) == 3:
        layout = Venn3Layout(fixed_subset_sizes=(1, 1, 1, 1, 1, 1, 1))
        v = venn3(set_values, set_labels=labels, ax=ax, layout_algorithm=layout)
    else:
        raise ValueError("Venn diagrams support only 2 or 3 sets.")

    for text in v.set_labels:
        if text:
            text.set_fontsize(13)
            text.set_fontweight("bold")
    for text in v.subset_labels:
        if text:
            text.set_fontsize(11)

    ax.set_title("Pathway Intersections", fontsize=18, fontweight="bold", pad=24)
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Venn diagram saved to {output_path}")


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------

def main(csv_paths: list[str]) -> None:
    """Load CSVs, find intersections, and produce outputs."""
    if not 2 <= len(csv_paths) <= 3:
        raise ValueError("Please provide 2 or 3 CSV file paths.")

    pathway_sets: dict[str, set[str]] = {}
    for fp in csv_paths:
        label = Path(fp).stem
        pathway_sets[label] = load_pathways(fp)
        print(f"Loaded {len(pathway_sets[label]):>4} pathways from {label}")

    matches = find_intersections(pathway_sets)
    save_results(matches, "output/matching_pathways.txt")
    generate_venn(pathway_sets, "output/pathways_venn.png")


# ---------------------------------------------------------------------------
# CLI entry-point
# ---------------------------------------------------------------------------

def cli() -> None:
    parser = argparse.ArgumentParser(
        description="Identify intersecting pathways across 2–3 CSV files.",
    )
    parser.add_argument(
        "csv_files",
        nargs="+",
        help="Paths to 2 or 3 CSV files containing a 'Pathway' column.",
    )
    args = parser.parse_args()

    try:
        main(args.csv_files)
    except (FileNotFoundError, KeyError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    # Example invocation:
    #   python src/dmp_data_matcher.py input/dmp_ny_np_loose.csv input/dmp_ny_np_strict.csv input/dmp_ny_paired_strict.csv
    cli()
