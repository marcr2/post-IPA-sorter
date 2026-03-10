"""Venn diagram of relevant pathways labelled by name.

Reads relevant_pathways_combined.csv, groups pathways by source,
and generates a 3-set Venn diagram with pathway names in each region.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib_venn import venn3
from matplotlib_venn.layout.venn3 import DefaultLayoutAlgorithm as Venn3Layout


def load_pathway_sets(csv_path: str) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = defaultdict(set)
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            sets[row["source"].strip()].add(row["pathway"].strip())
    return dict(sets)


def region_pathways(a: set[str], b: set[str], c: set[str]) -> dict[str, set[str]]:
    """Compute the 7 exclusive regions of a 3-set Venn."""
    return {
        "100": a - b - c,
        "010": b - a - c,
        "001": c - a - b,
        "110": (a & b) - c,
        "101": (a & c) - b,
        "011": (b & c) - a,
        "111": a & b & c,
    }


def format_names(names: set[str], max_width: int = 30) -> str:
    if not names:
        return ""
    return "\n".join(sorted(names))


def main() -> None:
    csv_path = "output/relevant_pathways_combined.csv"
    sets = load_pathway_sets(csv_path)

    label_order = ["ny_np_loose", "ny_np_strict", "ny_paired_strict"]
    display_labels = ["NY NP Loose", "NY NP Strict", "NY Paired Strict"]

    a, b, c = (sets.get(k, set()) for k in label_order)
    regions = region_pathways(a, b, c)

    fig, ax = plt.subplots(figsize=(18, 14))

    layout = Venn3Layout(fixed_subset_sizes=(1, 1, 1, 1, 1, 1, 1))
    v = venn3(
        [a, b, c],
        set_labels=display_labels,
        ax=ax,
        layout_algorithm=layout,
        alpha=0.35,
    )

    region_ids = ["100", "010", "001", "110", "101", "011", "111"]
    venn_ids = ["100", "010", "001", "110", "101", "011", "111"]

    for rid, vid in zip(region_ids, venn_ids):
        label = v.get_label_by_id(vid)
        if label is None:
            continue
        names = regions[rid]
        label.set_text(format_names(names))
        label.set_fontsize(16)
        label.set_linespacing(1.4)
        label.set_ha("center")
        label.set_va("center")

    for text in v.set_labels:
        if text:
            text.set_fontsize(14)
            text.set_fontweight("bold")

    ax.set_title(
        "Relevant Breast-Cancer Pathways by Analysis",
        fontsize=20,
        fontweight="bold",
        pad=28,
    )
    fig.tight_layout()
    output = "output/relevant_pathways_venn.png"
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Venn diagram saved to {output}")


if __name__ == "__main__":
    main()
