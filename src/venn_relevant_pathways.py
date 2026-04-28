"""Venn diagram of relevant pathways.

Reads relevant_pathways_combined.csv, groups pathways by source,
and generates a 2-set Venn diagram for ny_np_strict vs ny_paired_strict.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib_venn import venn2


def load_pathway_sets(
    csv_path: str,
    p_threshold: float = 0.05,
    z_threshold: float = 1.5,
) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = defaultdict(set)
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            try:
                p = float(row["p_value"])
                z = abs(float(row["absolute_z_score"]))
            except (ValueError, KeyError):
                continue
            if p <= p_threshold and z >= z_threshold:
                sets[row["source"].strip()].add(row["pathway"].strip())
    return dict(sets)


def main(out_dir: str | Path = "output") -> None:
    out_dir = Path(out_dir)
    csv_path = str(out_dir / "relevant_pathways_combined.csv")
    if not Path(csv_path).exists():
        csv_path = str(out_dir / "all_stat_sig_pathways.csv")
    sets = load_pathway_sets(csv_path)

    a = sets.get("ny_np_strict", set()) or sets.get("dmp_ny_np_strict", set())
    b = sets.get("ny_paired_strict", set()) or sets.get("dmp_ny_paired_strict", set())

    fig, ax = plt.subplots(figsize=(10, 8))

    v = venn2(
        [a, b],
        set_labels=("", ""),
        ax=ax,
        set_colors=(to_rgba("#4A90D9", 0.45), to_rgba("#4CD964", 0.45)),
    )

    for vid in ("10", "01", "11"):
        label = v.get_label_by_id(vid)
        if label is not None:
            label.set_fontsize(18)
            label.set_fontweight("bold")

    label_info = [
        ("A", "All samples\nn=133"),
        ("B", "Paired samples\nn=119"),
    ]
    for set_id, text in label_info:
        lbl = v.get_label_by_id(set_id)
        if lbl is not None:
            lbl.set_text(text)
            lbl.set_fontsize(14)
            lbl.set_fontweight("bold")

    fig.tight_layout()
    output = out_dir / "relevant_pathways_venn.png"
    fig.savefig(str(output), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Venn diagram saved to {output}")


if __name__ == "__main__":
    main()
