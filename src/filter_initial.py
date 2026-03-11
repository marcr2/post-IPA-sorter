"""Initial filtering of DMP pathway datasets.

Reads dmp_ny_np_strict.csv and dmp_ny_paired_strict.csv, keeps pathways
with p < 0.05 and |activation z-score| > 1.5, and produces:
  - filtered_all.csv         (all passing pathways from both files)
  - filtered_overlap.csv     (only pathways present in both filtered sets)
  - filtered_pathways_venn.png (2-set Venn diagram of overlap counts)
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib_venn import venn2

SOURCES = {
    "input/dmp_ny_np_strict.csv": "ny_np_strict",
    "input/dmp_ny_paired_strict.csv": "ny_paired_strict",
}

DISPLAY_LABELS = {
    "ny_np_strict": "NY NP Strict",
    "ny_paired_strict": "NY Paired Strict",
}

P_THRESHOLD = 0.05
Z_THRESHOLD = 1.5

FIELDNAMES = ["pathway", "p_value", "activation_z_score", "source"]


def load_and_filter(
    sources: dict[str, str],
) -> tuple[list[dict], dict[str, set[str]]]:
    """Read each source CSV and return rows passing the thresholds.

    Returns (rows, pathway_sets) where pathway_sets maps each source
    label to its set of filtered pathway names.
    """
    rows: list[dict] = []
    pathway_sets: dict[str, set[str]] = {label: set() for label in sources.values()}

    for filename, label in sources.items():
        with open(filename, newline="") as f:
            for row in csv.DictReader(f):
                pathway = row["Pathway"].strip()

                p_raw = row["P-value"].strip()
                try:
                    p = float(p_raw)
                except ValueError:
                    continue
                if p >= P_THRESHOLD:
                    continue

                z_raw = row["Activation z-score"].strip()
                try:
                    z = float(z_raw)
                except ValueError:
                    continue
                if abs(z) <= Z_THRESHOLD:
                    continue

                rows.append({
                    "pathway": pathway,
                    "p_value": p_raw,
                    "activation_z_score": z_raw,
                    "source": label,
                })
                pathway_sets[label].add(pathway)

    rows.sort(key=lambda r: r["pathway"])
    return rows, pathway_sets


def write_csv(path: str, rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {path}")


def draw_venn(
    pathway_sets: dict[str, set[str]],
    output_path: str,
) -> None:
    labels = list(DISPLAY_LABELS.keys())
    a, b = pathway_sets[labels[0]], pathway_sets[labels[1]]

    fig, ax = plt.subplots(figsize=(8, 6))
    v = venn2(
        [a, b],
        set_labels=[DISPLAY_LABELS[labels[0]], DISPLAY_LABELS[labels[1]]],
        ax=ax,
        alpha=0.35,
    )

    for text in v.set_labels:
        if text:
            text.set_fontsize(13)
            text.set_fontweight("bold")
    for text in v.subset_labels:
        if text:
            text.set_fontsize(14)

    ax.set_title(
        "Filtered Pathway Overlap (p < 0.05, |z| > 1.5)",
        fontsize=15,
        fontweight="bold",
        pad=18,
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Venn diagram saved to {output_path}")


def deduplicate_by_z(rows: list[dict]) -> list[dict]:
    """Keep one row per pathway, choosing the entry with the higher |z|.

    Ties in |z| are broken by lower p-value.
    """
    best: dict[str, dict] = {}
    for r in rows:
        name = r["pathway"]
        z = abs(float(r["activation_z_score"]))
        p = float(r["p_value"])
        if name not in best:
            best[name] = r
            continue
        prev_z = abs(float(best[name]["activation_z_score"]))
        prev_p = float(best[name]["p_value"])
        if z > prev_z or (z == prev_z and p < prev_p):
            best[name] = r
    return sorted(best.values(), key=lambda r: r["pathway"])


def main() -> None:
    Path("output").mkdir(exist_ok=True)

    rows, pathway_sets = load_and_filter(SOURCES)
    overlap = pathway_sets["ny_np_strict"] & pathway_sets["ny_paired_strict"]
    overlap_rows = [r for r in rows if r["pathway"] in overlap]

    write_csv("output/filtered_all.csv", rows)
    write_csv("output/filtered_overlap.csv", overlap_rows)
    write_csv(
        "output/deduplicated_filtered_overlap.csv",
        deduplicate_by_z(overlap_rows),
    )
    draw_venn(pathway_sets, "output/filtered_pathways_venn.png")

    print(
        f"\nSummary: {len(pathway_sets['ny_np_strict'])} ny_np_strict, "
        f"{len(pathway_sets['ny_paired_strict'])} ny_paired_strict, "
        f"{len(overlap)} overlap"
    )


if __name__ == "__main__":
    main()
