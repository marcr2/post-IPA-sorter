"""Z-score and -log10(p-value) horizontal bar/scatter plot.

Reads two per-source ``<file_label>_Pathways.csv`` files emitted by Step 1
(columns: ``Pathway, Z-score, P-value, Molecules``), extracts the top 10
pathways by |Z-score| from each source, and generates a combined horizontal
bar chart (z-score) with scatter overlay (-log10 p-value). For single-input
runs, a single-panel variant is provided.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm


def _load_per_source(path: str | Path, top_n: int = 10) -> pd.DataFrame:
    """Load a per-source ``<file_label>_Pathways.csv`` and return top-N rows.

    Returned DataFrame has columns ``pathway, zscore, pvalue``, sorted by
    |Z-score| descending (NaNs dropped).
    """
    df = pd.read_csv(path)
    cols = {str(c).strip().lower(): c for c in df.columns}
    pw = cols.get("pathway") or cols.get("pathways")
    z = cols.get("z-score") or cols.get("zscore") or cols.get("activation z-score")
    p = cols.get("p-value") or cols.get("pvalue")
    if pw is None or z is None or p is None:
        raise KeyError(
            f"Expected columns Pathway/Z-score/P-value in {path}; "
            f"found {list(df.columns)}"
        )

    out = df[[pw, z, p]].copy()
    out.columns = ["pathway", "zscore", "pvalue"]
    out["zscore"] = pd.to_numeric(out["zscore"], errors="coerce")
    out["pvalue"] = pd.to_numeric(out["pvalue"], errors="coerce")
    out = out.dropna(subset=["zscore", "pvalue"])

    out["_abs_z"] = out["zscore"].abs()
    out = (
        out.sort_values("_abs_z", ascending=False)
        .head(top_n)
        .drop(columns=["_abs_z"])
        .reset_index(drop=True)
    )
    return out


def plot_combined(
    df_all: pd.DataFrame, df_paired: pd.DataFrame, output_path: str,
) -> None:
    df_paired_r = df_paired.iloc[::-1].reset_index(drop=True)
    df_all_r = df_all.iloc[::-1].reset_index(drop=True)

    n_p, n_a = len(df_paired_r), len(df_all_r)
    y_paired = np.arange(n_p)
    y_all = np.arange(n_a) + n_p

    all_z = pd.concat([df_all_r["zscore"], df_paired_r["zscore"]])
    z_abs_max = all_z.abs().max()
    norm = TwoSlopeNorm(vmin=-z_abs_max, vcenter=0, vmax=z_abs_max)
    cmap = plt.cm.RdBu_r

    fig, ax_bars = plt.subplots(figsize=(14, 14))
    ax_scatter = ax_bars.twiny()

    for y_pos, df in ((y_all, df_all_r), (y_paired, df_paired_r)):
        colors = [cmap(norm(z)) for z in df["zscore"]]
        neg_log_p = -np.log10(df["pvalue"])

        ax_bars.barh(
            y_pos, df["zscore"], height=0.4,
            color=colors, edgecolor="black", linewidth=0.5,
        )
        ax_scatter.scatter(
            neg_log_p, y_pos,
            color="#2171B5", s=100, zorder=5,
            edgecolors="black", linewidths=0.6,
        )

    sig_threshold = -np.log10(0.05)
    ax_scatter.axvline(
        x=sig_threshold, color="#2171B5", linestyle="--", linewidth=1.2,
        label=r"$-\log_{10}(0.05)=1.30$",
    )
    ax_scatter.scatter([], [], color="#2171B5", s=100, edgecolors="black",
                       linewidths=0.6, label=r"$-\log_{10}$(p-value)")

    all_y = np.concatenate([y_paired, y_all])
    all_labels = list(df_paired_r["pathway"]) + list(df_all_r["pathway"])
    ax_bars.set_yticks(all_y)
    ax_bars.set_yticklabels(all_labels, fontsize=32)
    ax_bars.set_ylim(-0.8, y_all[-1] + 0.8)
    ax_bars.tick_params(axis="y", labelsize=32, pad=5)

    ax_bars.xaxis.set_label_position("top")
    ax_bars.xaxis.tick_top()
    ax_bars.set_xlabel("Z-score", fontsize=26, fontweight="bold")
    ax_bars.tick_params(axis="x", labelsize=16, top=True, bottom=False)

    ax_scatter.set_xlabel(
        r"$-\log_{10}$(p-value)", fontsize=26, fontweight="bold",
    )
    ax_scatter.xaxis.set_label_position("bottom")
    ax_scatter.xaxis.tick_bottom()
    ax_scatter.tick_params(axis="x", labelsize=16, top=False, bottom=True)

    ax_scatter.legend(
        loc="upper left", bbox_to_anchor=(-0.35, -0.04),
        fontsize=16, framealpha=0.9, frameon=False,
    )
    ax_scatter.grid(axis="x", linestyle=":", alpha=0.3)
    ax_bars.grid(False)

    fig.subplots_adjust(left=0.35)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def plot_two_sources(
    source_a: str | Path,
    source_b: str | Path,
    output_path: str | Path,
    *,
    top_n: int = 10,
) -> None:
    """Plot top-N |Z| pathways from two per-source ``<label>_Pathways.csv`` files.

    The first source is drawn on the upper half, the second on the lower half.
    """
    df_a = _load_per_source(source_a, top_n=top_n)
    df_b = _load_per_source(source_b, top_n=top_n)
    plot_combined(df_a, df_b, str(output_path))


def plot_single_source(df: pd.DataFrame, output_path: str, source_label: str = "") -> None:
    """Create single-panel z-score plot for single-source data."""
    df_r = df.iloc[::-1].reset_index(drop=True)
    n = len(df_r)
    y_pos = np.arange(n)

    z_abs_max = df_r["zscore"].abs().max()
    norm = TwoSlopeNorm(vmin=-z_abs_max, vcenter=0, vmax=z_abs_max)
    cmap = plt.cm.RdBu_r

    fig, ax_bars = plt.subplots(figsize=(14, max(12, n * 0.7)))
    ax_scatter = ax_bars.twiny()

    colors = [cmap(norm(z)) for z in df_r["zscore"]]
    neg_log_p = -np.log10(df_r["pvalue"])

    ax_bars.barh(
        y_pos, df_r["zscore"], height=0.4,
        color=colors, edgecolor="black", linewidth=0.5,
    )
    ax_scatter.scatter(
        neg_log_p, y_pos,
        color="#2171B5", s=100, zorder=5,
        edgecolors="black", linewidths=0.6,
    )

    sig_threshold = -np.log10(0.05)
    ax_scatter.axvline(
        x=sig_threshold, color="#2171B5", linestyle="--", linewidth=1.2,
        label=r"$-\log_{10}(0.05)=1.30$",
    )
    ax_scatter.scatter([], [], color="#2171B5", s=100, edgecolors="black",
                       linewidths=0.6, label=r"$-\log_{10}$(p-value)")

    ax_bars.set_yticks(y_pos)
    ax_bars.set_yticklabels(df_r["pathway"], fontsize=32)
    ax_bars.set_ylim(-0.8, y_pos[-1] + 0.8)
    ax_bars.tick_params(axis="y", labelsize=32, pad=5)

    ax_bars.xaxis.set_label_position("top")
    ax_bars.xaxis.tick_top()
    ax_bars.set_xlabel("Z-score", fontsize=26, fontweight="bold")
    ax_bars.tick_params(axis="x", labelsize=16, top=True, bottom=False)

    ax_scatter.set_xlabel(
        r"$-\log_{10}$(p-value)", fontsize=26, fontweight="bold",
    )
    ax_scatter.xaxis.set_label_position("bottom")
    ax_scatter.xaxis.tick_bottom()
    ax_scatter.tick_params(axis="x", labelsize=16, top=False, bottom=True)

    ax_scatter.legend(
        loc="upper left", bbox_to_anchor=(-0.35, -0.04),
        fontsize=16, framealpha=0.9, frameon=False,
    )
    ax_scatter.grid(axis="x", linestyle=":", alpha=0.3)
    ax_bars.grid(False)

    fig.subplots_adjust(left=0.35)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def main(
    input_path: str,
    output_path: str = "output/zscore_pvalue_barplot.png",
    *,
    single_source: bool = False,
    top_n: int = 20,
) -> None:
    """Single-source entry point.

    When ``single_source`` is True, ``input_path`` must point at a per-source
    ``<file_label>_Pathways.csv`` file. For two-source plots use
    :func:`plot_two_sources` directly.
    """
    if not single_source:
        raise ValueError(
            "main() only handles single-source plots. Use plot_two_sources() "
            "for two per-source files."
        )
    df = _load_per_source(input_path, top_n=top_n)
    plot_single_source(df, output_path)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Z-score barplot from per-source pathway CSVs.")
    parser.add_argument("input_a", help="First <file_label>_Pathways.csv (or single source if --single).")
    parser.add_argument("input_b", nargs="?", help="Second <file_label>_Pathways.csv (omit for --single).")
    parser.add_argument("--output", default="output/zscore_pvalue_barplot.png")
    parser.add_argument("--single", action="store_true", help="Single-source mode.")
    parser.add_argument("--top-n", type=int, default=10)
    args = parser.parse_args()

    if args.single:
        main(args.input_a, args.output, single_source=True, top_n=args.top_n)
    else:
        if not args.input_b:
            raise SystemExit("Two-source mode requires both input_a and input_b.")
        plot_two_sources(args.input_a, args.input_b, args.output, top_n=args.top_n)
