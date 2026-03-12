"""Z-score and -log10(p-value) horizontal bar/scatter plot.

Reads the 83 overlapping pathways TSV, extracts the top 10 pathways
by z-score for All and Paired samples, and generates a combined
horizontal bar chart (z-score) with scatter overlay (-log10 p-value).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

INPUT_PATH = "input/83_overlapping_pathways - filtered_overlap.tsv"


def load_data(path: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = pd.read_csv(path, sep="\t", header=None, skiprows=2)

    df_all = raw.iloc[:, 0:3].copy()
    df_all.columns = ["pathway", "zscore", "pvalue"]

    df_paired = raw.iloc[:, 3:6].copy()
    df_paired.columns = ["pathway", "zscore", "pvalue"]

    for df in (df_all, df_paired):
        df["zscore"] = pd.to_numeric(df["zscore"], errors="coerce")
        df["pvalue"] = pd.to_numeric(df["pvalue"], errors="coerce")
        df.dropna(subset=["zscore", "pvalue"], inplace=True)

    df_all = df_all.sort_values("zscore", ascending=False).head(10).reset_index(drop=True)
    df_paired = df_paired.sort_values("zscore", ascending=False).head(10).reset_index(drop=True)

    return df_all, df_paired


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
            y_pos, df["zscore"], height=0.55,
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
        label="p = 0.05",
    )
    ax_scatter.scatter([], [], color="#2171B5", s=100, edgecolors="black",
                       linewidths=0.6, label=r"$-\log_{10}$(p-value)")

    all_y = np.concatenate([y_paired, y_all])
    all_labels = list(df_paired_r["pathway"]) + list(df_all_r["pathway"])
    ax_bars.set_yticks(all_y)
    ax_bars.set_yticklabels(all_labels, fontsize=11)
    ax_bars.set_ylim(-0.8, y_all[-1] + 0.8)
    ax_bars.tick_params(axis="y", labelsize=11, pad=5)

    ax_bars.xaxis.set_label_position("top")
    ax_bars.xaxis.tick_top()
    ax_bars.set_xlabel("Z-score", fontsize=13, fontweight="bold")
    ax_bars.tick_params(axis="x", labelsize=11, top=True, bottom=False)

    ax_scatter.set_xlabel(
        r"$-\log_{10}$(p-value)", fontsize=13, fontweight="bold",
    )
    ax_scatter.xaxis.set_label_position("bottom")
    ax_scatter.xaxis.tick_bottom()
    ax_scatter.tick_params(axis="x", labelsize=11, top=False, bottom=True)

    ax_scatter.legend(
        loc="upper left", bbox_to_anchor=(-0.35, -0.04),
        fontsize=10, framealpha=0.9, frameon=False,
    )
    ax_scatter.grid(axis="x", linestyle=":", alpha=0.3)
    ax_bars.grid(False)

    fig.subplots_adjust(left=0.35)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def main() -> None:
    df_all, df_paired = load_data(INPUT_PATH)

    plot_combined(
        df_all, df_paired,
        "results/zscore_pvalue_barplot.png",
    )


if __name__ == "__main__":
    main()
