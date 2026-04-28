"""Z-score and -log10(p-value) horizontal bar/scatter plot.

Reads the 83 overlapping pathways TSV, extracts the top 10 pathways
by z-score for All and Paired samples, and generates a combined
horizontal bar chart (z-score) with scatter overlay (-log10 p-value).
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

DEFAULT_INPUT_PATH = "output/overlapping_stat_sig_pathways.csv"


def _detect_delimiter(path: Path) -> str:
    suf = path.suffix.lower()
    if suf in {".tsv", ".tab"}:
        return "\t"
    if suf == ".csv":
        return ","
    try:
        sample = path.read_text(encoding="utf-8", errors="replace")[:4096]
        return csv.Sniffer().sniff(sample, delimiters=[",", "\t"]).delimiter
    except Exception:
        return "\t"


def _find_header_row(path: Path, delimiter: str) -> int | None:
    """Return 0-based header row index if a header exists, else None.

    Legacy exports may have a short preamble and/or no header; in that case,
    we fall back to headerless parsing.
    """
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except Exception:
        return None

    for i, line in enumerate(lines[:50]):
        if delimiter not in line:
            continue
        lower = line.lower()
        if "pathway" in lower and ("z" in lower or "p" in lower):
            return i
    return None


def _to_triplet(df: pd.DataFrame, *, pathway: str, zscore: str, pvalue: str) -> pd.DataFrame:
    out = df[[pathway, zscore, pvalue]].copy()
    out.columns = ["pathway", "zscore", "pvalue"]
    return out


def _infer_all_paired_sources(sources: list[str]) -> tuple[str, str]:
    """Pick (all_source, paired_source) from available source labels."""
    norm = [str(s).strip() for s in sources if str(s).strip()]
    paired = [s for s in norm if "paired" in s.lower()]
    non_paired = [s for s in norm if "paired" not in s.lower()]
    if paired and non_paired:
        return non_paired[0], paired[0]
    if len(norm) >= 2:
        return norm[0], norm[1]
    raise ValueError(f"Need at least 2 sources to plot (found {norm})")


def load_data(path: str, *, all_source: str | None = None, paired_source: str | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    p = Path(path)
    delim = _detect_delimiter(p)
    header_row = _find_header_row(p, delim)

    if p.suffix.lower() == ".csv" and header_row == 0:
        # Step outputs are standard CSV with header at row 0.
        raw = pd.read_csv(path, sep=delim, header=0)
    elif header_row is None:
        # Legacy format: often includes 2-line preamble and no header.
        raw = pd.read_csv(path, sep=delim, header=None, skiprows=2)
    else:
        raw = pd.read_csv(path, sep=delim, header=header_row, skip_blank_lines=False)

    # If this is the Step 1/2 "overlapping_stat_sig_pathways.csv" long format, pivot it into All/Paired.
    required = {"pathway", "activation_z_score", "p_value", "source"}
    if required.issubset({str(c).strip() for c in raw.columns}):
        df = raw.copy()
        df["activation_z_score"] = pd.to_numeric(df["activation_z_score"], errors="coerce")
        df["p_value"] = pd.to_numeric(df["p_value"], errors="coerce")
        df = df.dropna(subset=["pathway", "activation_z_score", "p_value", "source"])

        srcs = sorted(set(df["source"].astype(str).str.strip().tolist()))
        if all_source is None or paired_source is None:
            inferred_all, inferred_paired = _infer_all_paired_sources(srcs)
            all_source = all_source or inferred_all
            paired_source = paired_source or inferred_paired

        def _slice(src: str) -> pd.DataFrame:
            sub = df[df["source"].astype(str).str.strip() == src][["pathway", "activation_z_score", "p_value"]].copy()
            sub.columns = ["pathway", "zscore", "pvalue"]
            return sub

        df_all = _slice(str(all_source))
        df_paired = _slice(str(paired_source))

        for d in (df_all, df_paired):
            d["zscore"] = pd.to_numeric(d["zscore"], errors="coerce")
            d["pvalue"] = pd.to_numeric(d["pvalue"], errors="coerce")
            d.dropna(subset=["zscore", "pvalue"], inplace=True)

        df_all = df_all.sort_values("zscore", ascending=False).head(10).reset_index(drop=True)
        df_paired = df_paired.sort_values("zscore", ascending=False).head(10).reset_index(drop=True)
        return df_all, df_paired

    # Preferred: parse by column names when present (supports both TSV and CSV).
    df_all: pd.DataFrame | None = None
    df_paired: pd.DataFrame | None = None
    if not all(isinstance(c, int) for c in raw.columns):
        cols = list(raw.columns)
        lower = {str(c).strip().lower(): c for c in cols}

        def pick(kind: str, group: str) -> str | None:
            needles = []
            if kind == "pathway":
                needles = ["pathway", "pathways", "canonical pathways", "ingenuity canonical pathways"]
            elif kind == "zscore":
                needles = ["z-score", "z score", "zscore", "activation z-score", "activation z score"]
            elif kind == "pvalue":
                needles = ["p-value", "p value", "pvalue"]
            for key_lower, orig in lower.items():
                if group and group not in key_lower:
                    continue
                if any(n in key_lower for n in needles):
                    return orig
            return None

        a_path, a_z, a_p = pick("pathway", "all"), pick("zscore", "all"), pick("pvalue", "all")
        p_path, p_z, p_p = pick("pathway", "paired"), pick("zscore", "paired"), pick("pvalue", "paired")
        if all(x is not None for x in (a_path, a_z, a_p, p_path, p_z, p_p)):
            df_all = _to_triplet(raw, pathway=a_path, zscore=a_z, pvalue=a_p)
            df_paired = _to_triplet(raw, pathway=p_path, zscore=p_z, pvalue=p_p)

    # Fallback: assume 6 columns (All: first 3, Paired: next 3).
    if df_all is None or df_paired is None:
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


def main(
    input_path: str = DEFAULT_INPUT_PATH,
    output_path: str = "output/zscore_pvalue_barplot.png",
    *,
    all_source: str | None = None,
    paired_source: str | None = None,
) -> None:
    df_all, df_paired = load_data(input_path, all_source=all_source, paired_source=paired_source)
    plot_combined(df_all, df_paired, output_path)


if __name__ == "__main__":
    main()
