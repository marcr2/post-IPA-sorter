"""DMP Data Matcher — identify intersecting pathways across CSV datasets.

Reads 1–3 CSV/TSV IPA exports, computes set intersections (for one file the
intersection is the full pathway set), writes ``stat_significant_pathways.csv``
(Pathway, Z-score, P-value; sorted by |Z-score|), and for 2–3 files also writes
auxiliary CSVs and Venn diagrams.
"""

from __future__ import annotations

import argparse
import csv
import math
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

def _detect_delimiter(path: Path) -> str:
    """Detect whether a file is comma- or tab-delimited.

    Preference order:
      1) File suffix (.tsv/.tab => '\\t', .csv => ',')
      2) csv.Sniffer on a small sample (falls back to ',')
    """
    suf = path.suffix.lower()
    if suf in {".tsv", ".tab"}:
        return "\t"
    if suf == ".csv":
        return ","

    try:
        sample = path.read_text(encoding="utf-8", errors="replace")[:4096]
        return csv.Sniffer().sniff(sample, delimiters=[",", "\t"]).delimiter
    except Exception:
        return ","


def _find_header_row(path: Path, delimiter: str) -> int:
    """Return 0-based line index of the header row for IPA-like exports.

    Some IPA exports include a short preamble (e.g., copyright lines)
    before the actual delimited header.
    """
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except Exception:
        return 0

    candidates = (
        "pathway",
        "pathways",
        "canonical pathways",
        "ingenuity canonical pathways",
    )
    for i, line in enumerate(lines[:80]):
        if delimiter not in line:
            continue
        lower = line.lower()
        if any(c in lower for c in candidates):
            return i
    return 0


def _canonicalize_ipa_dataframe(df: pd.DataFrame, source_name: str) -> pd.DataFrame:
    """Map either the legacy or the new IPA export schema into a common form.

    Output columns:
      - Pathway
      - P-value
      - Activation z-score
      - Molecules (optional)
    """
    cols = {c: c.strip() for c in df.columns}
    df = df.rename(columns=cols)
    lower_map = {c.lower(): c for c in df.columns}

    def pick(*names: str) -> str | None:
        for n in names:
            if n.lower() in lower_map:
                return lower_map[n.lower()]
        return None

    pathway_col = pick("Pathway", "Pathways", "Ingenuity Canonical Pathways", "Canonical Pathways")
    if pathway_col is None:
        raise KeyError(
            f"No pathway column found in {source_name}. "
            f"Available columns: {list(df.columns)}"
        )

    p_col = pick("P-value", "P Value", "p_value", "pvalue")
    logp_col = pick("-log(p-value)", "-log(p value)", "-log10(p-value)", "-log10(p value)")
    z_col = pick("Activation z-score", "Activation z score", "z-score", "z score")
    mol_col = pick("Molecules", "Genes", "Gene Symbols")

    out = pd.DataFrame()
    out["Pathway"] = df[pathway_col].astype(str).str.strip()

    # P-value
    if p_col is not None:
        out["P-value"] = pd.to_numeric(df[p_col], errors="coerce")
    elif logp_col is not None:
        logp = pd.to_numeric(df[logp_col], errors="coerce")
        out["P-value"] = logp.apply(lambda x: math.pow(10.0, -x) if pd.notna(x) else pd.NA)
        out["P-value"] = pd.to_numeric(out["P-value"], errors="coerce")
    else:
        # No p-values present; treat all as significant (caller may still filter by threshold)
        out["P-value"] = pd.NA

    # Z-score
    if z_col is not None:
        out["Activation z-score"] = pd.to_numeric(df[z_col], errors="coerce")
    else:
        out["Activation z-score"] = pd.NA

    if mol_col is not None:
        out["Molecules"] = df[mol_col].astype(str).str.strip()

    return out


def load_pathways(filepath: str, p_threshold: float = 0.05) -> tuple[set[str], pd.DataFrame]:
    """Read a delimited IPA export and return the unique pathway strings as a set,
    plus the filtered DataFrame with all original columns.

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

    delim = _detect_delimiter(path)
    header_row = _find_header_row(path, delim)
    # Important: IPA exports may include blank lines before the header.
    # Pandas skips blank lines by default, which shifts row indexing; keep them
    # so our detected header row aligns with what pandas sees.
    raw = pd.read_csv(path, sep=delim, header=header_row, skip_blank_lines=False)
    df = _canonicalize_ipa_dataframe(raw, source_name=path.name)

    # Apply p-value filter when available
    if "P-value" in df.columns:
        df["P-value"] = pd.to_numeric(df["P-value"], errors="coerce")
        df = df[df["P-value"].isna() | (df["P-value"] < p_threshold)]

    df["Pathway"] = df["Pathway"].astype(str).str.strip()
    df = df.dropna(subset=["Pathway"])
    df = df[df["Pathway"].astype(str).str.len() > 0]

    return set(df["Pathway"]), df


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


def _abs_z_score(z: object) -> float:
    zf = pd.to_numeric(z, errors="coerce")
    if pd.isna(zf):
        return float("nan")
    return abs(float(zf))


def _z_p_row_beats(z_new: float, p_new: float, z_old: float, p_old: float) -> bool:
    """True if the candidate row should replace the incumbent (max |z|, tie-break lower p)."""
    an, ao = _abs_z_score(z_new), _abs_z_score(z_old)
    if math.isnan(an) and math.isnan(ao):
        return False
    if math.isnan(ao):
        return not math.isnan(an)
    if math.isnan(an):
        return False
    if an > ao:
        return True
    if an < ao:
        return False
    if math.isnan(p_old):
        return True
    if math.isnan(p_new):
        return False
    return p_new < p_old


def save_stat_significant_pathways(
    matches: set[str],
    dataframes: dict[str, pd.DataFrame],
    output_path: str,
) -> None:
    """Write Pathway / Z-score / P-value for *matches*, one row per pathway.

    For each pathway, keeps the row with the largest |Activation z-score| across
    all input tables (tie-break: lower P-value). Rows are sorted by |Z-score|
    descending. Output is CSV unless *output_path* ends in .tsv/.tab.
    """
    best_z: dict[str, float] = {}
    best_p: dict[str, float] = {}

    for _label, df in dataframes.items():
        for _, row in df.iterrows():
            name = str(row["Pathway"]).strip()
            if name not in matches:
                continue
            z_raw = row["Activation z-score"]
            p_raw = row["P-value"]
            zf = float(z_raw) if pd.notna(z_raw) else float("nan")
            pf = float(p_raw) if pd.notna(p_raw) else float("nan")
            if name not in best_z:
                best_z[name] = zf
                best_p[name] = pf
            elif _z_p_row_beats(zf, pf, best_z[name], best_p[name]):
                best_z[name] = zf
                best_p[name] = pf

    out_df = pd.DataFrame(
        [{"Pathway": nm, "Z-score": best_z[nm], "P-value": best_p[nm]} for nm in matches],
    )
    out_df["_abs_z"] = pd.to_numeric(out_df["Z-score"], errors="coerce").abs()
    out_df = out_df.sort_values(
        ["_abs_z", "P-value"],
        ascending=[False, True],
        na_position="last",
    ).drop(columns=["_abs_z"])

    print(f"\n{'='*60}")
    print(f" Statistically significant pathways ({len(out_df)} rows, sorted by |Z-score|)")
    print(f"{'='*60}")
    for _, r in out_df.iterrows():
        print(f"  - {r['Pathway']}  z={r['Z-score']}  p={r['P-value']}")
    print()

    out = Path(output_path)
    sep = "\t" if out.suffix.lower() in {".tsv", ".tab"} else ","
    out_df.to_csv(out, sep=sep, index=False, encoding="utf-8")
    print(f"Results saved to {out}")


def save_all_pathways(
    dataframes: dict[str, pd.DataFrame],
    output_path: str,
) -> None:
    """Build a long-format CSV of every pathway (deduplicated per source)."""
    rows: list[dict] = []

    for label, df in dataframes.items():
        pathway_col = [c for c in df.columns if c.strip().lower().rstrip("s") == "pathway"][0]
        pval_col = next((c for c in df.columns if c.strip().lower().replace("-", "") == "pvalue"), None)
        zscore_col = next((c for c in df.columns if "z-score" in c.lower() or "z_score" in c.lower()), None)

        for _, row in df.iterrows():
            z = pd.to_numeric(row.get(zscore_col), errors="coerce") if zscore_col else float("nan")
            rows.append({
                "pathway": row[pathway_col],
                "activation_z_score": z,
                "absolute_z_score": abs(z) if pd.notna(z) else float("nan"),
                "source": label,
                "p_value": row.get(pval_col) if pval_col else float("nan"),
            })

    result = pd.DataFrame(rows).sort_values(["pathway", "source"]).reset_index(drop=True)

    unique_pathways = result["pathway"].nunique()
    out = Path(output_path)
    result.to_csv(out, index=False)
    print(f"All pathways CSV ({len(result)} rows, {unique_pathways} unique) saved to {out}")


def save_intersecting_csv(
    matches: set[str],
    dataframes: dict[str, pd.DataFrame],
    output_path: str,
) -> None:
    """Build a long-format CSV for intersecting pathways with one row per
    pathway–source combination."""
    rows: list[dict] = []

    for label, df in dataframes.items():
        pathway_col = [c for c in df.columns if c.strip().lower().rstrip("s") == "pathway"][0]
        pval_col = next((c for c in df.columns if c.strip().lower().replace("-", "") == "pvalue"), None)
        zscore_col = next((c for c in df.columns if "z-score" in c.lower() or "z_score" in c.lower()), None)

        sub = df[df[pathway_col].isin(matches)]
        for _, row in sub.iterrows():
            z = pd.to_numeric(row.get(zscore_col), errors="coerce") if zscore_col else float("nan")
            rows.append({
                "pathway": row[pathway_col],
                "activation_z_score": z,
                "absolute_z_score": abs(z) if pd.notna(z) else float("nan"),
                "source": label,
                "p_value": row.get(pval_col) if pval_col else float("nan"),
            })

    result = pd.DataFrame(rows).sort_values(["pathway", "source"]).reset_index(drop=True)

    out = Path(output_path)
    result.to_csv(out, index=False)
    print(f"Intersecting pathways CSV ({len(result)} rows) saved to {out}")


# ---------------------------------------------------------------------------
# Output — Venn diagram
# ---------------------------------------------------------------------------

def generate_venn(sets: dict[str, set[str]], output_path: str) -> None:
    """Create a Venn diagram (1-, 2-, or 3-set) and save it as an image."""
    labels = list(sets.keys())
    set_values = list(sets.values())

    fig, ax = plt.subplots(figsize=(12, 10))

    if len(set_values) == 1:
        label = labels[0]
        n = len(set_values[0])
        ax.axis("off")
        ax.text(
            0.5,
            0.55,
            f"{label}",
            ha="center",
            va="center",
            fontsize=18,
            fontweight="bold",
            transform=ax.transAxes,
        )
        ax.text(
            0.5,
            0.43,
            f"{n} pathways (p < threshold)",
            ha="center",
            va="center",
            fontsize=14,
            transform=ax.transAxes,
        )
        v = None
    elif len(set_values) == 2:
        layout = Venn2Layout(fixed_subset_sizes=(1, 1, 1))
        v = venn2(set_values, set_labels=labels, ax=ax, layout_algorithm=layout)
    elif len(set_values) == 3:
        layout = Venn3Layout(fixed_subset_sizes=(1, 1, 1, 1, 1, 1, 1))
        v = venn3(set_values, set_labels=labels, ax=ax, layout_algorithm=layout)
    else:
        raise ValueError("Venn diagrams support only 1, 2 or 3 sets.")

    if v is not None:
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

def main(csv_paths: list[str], out_dir: str | Path = "output") -> None:
    """Load CSV/TSV IPA exports, find intersections, and produce outputs.

    With a single input file, only ``stat_significant_pathways.csv`` is written (no Venn
    diagrams or auxiliary CSVs). With 2–3 files, full comparison outputs are
    produced.
    """
    if not 1 <= len(csv_paths) <= 3:
        raise ValueError("Please provide 1, 2 or 3 CSV/TSV file paths.")

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    single = len(csv_paths) == 1

    pathway_sets: dict[str, set[str]] = {}
    dataframes: dict[str, pd.DataFrame] = {}
    for fp in csv_paths:
        label = Path(fp).stem
        pathway_sets[label], dataframes[label] = load_pathways(fp)
        print(f"Loaded {len(pathway_sets[label]):>4} pathways from {label}")

    matches = find_intersections(pathway_sets)

    save_stat_significant_pathways(matches, dataframes, str(out / "stat_significant_pathways.csv"))
    if single:
        print(
            "\nSingle input: wrote stat_significant_pathways.csv only "
            "(skipping Venn diagrams and stat-sig CSVs).\n"
        )
        return

    generate_venn(pathway_sets, str(out / "pathways_venn.png"))
    save_all_pathways(dataframes, str(out / "all_stat_sig_pathways.csv"))
    save_intersecting_csv(matches, dataframes, str(out / "overlapping_stat_sig_pathways.csv"))
    generate_venn(pathway_sets, str(out / "stat_sig_pathways_venn.png"))


# ---------------------------------------------------------------------------
# CLI entry-point
# ---------------------------------------------------------------------------

def cli() -> None:
    parser = argparse.ArgumentParser(
        description="Identify intersecting pathways across 1–3 CSV/TSV files.",
    )
    parser.add_argument(
        "csv_files",
        nargs="+",
        help="Paths to 1, 2 or 3 CSV/TSV files containing a 'Pathway' column.",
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
