"""DMP Data Matcher — identify intersecting pathways across CSV datasets.

Reads 1–3 CSV/TSV IPA exports, p-filters each, then emits two branches:

  * ``z-scores`` — strict subset: rows with a numeric Activation z-score and
    ``|Z| >= z_threshold``.
  * ``all-pathways`` — every p-significant row, regardless of whether the
    Z-score is present, missing, or below the magnitude threshold. This is
    a superset of ``z-scores``.

For each branch, the following are written:

  * ``<file_label>_Pathways.csv`` — one CSV per input file with all
    statistically significant pathways for that source (columns:
    ``Pathway, Z-score, P-value, Molecules``; one row per pathway).
  * ``overlapping_Pathways.csv`` — multi-input only. The intersection of
    pathway names across sources, deduplicated to one row per pathway using
    the source with the largest |Z-score| (tie-break: lower P-value).
    Same column schema as the per-source files; this is the input fed to
    the hypergeometric / discovery step.
  * ``overlapping_pathways_venn.png`` — multi-input only.

The two branches are emitted into separate subdirectories under the run's
output folder:

    <out_dir>/z-scores/
    <out_dir>/all-pathways/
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


def split_by_zscore(
    df: pd.DataFrame,
    z_threshold: float = 1.5,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Derive the two analysis branches from a canonicalized, p-filtered frame.

    Returns
    -------
    (z_df, all_df)
        ``z_df``   — rows with numeric Activation z-score and ``|z| >= z_threshold``.
        ``all_df`` — every p-significant row (full input, unchanged).

    The ``all_df`` branch is a superset of ``z_df``: it includes pathways with
    no Z-score, with sub-threshold |Z|, and with above-threshold |Z|.
    """
    z = pd.to_numeric(df["Activation z-score"], errors="coerce")
    z_mask = z.notna() & (z.abs() >= z_threshold)
    return df[z_mask].copy(), df.copy()


def load_pathways_branched(
    filepath: str,
    p_threshold: float = 0.05,
    z_threshold: float = 1.5,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load + canonicalize + p-filter, then derive the two branches.

    Returns ``(z_df, all_df)``; see :func:`split_by_zscore` for branch semantics.
    """
    _, df = load_pathways(filepath, p_threshold=p_threshold)
    return split_by_zscore(df, z_threshold=z_threshold)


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


_SCHEMA_COLUMNS: tuple[str, ...] = ("Pathway", "Z-score", "P-value", "Molecules")


def _dedupe_best_per_pathway(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse a canonicalized DataFrame to one row per pathway.

    Picks the row with the largest |Activation z-score| per pathway
    (tie-break: lower P-value). Rows whose Activation z-score is NaN sort
    last, so a NaN-Z row only wins when no Z-bearing row exists for that
    pathway — the same rule applies whether the input is the strict z-score
    branch or the all-pathways branch (where Z-bearing and NaN-Z rows
    coexist).
    """
    if df.empty:
        return df
    work = df.copy()
    work["_abs_z"] = pd.to_numeric(work["Activation z-score"], errors="coerce").abs()
    work["_p"] = pd.to_numeric(work["P-value"], errors="coerce")
    work = work.sort_values(
        ["Pathway", "_abs_z", "_p"],
        ascending=[True, False, True],
        na_position="last",
    )
    work = work.drop_duplicates(subset=["Pathway"], keep="first")
    return work.drop(columns=["_abs_z", "_p"])


def _format_output_row(row: pd.Series) -> dict[str, object]:
    """Project a canonicalized row into the on-disk schema."""
    mol = row.get("Molecules", "")
    if mol is None or (isinstance(mol, float) and pd.isna(mol)):
        mol = ""
    return {
        "Pathway": str(row["Pathway"]).strip(),
        "Z-score": pd.to_numeric(row.get("Activation z-score"), errors="coerce"),
        "P-value": pd.to_numeric(row.get("P-value"), errors="coerce"),
        "Molecules": str(mol).strip(),
    }


def save_per_source_pathways(
    label: str,
    df: pd.DataFrame,
    output_path: str,
) -> None:
    """Write ``<label>_Pathways.csv`` for a single source.

    Schema (one row per pathway):
        ``Pathway, Z-score, P-value, Molecules``

    Rows are sorted by |Z-score| descending (NaN |Z| sorts last) and then by
    P-value ascending. The frame is the post-filter DataFrame for this
    source (P-value cutoff already applied; for the z-scores branch
    ``|Z| >= z_threshold`` is also applied upstream).
    """
    if df.empty:
        out = pd.DataFrame(columns=list(_SCHEMA_COLUMNS))
    else:
        deduped = _dedupe_best_per_pathway(df)
        rows = [_format_output_row(r) for _, r in deduped.iterrows()]
        out = pd.DataFrame(rows, columns=list(_SCHEMA_COLUMNS))
        if not out.empty:
            out["_abs_z"] = pd.to_numeric(out["Z-score"], errors="coerce").abs()
            out = out.sort_values(
                ["_abs_z", "P-value"],
                ascending=[False, True],
                na_position="last",
            ).drop(columns=["_abs_z"])

    target = Path(output_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(target, index=False)
    print(f"Per-source pathways CSV ({len(out)} rows) saved to {target} [{label}]")


def save_overlapping_pathways(
    matches: set[str],
    dataframes: dict[str, pd.DataFrame],
    output_path: str,
) -> None:
    """Write ``overlapping_Pathways.csv`` for the intersection of *matches*.

    For each pathway in *matches*, picks the single source row with the
    largest |Activation z-score| across all input tables (tie-break: lower
    P-value). Molecules come from that single best source.

    Schema (one row per pathway):
        ``Pathway, Z-score, P-value, Molecules``

    Rows are sorted by |Z-score| descending. This is the file that feeds
    the hypergeometric / discovery step downstream.
    """
    best: dict[str, dict[str, object]] = {}

    for _label, df in dataframes.items():
        if df.empty:
            continue
        for _, row in df.iterrows():
            name = str(row["Pathway"]).strip()
            if name not in matches:
                continue
            z_raw = row.get("Activation z-score")
            p_raw = row.get("P-value")
            zf = float(z_raw) if pd.notna(z_raw) else float("nan")
            pf = float(p_raw) if pd.notna(p_raw) else float("nan")
            mol_val = row.get("Molecules", "")
            if mol_val is None or (isinstance(mol_val, float) and pd.isna(mol_val)):
                mol_val = ""
            cand = {
                "z": zf,
                "p": pf,
                "molecules": str(mol_val).strip(),
            }
            cur = best.get(name)
            if cur is None or _z_p_row_beats(zf, pf, float(cur["z"]), float(cur["p"])):
                best[name] = cand

    rows = [
        {
            "Pathway": name,
            "Z-score": cand["z"],
            "P-value": cand["p"],
            "Molecules": cand["molecules"],
        }
        for name, cand in best.items()
    ]
    out_df = pd.DataFrame(rows, columns=list(_SCHEMA_COLUMNS))
    if not out_df.empty:
        out_df["_abs_z"] = pd.to_numeric(out_df["Z-score"], errors="coerce").abs()
        out_df = out_df.sort_values(
            ["_abs_z", "P-value"],
            ascending=[False, True],
            na_position="last",
        ).drop(columns=["_abs_z"])

    target = Path(output_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(target, index=False)
    print(f"Overlapping pathways CSV ({len(out_df)} rows) saved to {target}")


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

BRANCH_NAMES: tuple[str, str] = ("z-scores", "all-pathways")


def _emit_branch_outputs(
    branch_label: str,
    dataframes: dict[str, pd.DataFrame],
    branch_dir: Path,
    single: bool,
) -> None:
    """Write per-branch Step 1 artifacts to *branch_dir*.

    Always writes one ``<file_label>_Pathways.csv`` per input source.
    For 2–3 inputs, additionally writes ``overlapping_Pathways.csv`` and
    ``overlapping_pathways_venn.png``.
    """
    branch_dir.mkdir(parents=True, exist_ok=True)

    pathway_sets: dict[str, set[str]] = {
        label: set(df["Pathway"]) for label, df in dataframes.items()
    }

    print(f"\n--- Branch: {branch_label} ---")
    for label, s in pathway_sets.items():
        print(f"  {label}: {len(s)} pathways")

    for label, df in dataframes.items():
        save_per_source_pathways(
            label,
            df,
            str(branch_dir / f"{label}_Pathways.csv"),
        )

    if single:
        print(
            f"  Single input ({branch_label}): wrote <file>_Pathways.csv "
            f"(skipping overlap CSV and Venn).",
        )
        return

    if pathway_sets and any(pathway_sets.values()):
        matches = find_intersections(pathway_sets)
    else:
        matches = set()

    save_overlapping_pathways(
        matches,
        dataframes,
        str(branch_dir / "overlapping_Pathways.csv"),
    )
    generate_venn(pathway_sets, str(branch_dir / "overlapping_pathways_venn.png"))


def main(
    csv_paths: list[str],
    out_dir: str | Path = "output",
    *,
    p_threshold: float = 0.05,
    z_threshold: float = 1.5,
) -> None:
    """Load CSV/TSV IPA exports, derive the two analysis branches, and produce
    per-branch outputs.

    Each input is canonicalized once and filtered by P-value, then routed into:

      * ``z-scores`` — rows with numeric Z and ``|Z| >= z_threshold``
      * ``all-pathways`` — every p-significant row (with or without Z-score)

    Both branches are written to ``<out_dir>/z-scores/`` and ``<out_dir>/all-pathways/``.
    """
    if not 1 <= len(csv_paths) <= 3:
        raise ValueError("Please provide 1, 2 or 3 CSV/TSV file paths.")

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    single = len(csv_paths) == 1

    z_dataframes: dict[str, pd.DataFrame] = {}
    all_dataframes: dict[str, pd.DataFrame] = {}
    for fp in csv_paths:
        label = Path(fp).stem
        z_df, all_df = load_pathways_branched(
            fp, p_threshold=p_threshold, z_threshold=z_threshold,
        )
        z_dataframes[label] = z_df
        all_dataframes[label] = all_df
        print(
            f"Loaded {label}: {len(z_df):>4} z-score rows "
            f"(|z| >= {z_threshold}), {len(all_df):>4} total rows"
        )

    _emit_branch_outputs("z-scores", z_dataframes, out / "z-scores", single)
    _emit_branch_outputs("all-pathways", all_dataframes, out / "all-pathways", single)


# ---------------------------------------------------------------------------
# CLI entry-point
# ---------------------------------------------------------------------------

def cli() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Identify intersecting pathways across 1–3 CSV/TSV files. "
            "Outputs are split into z-scores/ and all-pathways/ subdirectories."
        ),
    )
    parser.add_argument(
        "csv_files",
        nargs="+",
        help="Paths to 1, 2 or 3 CSV/TSV files containing a 'Pathway' column.",
    )
    parser.add_argument(
        "--out-dir",
        default="output",
        help="Output directory (will contain z-scores/ and all-pathways/).",
    )
    parser.add_argument(
        "--p-threshold",
        type=float,
        default=0.05,
        help="Keep rows with P-value < threshold (default: 0.05).",
    )
    parser.add_argument(
        "--z-threshold",
        type=float,
        default=1.5,
        help="z-scores branch keeps |Z| >= threshold (default: 1.5).",
    )
    args = parser.parse_args()

    try:
        main(
            args.csv_files,
            out_dir=args.out_dir,
            p_threshold=float(args.p_threshold),
            z_threshold=float(args.z_threshold),
        )
    except (FileNotFoundError, KeyError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    # Example invocation:
    #   python src/dmp_data_matcher.py input/dmp_ny_np_loose.csv input/dmp_ny_np_strict.csv input/dmp_ny_paired_strict.csv
    cli()
