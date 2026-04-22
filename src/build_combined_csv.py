from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import pandas as pd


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
        return ","


def _find_header_row(path: Path, delimiter: str) -> int:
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


def _load_ipa_table(path: Path) -> pd.DataFrame:
    delim = _detect_delimiter(path)
    header_row = _find_header_row(path, delim)
    return pd.read_csv(path, sep=delim, header=header_row, skip_blank_lines=False)


def _ipa_molecules_to_gene_csv(raw: object) -> str:
    """Turn IPA Molecules cell into comma-separated gene symbols (strip parentheticals)."""
    if raw is None or (isinstance(raw, float) and pd.isna(raw)):
        return ""
    s = str(raw).strip()
    if not s or s.lower() in ("nan", "none", "<na>"):
        return ""
    ordered: list[str] = []
    seen: set[str] = set()
    for chunk in s.split(","):
        tok = chunk.strip()
        if not tok:
            continue
        gene = tok.split("(")[0].strip()
        if gene and gene not in seen:
            seen.add(gene)
            ordered.append(gene)
    return ",".join(ordered)


def _canonicalize_ipa_table(df: pd.DataFrame, source_name: str) -> pd.DataFrame:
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
            f"No pathway column found in {source_name}. Available columns: {list(df.columns)}"
        )

    p_col = pick("P-value", "P Value", "p_value", "pvalue")
    logp_col = pick("-log(p-value)", "-log(p value)", "-log10(p-value)", "-log10(p value)")
    z_col = pick("Activation z-score", "Activation z score", "z-score", "z score")
    mol_col = pick("Molecules", "Genes", "Gene Symbols")

    out = pd.DataFrame()
    out["Pathway"] = df[pathway_col].astype(str).str.strip()

    if p_col is not None:
        out["P-value"] = pd.to_numeric(df[p_col], errors="coerce")
    elif logp_col is not None:
        logp = pd.to_numeric(df[logp_col], errors="coerce")
        out["P-value"] = pd.to_numeric((10.0 ** (-logp)), errors="coerce")
    else:
        out["P-value"] = pd.NA

    if z_col is not None:
        out["Activation z-score"] = pd.to_numeric(df[z_col], errors="coerce")
    else:
        out["Activation z-score"] = pd.NA

    if mol_col is not None:
        out["Genes"] = df[mol_col].apply(_ipa_molecules_to_gene_csv)

    return out


def _read_relevant_pathways(path: Path) -> set[str]:
    """Load pathway names from a TSV/CSV with a Pathway (or Pathways) column."""
    suf = path.suffix.lower()
    if suf in {".tsv", ".tab"}:
        df = pd.read_csv(path, sep="\t", encoding="utf-8-sig")
    elif suf == ".csv":
        df = pd.read_csv(path, sep=",", encoding="utf-8-sig")
    else:
        raise ValueError(f"Pathway list must be .tsv or .csv, not {path.suffix or '(no extension)'}: {path}")

    lower = {str(c).strip().lower(): c for c in df.columns}
    col = lower.get("pathway") or lower.get("pathways")
    if col is None:
        raise KeyError(f"No Pathway column in {path}. Columns: {list(df.columns)}")

    out: set[str] = set()
    for x in df[col]:
        if pd.isna(x):
            continue
        s = str(x).strip()
        if s:
            out.add(s)
    return out


def build_combined_csv(
    csv_files: list[Path],
    relevant_pathways_path: Path,
    output_csv: Path,
    p_threshold: float = 0.05,
) -> int:
    relevant = _read_relevant_pathways(relevant_pathways_path)

    rows: list[dict] = []
    for fp in csv_files:
        label = fp.stem
        raw = _load_ipa_table(fp)
        df = _canonicalize_ipa_table(raw, source_name=fp.name)

        df["Pathway"] = df["Pathway"].astype(str).str.strip()
        df = df[df["Pathway"].isin(relevant)]

        if "P-value" in df.columns:
            df["P-value"] = pd.to_numeric(df["P-value"], errors="coerce")
            df = df[df["P-value"].notna() & (df["P-value"] <= p_threshold)]

        for _, r in df.iterrows():
            z_num = pd.to_numeric(r.get("Activation z-score"), errors="coerce")
            abs_z = abs(float(z_num)) if pd.notna(z_num) else None
            rows.append({
                "pathway": r["Pathway"],
                "p_value": r.get("P-value"),
                "activation_z_score": z_num if pd.notna(z_num) else r.get("Activation z-score"),
                "absolute_z_score": abs_z,
                "source": label,
            })

    rows.sort(key=lambda r: r["pathway"])
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(output_csv, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "pathway",
                "p_value",
                "activation_z_score",
                "absolute_z_score",
                "source",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} rows to {output_csv}")
    return len(rows)


def cli() -> None:
    parser = argparse.ArgumentParser(
        description="Build a combined CSV of relevant pathways across input IPA CSV/TSV files.",
    )
    parser.add_argument(
        "csv_files",
        nargs="+",
        help="2 or 3 delimited files (CSV/TSV IPA exports) to scan for relevant pathways.",
    )
    parser.add_argument(
        "--relevant",
        default="output/stat_significant_pathways.csv",
        help="Path to CSV/TSV with a Pathway column (default: output/stat_significant_pathways.csv).",
    )
    parser.add_argument(
        "--out",
        default="output/relevant_pathways_combined.csv",
        help="Output CSV path (default: output/relevant_pathways_combined.csv).",
    )
    parser.add_argument(
        "--p-threshold",
        type=float,
        default=0.05,
        help="Keep only rows with P-value <= threshold (default: 0.05).",
    )
    args = parser.parse_args()

    try:
        csv_files = [Path(p) for p in args.csv_files]
        relevant_path = Path(args.relevant)
        out_csv = Path(args.out)
        for fp in csv_files:
            if not fp.is_file():
                raise FileNotFoundError(f"CSV file not found: {fp}")
        if not relevant_path.is_file():
            raise FileNotFoundError(f"Relevant-pathways file not found: {relevant_path}")

        build_combined_csv(
            csv_files=csv_files,
            relevant_pathways_path=relevant_path,
            output_csv=out_csv,
            p_threshold=float(args.p_threshold),
        )
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    cli()
