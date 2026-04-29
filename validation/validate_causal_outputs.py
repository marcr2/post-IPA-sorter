from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

REQUIRED_COLUMNS = [
    "a",
    "interaction_type",
    "directed",
    "acting_on",
    "b",
    "sign",
    "source_tier",
    "confidence",
    "conflict_flag",
    "conflict_note",
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def validate_causal_edges(path: Path) -> tuple[int, int]:
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = reader.fieldnames or []
        if cols != REQUIRED_COLUMNS:
            raise ValueError(f"Invalid causal_edges.tsv columns: {cols}")
        rows = list(reader)
    conflicts = sum(1 for row in rows if (row.get("conflict_flag") or "").lower() == "true")
    return len(rows), conflicts


def main() -> int:
    ap = argparse.ArgumentParser(description="Validate causal reconstruction artifacts.")
    ap.add_argument("--out-dir", required=True, help="Directory containing causal artifacts.")
    ap.add_argument(
        "--golden-edges",
        default="",
        help="Optional golden causal_edges.tsv path for deterministic byte check.",
    )
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    edges = out_dir / "causal_edges.tsv"
    mermaid = out_dir / "causal_network.mmd"
    summary = out_dir / "causal_summary.md"

    for p in (edges, mermaid, summary):
        if not p.is_file():
            raise FileNotFoundError(f"Missing required artifact: {p}")

    edge_count, conflict_count = validate_causal_edges(edges)
    print(f"[ok] schema check: {edges}")
    print(f"[ok] edge_count={edge_count} conflict_count={conflict_count}")

    if args.golden_edges:
        golden = Path(args.golden_edges)
        if not golden.is_file():
            raise FileNotFoundError(f"Golden file not found: {golden}")
        if _sha256(edges) != _sha256(golden):
            raise ValueError(
                "Determinism check failed: causal_edges.tsv differs from golden file."
            )
        print(f"[ok] deterministic bytes match golden: {golden}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
