#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

# Default output root (per-run timestamped subfolders are created underneath).
OUT_ROOT="${OUT_ROOT:-output}"

step1() {
    echo "=== Step 1: Split inputs by Z-score validity (p < 0.05) ==="
    echo "    Outputs go under ${OUT_ROOT}/<DATE_TIMESTAMP>/{z-scores,all-pathways}/:"
    echo "      → <file_label>_Pathways.csv      (one per input file)"
    echo "      → overlapping_Pathways.csv       (multi-input only)"
    echo "      → overlapping_pathways_venn.png  (multi-input only)"
    echo ""
    local run_dir
    run_dir="${OUT_ROOT}/$(date +%Y-%m-%d_%H%M%S)_1"
    mkdir -p "${run_dir}/z-scores" "${run_dir}/all-pathways"
    echo "    run dir: ${run_dir}"
    python src/dmp_data_matcher.py --out-dir "${run_dir}" "$@"
    echo "${run_dir}"
}

step2() {
    echo "=== Step 2: Build z-score barplot ==="
    echo "    Reads:  <run_dir>/z-scores/<file_label>_Pathways.csv"
    echo "    Writes: <run_dir>/z-scores/zscore_barplot.png"
    echo ""
    local run_dir="$1"; shift
    python -c "
import sys
sys.path.insert(0, '.')
from pathlib import Path
from src.pipeline import run_step2
res = run_step2([Path(p) for p in sys.argv[1:]], out_dir=Path('${run_dir}'))
print('  ok=' + str(res.ok) + '  metrics=' + str(res.metrics))
" "$@"
}

run_all() {
    local run_dir
    run_dir="$(step1 "$@" | tail -n 1)"
    echo ""
    step2 "${run_dir}" "$@"
    echo ""
    echo "=== Pipeline complete. Outputs are in ${run_dir}/ ==="
}

show_menu() {
    echo ""
    echo "DMP Sorter Pipeline"
    echo "==================="
    echo "  1) Step 1: split by Z-score                → <run>/{z-scores,all-pathways}/<file>_Pathways.csv (+ overlapping_Pathways.csv if multi-input)"
    echo "  2) Step 2: z-score barplot                 → <run>/z-scores/zscore_barplot.png"
    echo "  3) Run all steps (1–2)"
    echo "  q) Quit"
    echo ""
    echo "Note: For full branched Discovery, prefer the GUI (run_gui.sh)."
    echo ""
}

if [[ $# -gt 0 ]]; then
    case "$1" in
        1) shift; step1 "$@" ;;
        2) shift; step2 "$@" ;;
        all) shift; run_all "$@" ;;
        *)
            echo "Usage: $0 [1|2|all] [csv1 (csv2) (csv3)]" >&2
            exit 1
            ;;
    esac
    exit 0
fi

while true; do
    show_menu
    read -rp "Select an option: " choice
    case "$choice" in
        1) echo ""; step1 ;;
        2) echo ""; step2 ;;
        3) echo ""; run_all ;;
        q|Q) echo "Bye."; exit 0 ;;
        *) echo "Invalid choice. Please enter 1, 2, 3, or q." ;;
    esac
done
