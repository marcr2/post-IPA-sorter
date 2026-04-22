#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

step1() {
    echo "=== Step 1: Finding intersecting pathways (p < 0.05) ==="
    echo "    → output/stat_significant_pathways.csv"
    echo "    → output/pathways_venn.png"
    echo ""
    python src/dmp_data_matcher.py "$@"
}

step2() {
    echo "=== Step 2: Building combined CSV & Venn diagram ==="
    echo "    → output/relevant_pathways_combined.csv"
    echo "    → output/relevant_pathways_venn.png"
    echo ""
    python src/build_combined_csv.py "$@"
    python src/venn_relevant_pathways.py
}

run_all() {
    step1 "$@"
    echo ""
    step2 "$@"
    echo ""
    echo "=== Pipeline complete. Outputs are in output/ ==="
}

show_menu() {
    echo ""
    echo "DMP Sorter Pipeline"
    echo "==================="
    echo "  1) Find intersecting pathways             → stat_significant_pathways.csv, pathways_venn.png"
    echo "  2) Build combined CSV & Venn diagram       → relevant_pathways_combined.csv, relevant_pathways_venn.png"
    echo "  3) Run all steps (1–2)"
    echo "  q) Quit"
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
