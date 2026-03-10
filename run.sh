#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

step1() {
    echo "=== Step 1: Finding intersecting pathways (p < 0.05) ==="
    echo "    → output/matching_pathways.txt"
    echo "    → output/pathways_venn.png"
    echo ""
    python src/dmp_data_matcher.py \
        input/dmp_ny_np_loose.csv \
        input/dmp_ny_np_strict.csv \
        input/dmp_ny_paired_strict.csv
}

step2() {
    echo "=== Step 2: Filtering for breast-cancer relevant pathways ==="
    echo "    → output/filtered_pathways.txt"
    echo ""
    python src/filter_pathways.py
}

step3() {
    echo "=== Step 3: Building combined CSV & Venn diagram ==="
    echo "    → output/relevant_pathways_combined.csv"
    echo "    → output/relevant_pathways_venn.png"
    echo ""
    python src/build_combined_csv.py
    python src/venn_relevant_pathways.py
}

run_all() {
    step1
    echo ""
    step2
    echo ""
    step3
    echo ""
    echo "=== Pipeline complete. Outputs are in output/ ==="
}

show_menu() {
    echo ""
    echo "DMP Sorter Pipeline"
    echo "==================="
    echo "  1) Find intersecting pathways        → matching_pathways.txt, pathways_venn.png"
    echo "  2) Filter breast-cancer pathways      → filtered_pathways.txt"
    echo "  3) Build combined CSV & Venn diagram  → relevant_pathways_combined.csv, relevant_pathways_venn.png"
    echo "  4) Run all steps (1–3)"
    echo "  q) Quit"
    echo ""
}

if [[ $# -gt 0 ]]; then
    case "$1" in
        1) step1 ;;
        2) step2 ;;
        3) step3 ;;
        all) run_all ;;
        *)
            echo "Usage: $0 [1|2|3|all]" >&2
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
        3) echo ""; step3 ;;
        4) echo ""; run_all ;;
        q|Q) echo "Bye."; exit 0 ;;
        *) echo "Invalid choice. Please enter 1, 2, 3, 4, or q." ;;
    esac
done
