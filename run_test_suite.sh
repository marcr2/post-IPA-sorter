#!/bin/bash
# Complete test suite for Step 1 refactor
# Runs: gene set build → validation → pipeline test (if data available)

set -e  # Exit on error

echo "=========================================================================="
echo "Step 1 Refactor: Complete Test Suite"
echo "=========================================================================="
echo ""

# Check Python
if ! command -v python3 &> /dev/null; then
    echo "ERROR: python3 not found. Please install Python 3.7+"
    exit 1
fi

PYTHON=python3

# Step 1: Build gene sets
echo "Step 1/3: Building TCGA-BRCA gene sets..."
echo "----------------------------------------------------------------------"
if $PYTHON test_refactor.py; then
    echo "✓ Gene sets built successfully"
else
    echo "✗ Failed to build gene sets"
    exit 1
fi
echo ""

# Step 2: Validate gene sets
echo "Step 2/3: Validating gene set contents..."
echo "----------------------------------------------------------------------"
cd validation
if $PYTHON validate_tcga_gene_sets.py; then
    echo "✓ Validation passed"
else
    echo "✗ Validation failed"
    cd ..
    exit 1
fi
cd ..
echo ""

# Step 3: Test pipeline (if input data exists)
echo "Step 3/3: Testing pipeline integration..."
echo "----------------------------------------------------------------------"
if [ -d "input/dmp_data_IPA" ] && [ -f "input/post-filter-inputs/probe_gene_map.tsv" ]; then
    echo "Input data found - running full pipeline test..."
    $PYTHON -c "
import sys
sys.path.insert(0, 'src')
import pandas as pd
from pathway_discovery import run_pipeline, PipelineConfig
from build_pathway_df import build_pathway_table, load_gene_reference

# Find first IPA file
import glob
ipa_files = glob.glob('input/dmp_data_IPA/*.csv')
if not ipa_files:
    print('No IPA files found')
    sys.exit(1)

print(f'Testing with: {ipa_files[0]}')

# Load data
pathway_df = build_pathway_table(ipa_files[0])
probe_gene_map = pd.read_csv('input/post-filter-inputs/probe_gene_map.tsv', sep='\t')
gene_ref = load_gene_reference('input/post-filter-inputs/pathway_df_with_sources.tsv')
pathway_df['Genes'] = pathway_df['Pathway'].map(lambda pw: gene_ref.get(pw, ''))

# Run pipeline
config = PipelineConfig.from_env()
results = run_pipeline(pathway_df, probe_gene_map, config, source_label='TEST')

# Summary
passed = (results['bc_relevance_best_qval'] <= 0.05).sum()
total = len(results)
print(f'\nPipeline test complete:')
print(f'  Pathways passing gate (q <= 0.05): {passed} / {total}')
print(f'  Results saved to: results/pathway_discovery_ranking_TEST.csv')
"
    if [ $? -eq 0 ]; then
        echo "✓ Pipeline test passed"
    else
        echo "✗ Pipeline test failed"
        exit 1
    fi
else
    echo "⊘ Input data not found - skipping pipeline test"
    echo "  (This is OK - gene sets were built and validated successfully)"
    echo ""
    echo "To test the full pipeline, add your IPA data to:"
    echo "  input/dmp_data_IPA/*.csv"
    echo "  input/post-filter-inputs/probe_gene_map.tsv"
    echo "  input/post-filter-inputs/pathway_df_with_sources.tsv"
fi
echo ""

# Final summary
echo "=========================================================================="
echo "Test Suite Complete!"
echo "=========================================================================="
echo ""
echo "✓ TCGA-BRCA gene sets built and validated"
echo "✓ Gene sets saved to: data/reference_gene_sets/"
echo ""
echo "Next steps:"
echo "  - Review results in: data/reference_gene_sets/"
echo "  - Run full pipeline with your IPA data"
echo "  - See QUICKSTART.md for detailed usage"
echo ""
