# Step 1 Refactor Validation

This directory contains validation scripts and comparison results for the TCGA-BRCA gene-set refactor.

## Quick Start

### 1. Build TCGA-BRCA Gene Sets

```python
from src.data_acquisition import build_tcga_brca_gene_sets

# Standard build (no methylation, ~50MB download)
gene_sets = build_tcga_brca_gene_sets(
    cache_dir="data/tcga_brca",
    output_dir="data/reference_gene_sets",
    include_methylation=False,
    rebuild=True,  # Force fresh download
)
```

### 2. Validate Gene Set Contents

```bash
cd validation
python validate_tcga_gene_sets.py
```

This checks:
- ✓ TCGA_BRCA_DE_UP contains known BC overexpressed genes (ERBB2, MKI67, etc.)
- ✓ TCGA_BRCA_RECURRENT_MUTATIONS contains known drivers (PIK3CA, TP53, CDH1, etc.)
- ✓ Gene set sizes are reasonable (100-5000 for DE, 50-500 for mutations)
- ✓ Subtype-specific sets exist (Luminal A/B, HER2, Basal)

### 3. Run Pipeline Comparison (Before vs. After)

**Before (old multi-disease databases)**:

```python
# Temporarily restore old configuration
# Edit src/pathway_discovery.py:
#   BC_GATING_SOURCES = {
#       "DisGeNET": None,
#       "GWAS_Catalog_2025": None,
#       "Jensen_DISEASES_Experimental_2025": None,
#       "OMIM_Expanded": None,
#   }

from src.pathway_discovery import run_pipeline
from src.build_pathway_df import build_pathway_table, load_gene_reference

# Load one cohort (e.g., ny_paired_strict)
pathway_df = build_pathway_table("input/dmp_data_IPA/dmp_ny_paired_strict.csv")
probe_gene_map = pd.read_csv("input/post-filter-inputs/probe_gene_map.tsv", sep="\t")

# Add genes
gene_ref = load_gene_reference("input/post-filter-inputs/pathway_df_with_sources.tsv")
pathway_df["Genes"] = pathway_df["Pathway"].map(lambda pw: gene_ref.get(pw, ""))

# Run pipeline
results_before = run_pipeline(pathway_df, probe_gene_map, source_label="paired_BEFORE")
```

**After (TCGA-BRCA gene sets)**:

```python
# Use new configuration (default)
results_after = run_pipeline(pathway_df, probe_gene_map, source_label="paired_AFTER")
```

**Compare**:

```python
comparison = pd.DataFrame({
    "Pathway": results_before["Pathway"],
    "Before_Qvalue": results_before["Best_Overlap_Qvalue"],
    "After_Qvalue": results_after["bc_relevance_best_qval"],
    "Before_Passed_Gate": results_before["Best_Overlap_Qvalue"] <= 0.05,
    "After_Passed_Gate": results_after["bc_relevance_best_qval"] <= 0.05,
    "After_Subtype_Coverage": results_after["subtype_coverage"],
    "After_Evidence_Types": results_after["evidence_types"],
})

comparison.to_csv("validation/step1_refactor_comparison.tsv", sep="\t", index=False)
```

## Expected Outcomes

### Positive Controls (Should Pass Gate)

These pathways are well-established in BC biology and should achieve q < 0.05:

| Pathway | Expected TCGA-BRCA Matches | Expected Evidence | Expected Subtypes |
|---------|---------------------------|-------------------|-------------------|
| PI3K/AKT Signaling | TCGA_BRCA_RECURRENT_MUTATIONS, TCGA_BRCA_DE_UP | expression, mutation | pan |
| Estrogen Receptor Signaling | TCGA_BRCA_DE_UP, TCGA_BRCA_LUMINAL_A_UP | expression | pan, luminal_a |
| BRCA1/BRCA2 DNA Damage Response | TCGA_BRCA_DE_UP | expression | pan |
| p53 Signaling | TCGA_BRCA_RECURRENT_MUTATIONS, TCGA_BRCA_BASAL_UP | expression, mutation | basal, pan |
| CDH1 / E-cadherin | TCGA_BRCA_RECURRENT_MUTATIONS | mutation | pan |

**Validation**: After refactor, all positive controls should:
- Have bc_relevance_best_qval < 0.05
- Show relevant subtype coverage
- Show appropriate evidence types

### Negative Controls (Should NOT Pass Gate)

These pathways should fail to reach q < 0.05:

- Neurodegenerative disease pathways (Alzheimer's, Parkinson's)
- Cardiac ion channel pathways
- Olfactory receptor signaling
- Male reproductive system pathways

**Validation**: After refactor, negative controls should:
- Have bc_relevance_best_qval > 0.05 (or NaN if no overlap at all)
- Not pass the Step 4 gate

### Quantitative Metrics to Track

**Before Refactor**:
- Total gating gene sets: ~30,000+ (all diseases)
- Pathways passing Step 4 gate (q ≤ 0.05): ?
- Q-value distribution: ?
- Top-ranked pathways: ?

**After Refactor**:
- Total gating gene sets: ~15-20 (TCGA-BRCA only)
- Pathways passing Step 4 gate (q ≤ 0.05): ? (expected: tighter, more BC-specific)
- Q-value distribution: ? (expected: tighter, more significant for genuine BC signals)
- Top-ranked pathways: ? (expected: more BC-specific)
- Subtype representation: Should see luminal_a, luminal_b, basal, her2 coverage

## Interpreting Results

### Good Signs (Refactor Working)

1. **Tighter q-values**: Genuine BC pathways have q-values 2-3 orders of magnitude lower
2. **More BC-specific top results**: Top-ranked pathways are known BC mechanisms
3. **Subtype diversity**: Hits include luminal_a, luminal_b, basal, her2 (not just pan)
4. **Evidence diversity**: Hits include expression, mutation, and optionally methylation
5. **Negative controls fail**: Non-BC pathways do NOT pass gate
6. **Fewer total hits, but higher quality**: Step 4 gate may pass fewer pathways, but they're more BC-relevant

### Red Flags (Potential Issues)

1. **No pathways pass gate**: Too stringent, or gene sets are empty/broken
2. **Negative controls pass gate**: Gene sets are too broad or promiscuous
3. **All hits are "pan", no subtype specificity**: Subtype-specific DE sets missing or broken
4. **Q-values too high**: Gene sets don't overlap with IPA pathways (check gene symbol mapping)

## Troubleshooting

### Issue: No TCGA-BRCA gene sets found

**Symptom**: `WARNING: No TCGA-BRCA gene sets found - run build_tcga_brca_gene_sets() first`

**Solution**:
```python
from src.data_acquisition import build_tcga_brca_gene_sets
gene_sets = build_tcga_brca_gene_sets(rebuild=True)
```

### Issue: All q-values are NaN

**Symptom**: `bc_relevance_best_qval` is NaN for all pathways

**Possible causes**:
- Gene symbol mismatch between IPA pathways and TCGA-BRCA gene sets
- Background gene universe is empty
- TCGA-BRCA gene sets are empty

**Diagnosis**:
```python
# Check gene overlap
from pathlib import Path
gene_sets = {}
for gmt_file in Path("data/reference_gene_sets").glob("*.gmt"):
    with open(gmt_file) as f:
        for line in f:
            parts = line.strip().split('\t')
            set_name = parts[0]
            genes = parts[2:]
            gene_sets[set_name] = genes

# Check background
import pandas as pd
probe_gene_map = pd.read_csv("input/post-filter-inputs/probe_gene_map.tsv", sep="\t")
background_genes = set(probe_gene_map["Gene"].dropna().unique())

# Check overlap
for set_name, genes in gene_sets.items():
    overlap = set(genes) & background_genes
    print(f"{set_name}: {len(genes)} genes total, {len(overlap)} in background")
```

### Issue: Download failures

**Symptom**: HTTP errors when downloading TCGA-BRCA data

**Solutions**:
- Check internet connection
- UCSC Xena may be temporarily down: wait and retry
- cBioPortal API may be rate-limiting: add delays
- Large files (methylation) may timeout: increase timeout or download manually

## Files in This Directory

- `README.md` (this file): Validation instructions
- `validate_tcga_gene_sets.py`: Gene set content validation script
- `step1_refactor_comparison.tsv`: Before/after comparison results (generated by user)

## References

- REFACTOR_NOTES.md: Full audit and design documentation
- DESIGN.md: Architectural specification
- data/reference_gene_sets/README.md: Gene set derivation documentation
