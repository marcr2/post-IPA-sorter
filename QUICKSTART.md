# Quick Start Guide: Testing the Step 1 Refactor

This guide walks you through testing the TCGA-BRCA gene-set refactor step-by-step.

---

## Option 1: Quick Test (Gene Sets Only)

Build and validate the TCGA-BRCA gene sets without running the full pipeline.

### 1a. Build Gene Sets (Auto-Interactive)

```bash
python test_refactor.py
```

This will:
- Download TCGA-BRCA data (~60MB)
- Compute gene sets (~5-15 minutes)
- Save to `data/reference_gene_sets/*.gmt`

### 1b. Or Build Gene Sets (Manual Python)

```python
# Start Python interpreter
python

# Run this code:
import sys
sys.path.insert(0, 'src')

from data_acquisition import build_tcga_brca_gene_sets

gene_sets = build_tcga_brca_gene_sets(
    cache_dir="data/tcga_brca",
    output_dir="data/reference_gene_sets",
    include_methylation=False,  # Skip methylation (optional, ~2GB)
    rebuild=True,  # Force fresh download
)

# Check what was created
for name, genes in sorted(gene_sets.items()):
    print(f"{name}: {len(genes)} genes")
```

**Expected output**: 12-15 gene sets with sizes:
- TCGA_BRCA_DE_UP/DOWN: 500-3000 genes each
- TCGA_BRCA_LUMINAL_A/B/BASAL/HER2_UP/DOWN: 200-2000 genes each
- TCGA_BRCA_RECURRENT_MUTATIONS: 50-200 genes

### 2. Validate Gene Sets

```bash
cd validation
python validate_tcga_gene_sets.py
```

**Expected output**:
```
✓ PASS  de_up_contains_expected
✓ PASS  mutations_contain_expected
✓ PASS  gene_set_sizes_reasonable
✓ PASS  subtype_sets_exist

Overall: ✓ ALL CHECKS PASSED
```

**What to look for**:
- TCGA_BRCA_DE_UP should contain: ERBB2, MKI67, TOP2A, FOXM1
- TCGA_BRCA_RECURRENT_MUTATIONS should contain: PIK3CA, TP53, CDH1, GATA3, MAP3K1

---

## Option 2: Full Pipeline Test (With Your Data)

Test the refactored pipeline on real IPA pathway data.

### Prerequisites

You need these input files (from your IPA analysis):
- `input/dmp_data_IPA/dmp_ny_paired_strict.csv` (or similar)
- `input/post-filter-inputs/probe_gene_map.tsv`
- `input/post-filter-inputs/pathway_df_with_sources.tsv`

### 1. Build Gene Sets (if not done)

```bash
python test_refactor.py
```

### 2. Run Pipeline on One Cohort

```python
import sys
sys.path.insert(0, 'src')

import pandas as pd
from pathway_discovery import run_pipeline, PipelineConfig
from build_pathway_df import build_pathway_table, load_gene_reference

# Load your IPA data
pathway_df = build_pathway_table("input/dmp_data_IPA/dmp_ny_paired_strict.csv")

# Load probe-gene mapping
probe_gene_map = pd.read_csv("input/post-filter-inputs/probe_gene_map.tsv", sep="\t")

# Load gene reference
gene_ref = load_gene_reference("input/post-filter-inputs/pathway_df_with_sources.tsv")
pathway_df["Genes"] = pathway_df["Pathway"].map(lambda pw: gene_ref.get(pw, ""))

# Create config
config = PipelineConfig.from_env()

# Run pipeline (uses TCGA-BRCA gene sets automatically)
results = run_pipeline(
    pathway_df,
    probe_gene_map,
    config,
    source_label="paired_TEST"
)

# Check new columns
print("\nNew Step 1 columns:")
print(results[["Pathway", "bc_relevance_best_qval", "subtype_coverage", "evidence_types"]].head(10))

# Check how many passed gate
passed_gate = results[results["bc_relevance_best_qval"] <= 0.05]
print(f"\nPathways passing Step 4 gate (q <= 0.05): {len(passed_gate)} / {len(results)}")

# Save results
results.to_csv("results/pathway_discovery_ranking_paired_TEST.csv", index=False)
print("\nResults saved to: results/pathway_discovery_ranking_paired_TEST.csv")
```

### 3. Verify Positive Controls

Check that known BC pathways passed the gate:

```python
# Look for positive controls
positive_controls = [
    "PI3K",  # Should match: RECURRENT_MUTATIONS, DE_UP
    "Estrogen",  # Should match: LUMINAL_A_UP, DE_UP
    "p53",  # Should match: RECURRENT_MUTATIONS, BASAL_UP
    "BRCA",  # Should match: DE_UP
]

print("\nPositive controls:")
for control in positive_controls:
    matches = results[results["Pathway"].str.contains(control, case=False, na=False)]
    if not matches.empty:
        for _, row in matches.iterrows():
            qval = row["bc_relevance_best_qval"]
            subtype = row.get("subtype_coverage", "N/A")
            evidence = row.get("evidence_types", "N/A")
            passed = "✓ PASS" if qval <= 0.05 else "✗ FAIL"
            print(f"  {passed}  {row['Pathway'][:50]:<50}  q={qval:.2e}  subtypes={subtype}  evidence={evidence}")
```

**Expected**: All positive controls should have q < 0.05 and show relevant subtypes/evidence.

---

## Option 3: Compare Before vs. After (Advanced)

Compare the old multi-disease sources with new TCGA-BRCA sources.

### Step 1: Run with OLD sources (temporarily)

Edit `src/pathway_discovery.py` line 155-170 to restore old sources:

```python
BC_GATING_SOURCES: dict[str, list[str] | None] = {
    "DisGeNET": None,
    "GWAS_Catalog_2025": None,
    "Jensen_DISEASES_Experimental_2025": None,
    "OMIM_Expanded": None,
}
```

Run pipeline:
```python
results_before = run_pipeline(pathway_df, probe_gene_map, config, source_label="BEFORE")
```

### Step 2: Run with NEW sources

Restore `src/pathway_discovery.py` to use TCGA_BRCA_DERIVED:

```python
BC_GATING_SOURCES: dict[str, list[str] | None] = {
    "TCGA_BRCA_DERIVED": None,
}
```

Run pipeline:
```python
results_after = run_pipeline(pathway_df, probe_gene_map, config, source_label="AFTER")
```

### Step 3: Compare

```python
comparison = pd.DataFrame({
    "Pathway": results_before["Pathway"],
    "Before_Qvalue": results_before["Best_Overlap_Qvalue"],
    "After_Qvalue": results_after["bc_relevance_best_qval"],
    "Before_Passed": results_before["Best_Overlap_Qvalue"] <= 0.05,
    "After_Passed": results_after["bc_relevance_best_qval"] <= 0.05,
    "After_Subtypes": results_after["subtype_coverage"],
    "After_Evidence": results_after["evidence_types"],
})

comparison.to_csv("validation/step1_refactor_comparison.tsv", sep="\t", index=False)

# Summary stats
print(f"Before: {comparison['Before_Passed'].sum()} pathways passed gate")
print(f"After:  {comparison['After_Passed'].sum()} pathways passed gate")
print(f"\nQ-values are tighter: {(comparison['After_Qvalue'] < comparison['Before_Qvalue']).sum()} pathways")
```

---

## Troubleshooting

### Problem: `ModuleNotFoundError: No module named 'data_acquisition'`

**Solution**: Add src to Python path
```python
import sys
sys.path.insert(0, 'src')
from data_acquisition import build_tcga_brca_gene_sets
```

### Problem: `No TCGA-BRCA gene sets found`

**Solution**: Build them first
```bash
python test_refactor.py
```

### Problem: Download fails or times out

**Solutions**:
- Check internet connection
- UCSC Xena may be down temporarily - try again in 10-15 minutes
- For large files: The script will resume from cache on retry
- Skip methylation: Set `include_methylation=False` (it's optional anyway)

### Problem: All q-values are NaN

**Cause**: Gene symbol mismatch between TCGA-BRCA genes and your probe_gene_map

**Diagnosis**:
```python
from pathlib import Path
import pandas as pd

# Check gene overlap
gene_sets = {}
for gmt_file in Path("data/reference_gene_sets").glob("*.gmt"):
    with open(gmt_file) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 3:
                gene_sets[parts[0]] = parts[2:]

probe_gene_map = pd.read_csv("input/post-filter-inputs/probe_gene_map.tsv", sep="\t")
background = set(probe_gene_map["Gene"].dropna().unique())

print("Gene set overlaps with background:")
for name, genes in gene_sets.items():
    overlap = set(genes) & background
    pct = 100 * len(overlap) / len(genes) if genes else 0
    print(f"  {name}: {len(overlap)}/{len(genes)} ({pct:.1f}%)")
```

**Expected**: At least 70-80% overlap for most sets. If less, check gene symbol format (HGNC vs. Entrez vs. Ensembl).

### Problem: Positive controls don't pass gate

**Diagnosis**: Check what they matched
```python
# Look at a specific pathway
pathway_name = "PI3K-Akt Signaling"  # Adjust to match your data
row = results[results["Pathway"].str.contains("PI3K", case=False)].iloc[0]

print(f"Pathway: {row['Pathway']}")
print(f"Q-value: {row['bc_relevance_best_qval']}")
print(f"Matches: {row.get('bc_relevance_hits', 'N/A')}")
print(f"Subtypes: {row.get('subtype_coverage', 'N/A')}")
print(f"Evidence: {row.get('evidence_types', 'N/A')}")
print(f"Genes: {row['Genes'][:100]}...")  # First 100 chars
```

---

## What to Expect

### Gene Set Build (Step 1)

**Console output**:
```
[1/4] Downloading expression data...
  Expression matrix: 60483 genes × 1218 samples
  Sample type distribution:
    Primary Tumor: 1102
    Solid Tissue Normal: 113

[2/4] Computing pan-cancer differential expression...
  TCGA_BRCA_DE_UP: 2847 genes
  TCGA_BRCA_DE_DOWN: 1823 genes

[3/4] Computing subtype-specific differential expression...
  Analyzing LumA subtype...
    TCGA_BRCA_LUMINAL_A_UP: 1456 genes
    TCGA_BRCA_LUMINAL_A_DOWN: 982 genes
  ...

[4/4] Computing recurrently mutated genes...
  Top 10:
    PIK3CA: 379 / 1084 samples (35.0%)
    TP53: 362 / 1084 samples (33.4%)
    ...

Gene sets saved to data/reference_gene_sets/
```

### Validation (Step 2)

**Console output**:
```
[Check 1] TCGA_BRCA_DE_UP should contain known BC overexpressed genes
  Found: 11 / 13 (ERBB2, MKI67, TOP2A, FOXM1, ...)

[Check 2] TCGA_BRCA_RECURRENT_MUTATIONS should contain known BC drivers
  Found: 10 / 12 (PIK3CA, TP53, CDH1, GATA3, MAP3K1, ...)

✓ PASS  de_up_contains_expected
✓ PASS  mutations_contain_expected
✓ PASS  gene_set_sizes_reasonable
✓ PASS  subtype_sets_exist

Overall: ✓ ALL CHECKS PASSED
```

### Pipeline Run (Step 3)

**Example pathway result**:
```
Pathway: PI3K-Akt Signaling
bc_relevance_best_qval: 3.2e-08
bc_relevance_hits: TCGA_BRCA_DE_UP;TCGA_BRCA_RECURRENT_MUTATIONS
subtype_coverage: pan
evidence_types: expression,mutation
```

**Interpretation**:
- Highly significant BC relevance (q = 3.2e-08)
- Matches 2 TCGA-BRCA gene sets
- Relevant to pan-cancer context
- Supported by expression and mutation evidence

---

## Files You'll Get

After running the build:

```
data/
  tcga_brca/                           # Cached raw data (~60MB)
    TCGA-BRCA.htseq_counts.tsv.gz
    TCGA-BRCA.GDC_phenotype.tsv.gz
    TCGA-BRCA.mutations.json

  reference_gene_sets/                 # Derived gene sets
    manifest.json                      # Version tracking
    TCGA_BRCA_DE_UP.gmt
    TCGA_BRCA_DE_DOWN.gmt
    TCGA_BRCA_LUMINAL_A_UP.gmt
    TCGA_BRCA_LUMINAL_A_DOWN.gmt
    TCGA_BRCA_LUMINAL_B_UP.gmt
    TCGA_BRCA_LUMINAL_B_DOWN.gmt
    TCGA_BRCA_BASAL_UP.gmt
    TCGA_BRCA_BASAL_DOWN.gmt
    TCGA_BRCA_HER2_UP.gmt
    TCGA_BRCA_HER2_DOWN.gmt
    TCGA_BRCA_RECURRENT_MUTATIONS.gmt
```

After running the pipeline:

```
results/
  pathway_discovery_ranking_paired_TEST.csv  # Full results with new columns
```

---

## Summary

**Fastest path to test**:

1. `python test_refactor.py` → Build gene sets
2. `python validation/validate_tcga_gene_sets.py` → Validate
3. Check that validation passes ✓

**If you have IPA data**:

4. Run full pipeline (see Option 2)
5. Check positive controls passed gate
6. Verify new columns are populated

**Questions?** Check:
- `validation/README.md` for troubleshooting
- `REFACTOR_SUMMARY.md` for overview
- `DESIGN.md` for technical details
