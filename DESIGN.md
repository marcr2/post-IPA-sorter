# Step 1 Refactor: New Reference Architecture Design

## Overview

Replace the current multi-disease gene-set databases with TCGA-BRCA derived gene sets as the sole gating reference. TCGA-BRCA contains ~1,100 primary breast tumors with matched normals, covering all molecular subtypes.

## Design Principles

1. **No keyword filtering**: Sources must be inherently BC-specific by construction
2. **Subtype coverage**: Cover all PAM50 subtypes (Luminal A/B, HER2-enriched, Basal-like)
3. **Multi-evidence**: Expression, mutation, and methylation evidence types
4. **Direct relevance**: Methylation sets directly match pipeline's DMP input data
5. **Focused universe**: Small, curated set (~15-20 sets) for tight FDR correction

## TCGA-BRCA Gating Sources

### Source A: Pan-Cancer Differential Expression

**Data**: TCGA-BRCA RNA-seq from UCSC Xena GDC hub
- Expression: `TCGA-BRCA.htseq_counts.tsv` (HTSeq counts, hg38)
- Phenotype: `TCGA-BRCA.GDC_phenotype.tsv` (sample_type field)

**Analysis**: Tumor samples vs. Solid Tissue Normal
- Method: `pydeseq2` (preferred) or Wilcoxon rank-sum with BH correction (fallback)
- Thresholds: |log2FC| > 1.0, adjusted p < 0.05
- Expected sample sizes: ~1,100 tumors, ~100-120 normals

**Output**:
- `TCGA_BRCA_DE_UP` (upregulated in tumor, 500-3000 genes)
- `TCGA_BRCA_DE_DOWN` (downregulated in tumor, 500-3000 genes)

**Metadata**:
```json
{
  "tier": "gating",
  "subtype_coverage": "pan",
  "evidence_type": "expression",
  "comparison": "tumor_vs_normal",
  "n_tumor": 1100,
  "n_normal": 112,
  "method": "pydeseq2",
  "thresholds": {"log2fc": 1.0, "padj": 0.05}
}
```

### Source B: PAM50 Subtype-Specific Differential Expression

**Data**: Same TCGA-BRCA expression data, stratified by PAM50 subtype
- PAM50 annotations available in TCGA-BRCA clinical data
- Subtypes: Luminal A (~400-500), Luminal B (~200), HER2-enriched (~80), Basal-like (~180)

**Analysis**: For each subtype with sufficient samples (n ≥ 30):
- Compare: subtype tumor samples vs. matched normals
- Method: Same as pan-cancer DE
- Thresholds: |log2FC| > 1.0, adjusted p < 0.05

**Output** (8 sets, 2 per subtype):
- `TCGA_BRCA_LUMINAL_A_UP`, `TCGA_BRCA_LUMINAL_A_DOWN`
- `TCGA_BRCA_LUMINAL_B_UP`, `TCGA_BRCA_LUMINAL_B_DOWN`
- `TCGA_BRCA_BASAL_UP`, `TCGA_BRCA_BASAL_DOWN`
- `TCGA_BRCA_HER2_UP`, `TCGA_BRCA_HER2_DOWN`

**Metadata** (example for Luminal A):
```json
{
  "tier": "gating",
  "subtype_coverage": "luminal_a",
  "evidence_type": "expression",
  "comparison": "luminal_a_vs_normal",
  "n_tumor": 450,
  "n_normal": 112,
  "method": "pydeseq2",
  "thresholds": {"log2fc": 1.0, "padj": 0.05}
}
```

### Source C: Recurrently Mutated Genes

**Data**: TCGA-BRCA somatic mutations from cBioPortal
- Study: `brca_tcga_pan_can_atlas_2018` (Pan-Cancer Atlas, most curated)
- Endpoint: `POST https://www.cbioportal.org/api/molecular-profiles/brca_tcga_pan_can_atlas_2018_mutations/mutations/fetch`
- Sample list: `brca_tcga_pan_can_atlas_2018_all`

**Analysis**: Count mutation frequency per gene
- Extract genes mutated in ≥2% of samples
- Expected: PIK3CA (~35%), TP53 (~35%), CDH1 (~15%), GATA3 (~13%), MAP3K1 (~10%), etc.
- Total expected: 50-200 genes

**Output**:
- `TCGA_BRCA_RECURRENT_MUTATIONS` (50-200 genes)

**Metadata**:
```json
{
  "tier": "gating",
  "subtype_coverage": "pan",
  "evidence_type": "mutation",
  "min_frequency": 0.02,
  "n_samples": 1084,
  "data_source": "cbioportal_pan_can_atlas_2018"
}
```

### Source D: Differentially Methylated Genes (Optional, High-Value)

**Data**: TCGA-BRCA 450K methylation from UCSC Xena
- Dataset: `TCGA-BRCA.methylation450.tsv` (beta values, 0-1 scale)
- WARNING: Large file (~2GB+)
- Provide `--skip-methylation` flag for users

**Analysis**: Differentially methylated CpGs, tumor vs. normal
- Method: Wilcoxon rank-sum per CpG, BH correction
- Thresholds: |Δβ| > 0.2, adjusted p < 0.05
- Map CpGs to nearest gene using Illumina 450K manifest

**Output**:
- `TCGA_BRCA_HYPERMETHYLATED_GENES` (500-2000 genes)
- `TCGA_BRCA_HYPOMETHYLATED_GENES` (500-2000 genes)

**Metadata**:
```json
{
  "tier": "gating",
  "subtype_coverage": "pan",
  "evidence_type": "methylation",
  "comparison": "tumor_vs_normal",
  "n_cpgs_tested": 485000,
  "delta_beta_threshold": 0.2,
  "padj": 0.05,
  "cpg_to_gene_mapping": "illumina_450k_manifest"
}
```

**Rationale**: This is the **most directly relevant** evidence type since the pipeline analyzes DMP (differentially methylated position) data from IPA.

## Annotation Sources (Not Gating)

These contribute to annotation columns but **never** to the q-value gate in Step 4.

### MCF7 Perturbation Sets (Existing, Keep)

From Enrichr:
- `MCF7_Perturbations_from_GEO_up`
- `MCF7_Perturbations_from_GEO_down`

**Metadata**:
```json
{
  "tier": "annotation",
  "subtype_coverage": "luminal_a",
  "evidence_type": "perturbation",
  "cell_line": "MCF7",
  "note": "Single ER+/PR+/HER2- Luminal A cell line"
}
```

### MSigDB Hallmark (New)

From Enrichr:
- `MSigDB_Hallmark_2020` (50 curated pathway gene sets)

**Rationale**: These are **pathway definitions**, not disease associations. They provide useful biological context without introducing disease bias.

**Metadata**:
```json
{
  "tier": "annotation",
  "subtype_coverage": "pan",
  "evidence_type": "pathway_definition",
  "source": "broad_institute_msigdb",
  "n_sets": 50
}
```

## Sources Removed from Step 1 Entirely

All dropped because they cover all diseases or all cancers:

- ❌ DisGeNET (all diseases, ~30,000+ gene-disease associations)
- ❌ GWAS_Catalog_2025 (all traits)
- ❌ Jensen_DISEASES_Experimental_2025 (all diseases)
- ❌ OMIM_Expanded (all Mendelian conditions)
- ❌ Disease_Perturbations_from_GEO_up/down (all diseases)
- ❌ MSigDB_Oncogenic_Signatures (all cancers, would require keyword filtering)

## Gene-Set Universe and FDR Correction

### Current System (Before Refactor)

- Gating universe: ~30,000+ gene sets (all diseases)
- Annotation universe: ~10,000+ gene sets
- FDR correction applied across entire gating universe
- Result: Extremely conservative q-values, genuine BC signals diluted

### New System (After Refactor)

- Gating universe: ~15-20 gene sets (TCGA-BRCA derived)
- Annotation universe: ~50-100 gene sets (MCF7 + Hallmark)
- FDR correction applied across 15-20 TCGA-BRCA sets only
- Result: Tighter, more meaningful q-values

### Expected Impact

- **More specific BC relevance**: Only testing against BC tumor-derived gene sets
- **Better statistical power**: Smaller multiple testing burden
- **Subtype coverage**: Pathways active in TNBC, HER2+, etc. will now be detected
- **Evidence diversity**: Expression, mutation, and methylation evidence

## Output Schema Changes

### New Columns in Step 1

1. **bc_relevance_best_qval**: Minimum q-value across all TCGA-BRCA gating sources (replaces Best_Overlap_Qvalue)
2. **bc_relevance_hits**: Semicolon-delimited list of matched TCGA-BRCA set names (e.g., "TCGA_BRCA_DE_UP;TCGA_BRCA_BASAL_UP")
3. **annotation_hits**: Semicolon-delimited list of matched annotation-only set names (e.g., "MCF7_Perturbations_from_GEO_up::ESR1_knockdown")
4. **subtype_coverage**: Which subtypes are represented (e.g., "pan,basal,luminal_a")
5. **evidence_types**: Which evidence types contributed (e.g., "expression,mutation")

### Columns Kept for Backward Compatibility

- `Best_Overlap_Qvalue` → mapped to `bc_relevance_best_qval`
- `Best_BC_Reference_Set` → first item from `bc_relevance_hits`
- `Num_Significant_BC_Overlaps` → count of items in `bc_relevance_hits`
- `Num_Annotation_Overlaps` → count of items in `annotation_hits`
- `Best_Annotation_Set` → first item from `annotation_hits`

### Step 4 Gating Update

**Current** (line 717 in pathway_discovery.py):
```python
pathway_df = pathway_df[pathway_df["Best_Overlap_Qvalue"].le(0.05)].copy()
```

**After refactor** (with backward compatibility):
```python
# Use new column name if available, fall back to old
qval_col = "bc_relevance_best_qval" if "bc_relevance_best_qval" in pathway_df.columns else "Best_Overlap_Qvalue"
pathway_df = pathway_df[pathway_df[qval_col].le(0.05)].copy()
```

## Data Acquisition Implementation Design

### Module Structure

```
src/
  data_acquisition/
    __init__.py
    tcga_brca.py          # Main module
    utils.py              # Shared utilities (caching, HTTP, etc.)
```

### Key Functions in tcga_brca.py

1. **download_tcga_brca_expression**(cache_dir) → (expression_df, metadata_df)
2. **compute_de_genes**(expression_df, metadata_df, comparison, subtype, logfc_threshold, padj_threshold) → dict[str, list[str]]
3. **download_tcga_brca_mutations**(cache_dir) → mutations_df
4. **compute_recurrently_mutated_genes**(mutations_df, min_frequency) → list[str]
5. **download_tcga_brca_methylation**(cache_dir) → beta_df (optional)
6. **compute_differentially_methylated_genes**(beta_df, metadata_df, delta_beta_threshold, padj_threshold) → dict[str, list[str]]
7. **build_tcga_brca_gene_sets**(cache_dir, output_dir, include_methylation, rebuild) → dict[str, list[str]]

### Caching Strategy

**Raw data cache** (`data/tcga_brca/`):
- `TCGA-BRCA.htseq_counts.tsv` (expression, ~50MB)
- `TCGA-BRCA.GDC_phenotype.tsv` (metadata, ~1MB)
- `TCGA-BRCA.mutations.json` (from cBioPortal, ~10MB)
- `TCGA-BRCA.methylation450.tsv` (optional, ~2GB+)
- Each file timestamped on download

**Derived gene-set cache** (`data/reference_gene_sets/`):
- `.gmt` files for each gene set
- `manifest.json` with version tracking
- `README.md` documenting derivation

**Cache behavior**:
- Default: Use cached `.gmt` files if they exist
- `--rebuild-tcga-sets` flag: Force re-download and recomputation
- Version manifest tracks TCGA data version and derivation parameters

### Version Tracking (manifest.json)

```json
{
  "version": "1.0.0",
  "tcga_brca_data_version": "GDC_hg38_2023_09_08",
  "created_at": "2026-03-31T18:30:00Z",
  "gene_sets": {
    "TCGA_BRCA_DE_UP": {
      "n_genes": 2847,
      "method": "pydeseq2",
      "thresholds": {"log2fc": 1.0, "padj": 0.05},
      "n_tumor": 1102,
      "n_normal": 112
    },
    "TCGA_BRCA_RECURRENT_MUTATIONS": {
      "n_genes": 143,
      "min_frequency": 0.02,
      "data_source": "cbioportal_pan_can_atlas_2018"
    }
  }
}
```

## Dependencies Update

Add to `requirements.txt`:

```
xenaPython>=0.4.0
pydeseq2>=0.4.0
requests>=2.28.0
```

**Fallbacks**:
- If `xenaPython` fails: Direct HTTPS download of TSV files from Xena
- If `pydeseq2` fails: Use `scipy.stats.mannwhitneyu` + `statsmodels.stats.multitest.multipletests` (already in requirements)

## File Structure After Refactor

```
post-IPA-sorter/
├── src/
│   ├── pathway_discovery.py         # Modified: new sources, new columns
│   ├── data_acquisition/
│   │   ├── __init__.py               # New
│   │   ├── tcga_brca.py              # New: TCGA-BRCA data + gene-set builder
│   │   └── utils.py                  # New: shared utilities
│   └── config/
│       └── gene_set_sources.py       # New: source config with metadata
├── data/
│   ├── tcga_brca/                    # New: cached raw TCGA downloads
│   │   ├── TCGA-BRCA.htseq_counts.tsv
│   │   ├── TCGA-BRCA.GDC_phenotype.tsv
│   │   ├── TCGA-BRCA.mutations.json
│   │   └── TCGA-BRCA.methylation450.tsv  # optional
│   └── reference_gene_sets/          # New: derived gene sets
│       ├── manifest.json             # Version + timestamp tracking
│       ├── README.md                 # Documentation
│       ├── TCGA_BRCA_DE.gmt
│       ├── TCGA_BRCA_PAM50_subtypes.gmt
│       ├── TCGA_BRCA_mutations.gmt
│       └── TCGA_BRCA_methylation.gmt  # optional
├── validation/
│   └── step1_refactor_comparison.tsv # New: before/after comparison
├── REFACTOR_NOTES.md
├── DESIGN.md                         # This file
└── requirements.txt                  # Modified: add new dependencies
```

## CLI Arguments (New)

Add to pathway_discovery.py main function:

- `--rebuild-tcga-sets`: Force re-download and recomputation of TCGA-BRCA gene sets
- `--skip-methylation`: Skip methylation analysis (faster, smaller download)
- `--legacy-step1`: Use old multi-disease databases (for comparison testing)

## Testing Strategy

### Unit Tests

1. **TCGA data download**: Mock HTTP responses, verify parsing
2. **DE computation**: Test with synthetic count matrix, verify output format
3. **Mutation frequency**: Test with synthetic mutation calls
4. **GMT writer**: Verify format compliance

### Integration Tests

1. **Full gene-set build**: Run `build_tcga_brca_gene_sets()`, verify all expected sets created
2. **Step 1 pipeline**: Run with synthetic pathway data, verify new columns
3. **Step 4 gating**: Verify q-value filtering works with new columns

### Validation Tests (Phase 5)

1. **Positive controls**: Known BC pathways should pass gate
2. **Negative controls**: Non-BC pathways should fail gate
3. **Before/after comparison**: Run on real cohort, compare results
4. **Subtype representation**: Verify TNBC, HER2+, etc. pathways now detected

## Migration Path

1. **Phase 3**: Build TCGA-BRCA module in isolation (no pipeline changes)
2. **Phase 4**: Update pipeline to use new sources (keep old columns for compatibility)
3. **Phase 5**: Validation and comparison
4. **Future**: Remove old columns after validation period

## Expected Outcomes

### Quantitative

- Gating universe: 30,000+ sets → 15-20 sets (99.9% reduction)
- FDR correction: Across 30,000 tests → Across 15-20 tests
- Expected q-values: Tighter by 2-3 orders of magnitude for genuine BC signals

### Qualitative

- **More BC-specific results**: Only tumor-derived gene sets used for gating
- **Subtype coverage**: TNBC, HER2+, Basal-like pathways now detectable
- **Evidence diversity**: Expression + mutation + methylation (vs. mostly text-mined disease associations)
- **Biological interpretability**: Clear provenance (e.g., "this pathway is upregulated in Basal-like tumors")

### Example Output Row (After Refactor)

```
Pathway: "PI3K-AKT Signaling"
bc_relevance_best_qval: 3.2e-08
bc_relevance_hits: "TCGA_BRCA_DE_UP;TCGA_BRCA_LUMINAL_A_UP;TCGA_BRCA_RECURRENT_MUTATIONS"
annotation_hits: "MSigDB_Hallmark_2020::HALLMARK_PI3K_AKT_MTOR_SIGNALING"
subtype_coverage: "pan,luminal_a"
evidence_types: "expression,mutation"
```

This shows the pathway has:
- Highly significant overlap with TCGA-BRCA gene sets (q = 3.2e-08)
- Matches in pan-cancer DE, Luminal A DE, and recurrent mutations
- Matches the Hallmark PI3K/AKT pathway definition
- Relevant to pan-cancer and Luminal A subtypes
- Supported by expression and mutation evidence
