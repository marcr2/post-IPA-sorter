# TCGA-BRCA Derived Gene Sets

This directory contains gene sets derived from TCGA-BRCA primary tumor data for use in the pathway discovery pipeline's Step 1 breast cancer relevance filtering.

## Gene Sets

### Pan-Cancer Differential Expression

**TCGA_BRCA_DE_UP** (upregulated in tumor)
- Comparison: Primary tumor samples vs. Solid Tissue Normal
- Method: Wilcoxon rank-sum test with Benjamini-Hochberg FDR correction
- Thresholds: |log2FC| > 1.0, adjusted p < 0.05
- Expected size: 500-3000 genes

**TCGA_BRCA_DE_DOWN** (downregulated in tumor)
- Same as above, but downregulated genes

### Subtype-Specific Differential Expression

For each PAM50 molecular subtype with sufficient samples (n ≥ 30):

**TCGA_BRCA_LUMINAL_A_UP / _DOWN**
- Comparison: Luminal A tumor samples vs. Solid Tissue Normal
- Method: Same as pan-cancer DE
- Expected size: 500-3000 genes per direction

**TCGA_BRCA_LUMINAL_B_UP / _DOWN**
- Comparison: Luminal B tumor samples vs. Solid Tissue Normal

**TCGA_BRCA_BASAL_UP / _DOWN**
- Comparison: Basal-like tumor samples vs. Solid Tissue Normal

**TCGA_BRCA_HER2_UP / _DOWN**
- Comparison: HER2-enriched tumor samples vs. Solid Tissue Normal

### Recurrently Mutated Genes

**TCGA_BRCA_RECURRENT_MUTATIONS**
- Genes mutated in ≥2% of TCGA-BRCA samples
- Data source: cBioPortal Pan-Cancer Atlas 2018 (brca_tcga_pan_can_atlas_2018)
- Expected genes: PIK3CA, TP53, CDH1, GATA3, MAP3K1, etc.
- Expected size: 50-200 genes

### Differentially Methylated Genes (Optional)

**TCGA_BRCA_HYPERMETHYLATED_GENES**
- CpGs with Δβ > 0.2 (tumor - normal), adjusted p < 0.05
- Mapped to nearest gene using Illumina 450K manifest
- Expected size: 500-2000 genes

**TCGA_BRCA_HYPOMETHYLATED_GENES**
- CpGs with Δβ < -0.2 (tumor - normal), adjusted p < 0.05
- Expected size: 500-2000 genes

## Data Sources

### UCSC Xena GDC Hub

- Hub: https://gdc.xenahubs.net
- Expression dataset: TCGA-BRCA.htseq_counts.tsv (GDC harmonized, hg38)
- Phenotype dataset: TCGA-BRCA.GDC_phenotype.tsv
- Methylation dataset: TCGA-BRCA.methylation450.tsv (optional)

### cBioPortal REST API

- Study: brca_tcga_pan_can_atlas_2018 (Pan-Cancer Atlas)
- Endpoint: https://www.cbioportal.org/api
- Public API, no authentication required

## File Format

Gene sets are stored in GMT (Gene Matrix Transposed) format:

```
<set_name><TAB><description><TAB><gene1><TAB><gene2>...<TAB><geneN>
```

Example:
```
TCGA_BRCA_DE_UP	Upregulated in TCGA-BRCA tumors	TP53	PIK3CA	ERBB2	...
```

## Manifest

The `manifest.json` file tracks:
- Gene-set derivation version
- TCGA-BRCA data version
- Creation timestamp
- Per-set metadata (n_genes, method, thresholds)

Example manifest structure:

```json
{
  "version": "1.0.0",
  "created_at": "2026-03-31T18:30:00Z",
  "tcga_brca_data_source": "UCSC_Xena_GDC_hub",
  "gene_sets": {
    "TCGA_BRCA_DE_UP": {
      "n_genes": 2847,
      "method": "wilcoxon_rank_sum",
      "thresholds": {"log2fc": 1.0, "padj": 0.05}
    }
  }
}
```

## Rebuilding Gene Sets

To rebuild from scratch:

```python
from src.data_acquisition import build_tcga_brca_gene_sets

# Standard build (no methylation)
gene_sets = build_tcga_brca_gene_sets(
    cache_dir="data/tcga_brca",
    output_dir="data/reference_gene_sets",
    include_methylation=False,
    rebuild=True,
)

# With methylation (WARNING: ~2GB+ download)
gene_sets = build_tcga_brca_gene_sets(
    include_methylation=True,
    rebuild=True,
)
```

Or via command line (if CLI added):

```bash
python -m src.data_acquisition.tcga_brca --rebuild --skip-methylation
```

## Design Rationale

These gene sets replace the previous multi-disease databases (DisGeNET, GWAS Catalog, etc.) for Step 1 breast cancer relevance filtering.

**Key advantages**:

1. **Inherently BC-specific**: Derived from BC tumor data only, no keyword filtering required
2. **Subtype coverage**: Covers all PAM50 subtypes (Luminal A/B, HER2, Basal-like)
3. **Multi-evidence**: Expression, mutation, and methylation evidence types
4. **Direct relevance**: Methylation sets match pipeline's DMP input data
5. **Focused universe**: ~15-20 sets (vs. ~30,000+ multi-disease sets) for tighter FDR correction

## References

- TCGA-BRCA: The Cancer Genome Atlas Breast Invasive Carcinoma
- Pan-Cancer Atlas: Comprehensive molecular portraits of human breast tumours (Nature 2012, Cell 2018)
- UCSC Xena: https://xenabrowser.net
- cBioPortal: https://www.cbioportal.org
