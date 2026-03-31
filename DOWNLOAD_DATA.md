# Manual Data Download (Alternative)

If automated downloads fail, you can download TCGA-BRCA data manually.

## Option 1: UCSC Xena Browser (Recommended)

Visit: https://xenabrowser.net/datapages/

1. **Navigate to TCGA BRCA**:
   - Click "TCGA" under "Select a cohort"
   - Choose "TCGA Breast Cancer (BRCA)"

2. **Download Expression Data**:
   - Dataset: "gene expression RNAseq - IlluminaHiSeq" or "HTSeq - Counts"
   - Click "Download" button
   - Save as: `data/tcga_brca/TCGA-BRCA.expression.tsv.gz`

3. **Download Phenotype Data**:
   - Dataset: "phenotype - Curated clinical"
   - Click "Download" button
   - Save as: `data/tcga_brca/TCGA-BRCA.phenotype.tsv`

## Option 2: GDC Data Portal

Visit: https://portal.gdc.cancer.gov/

1. **Search for TCGA-BRCA**:
   - Select "TCGA-BRCA" project
   - Choose "Transcriptome Profiling" → "Gene Expression Quantification"

2. **Download HTSeq Counts**:
   - Filter: Workflow Type = "HTSeq - Counts"
   - Download manifest or files directly
   - Save to: `data/tcga_brca/`

## Option 3: cBioPortal

For mutations only:

Visit: https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018

1. Click "Download" tab
2. Download "Mutations" data
3. Save as: `data/tcga_brca/TCGA-BRCA.mutations.json`

## After Manual Download

Place files in the correct location:

```
data/
  tcga_brca/
    TCGA-BRCA.expression.tsv.gz    # Expression data
    TCGA-BRCA.phenotype.tsv         # Clinical/phenotype data
    TCGA-BRCA.mutations.json        # Mutations (optional)
```

Then run:

```python
from src.data_acquisition import build_tcga_brca_gene_sets

# This will use your manually downloaded files
gene_sets = build_tcga_brca_gene_sets(
    cache_dir="data/tcga_brca",
    output_dir="data/reference_gene_sets",
    rebuild=False,  # Don't re-download, use cached files
)
```

## Expected File Formats

### Expression File (TCGA-BRCA.expression.tsv.gz)

Tab-separated, gzipped:
```
sample      gene1   gene2   gene3   ...
TCGA-A1-01  12.5    8.3     0.0     ...
TCGA-A1-02  15.2    9.1     1.2     ...
...
```

### Phenotype File (TCGA-BRCA.phenotype.tsv)

Tab-separated:
```
sample_id    sample_type    PAM50subtype    ...
TCGA-A1-01   Primary Tumor  LumA            ...
TCGA-A1-02   Solid Tissue Normal  NA       ...
...
```

Key columns needed:
- `sample_id` or `sample`
- `sample_type` (Primary Tumor vs Solid Tissue Normal)
- `PAM50subtype` or `paper_BRCA_Subtype_PAM50` (for subtype analysis)

## Troubleshooting

### File format doesn't match

If you download from a different source, column names may differ. You can:

1. Rename columns to match expected format
2. Modify `src/data_acquisition/tcga_brca.py` to handle different column names

### Files are too large

- Expression: ~50MB compressed, ~300MB uncompressed
- Phenotype: ~1MB
- Mutations: ~10MB

If files are much larger, you may have downloaded raw FASTQ or BAM files instead of processed counts. Download processed data instead.

### Still having issues?

See `validation/README.md` troubleshooting section or open an issue on GitHub.
