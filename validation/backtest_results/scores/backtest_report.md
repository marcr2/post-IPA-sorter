# Pathway Scoring Backtesting Report

## Overview

- **Total pathways tested:** 13
- **Positive controls:** 12
- **Negative controls:** 1

## Key Metrics

### Pass Rates

- **Positive pass rate:** 16.67% (2 / 12)
- **Negative pass rate:** 0.00% (0 / 1)

### Classification Performance

- **Sensitivity (Recall):** 16.67%
- **Specificity:** 100.00%
- **Precision:** 100.00%
- **F1 Score:** 0.286
- **Accuracy:** 23.08%
- **ROC AUC:** 0.167

### Score Distributions

**Positive Controls:**
- Mean: 4.05
- Median: 0.36
- Range: [0.00, 28.96]
- Q25/Q75: [0.00, 2.84]

**Negative Controls:**
- Mean: 5.55
- Median: 5.55
- Range: [5.55, 5.55]
- Q25/Q75: [5.55, 5.55]

**Score Separation:** -1.51

### Confusion Matrix

```
                Predicted Negative  Predicted Positive
Actual Negative         1                 0
Actual Positive        10                 2
```

## Diagnostic Insights

⚠️ **Issues detected:**

- **Low positive pass rate** (<80%): Gates may be too strict or weights misaligned
- **Low F1 score** (<0.75): Poor balance between precision and recall
- **Low score separation** (<3.0): Weak distinction between positive and negative scores

### Failed Positive Controls

**10 positive controls failed the BC relevance gate:**

- **MSIGDB_MSigDB_Hallmark_2020_Estrogen Response Early**
  - Score: 0.00
  - Best q-value: 1.00e+00
  - Best k: 0
  - Evidence types: nan

- **MSIGDB_MSigDB_Hallmark_2020_Notch Signaling**
  - Score: 0.00
  - Best q-value: 1.00e+00
  - Best k: 0
  - Evidence types: nan

- **MSIGDB_MSigDB_Hallmark_2020_Angiogenesis**
  - Score: 0.00
  - Best q-value: 1.00e+00
  - Best k: 0
  - Evidence types: nan

- **MSIGDB_MSigDB_Hallmark_2020_p53 Pathway**
  - Score: 0.00
  - Best q-value: 1.00e+00
  - Best k: 0
  - Evidence types: nan

- **MSIGDB_MSigDB_Hallmark_2020_Myc Targets V2**
  - Score: 0.33
  - Best q-value: 1.00e+00
  - Best k: 1
  - Evidence types: nan

...and 5 more (see backtest_failures.csv)

## Recommendations

### Increase Positive Pass Rate

Current gates may be too strict. Consider:
- Relaxing `bc_q_gate` (currently 1e-3) to 5e-3 or 1e-2
- Lowering `bc_k_gate` (currently 10) to 5 or 7
- Lowering `bc_step2_min_score` threshold (currently 5.0) to 3.0 or 4.0

### Improve Score Separation

Weak separation between positive and negative scores. Consider:
- Increasing `bc_w_q` weight (emphasis on q-value)
- Increasing `bc_w_evidence` weight (favor multi-evidence pathways)
- Increasing `bc_w_subtype` weight (favor multi-subtype coverage)

