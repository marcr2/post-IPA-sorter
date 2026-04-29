# Parameter Optimization Report

## Best Parameters

```python
bc_step2_min_score = 2.5
bc_q_gate = 0.005
bc_k_gate = 3
bc_w_q = 1
bc_w_k = 1
bc_w_sigcount = 0.5
bc_w_evidence = 1
bc_w_subtype = 0.3
```

## Performance Metrics

- **Positive pass rate:** 21.1%
- **F1 Score:** 0.333
- **Sensitivity:** 21.1%
- **Specificity:** 91.7%
- **Score separation:** 0.22

## Top 10 Parameter Combinations

| Rank | bc_step2_min | bc_q_gate | bc_k_gate | F1 | Pos Pass Rate | Sensitivity | Specificity |
|------|--------------|-----------|-----------|----|--------------:|------------:|------------:|
| 1 | 2.5 | 5e-03 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 2 | 2.5 | 1e-02 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 3 | 3.0 | 5e-03 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 4 | 3.0 | 1e-02 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 5 | 3.5 | 5e-03 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 6 | 3.5 | 1e-02 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 7 | 4.0 | 5e-03 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 8 | 4.0 | 1e-02 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 9 | 2.5 | 5e-03 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |
| 10 | 2.5 | 1e-02 | 3 | 0.333 | 21.1% | 21.1% | 91.7% |

## All Results

Total parameter combinations tested: 64

See `optimization_results.csv` for complete data.
