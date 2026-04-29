# `bc_relevance_score` Remediation — Before/After Report

This is the closing report for the *bc relevance threshold remediation*
plan. It documents what was wrong, what each phase changed, and what
the metrics look like at every step.

## TL;DR

| Stage                            | AUC   | Score separation | Step-2 F1 | RANDOM_A score | Top negative                       |
|----------------------------------|------:|-----------------:|----------:|---------------:|------------------------------------|
| 0 — Baseline (broken)            | 0.708 |            3.604 |     0.625 |         15.034 | RANDOM_NEGATIVE_GENESET_A          |
| 2 — `s_q` capped at 4.0 only     | 0.724 |            3.541 |     0.625 |         11.500 | RANDOM_NEGATIVE_GENESET_A          |
| 2 — Cap + gating sets ≤1000 (final) | 0.724 |            3.903 |     0.706 |          0.623 | KEGG_GLIOMA_MAP05214 (cancer-related) |
| 3 — Final tuned defaults applied | 0.724 |            4.143 |     0.706 |          0.623 | KEGG_GLIOMA_MAP05214               |

All numbers are computed on the curated **20-pathway control panel**
(8 positive / 12 negative). The Phase-0 numbers are reproduced by
disabling the new caps; they match the original
`investigation_summary.json` and `investigation_scores_current.csv`
artefacts the plan was written against.

---

## What was broken

```mermaid
flowchart TD
    P0[broken state]
    P0 --> A[optimizer ran on N=2<br/>MSigDB downloader silently failed]
    P0 --> B[score formula uncapped<br/>RANDOM_NEGATIVE_GENESET_A: 15.034 > every positive]
    P0 --> C[gating sets too large<br/>TCGA_BRCA_DE_DOWN: 1071 genes / 5% of background]
```

The original investigation flagged three layered defects:

1. `gseapy.get_library` raised `TypeError: a bytes-like object is required, not 'str'`
   on gseapy 1.1.13 + Python 3.14, and the optimizer caught the exception
   and proceeded with **N=2** (one positive, one negative) — yielding a
   composite score that was structurally meaningless.
2. The score formula's `s_q = -log10(best_q)` term was uncapped, so a
   single 1071-gene gating set (`TCGA_BRCA_DE_DOWN`) could push hemoglobin /
   random gene lists to `s_q ≈ 7.5` and a final score of **15.034**, beating
   every positive control.
3. The TCGA-BRCA differential-expression `*_DOWN` sets average ~1300 genes
   each. At those sizes, almost any 10–20-gene query passes their
   hypergeometric overlap test by chance.

## Phase 1 — Optimizer infrastructure

No metric change here — Phase 1 unblocks reproducible re-runs so Phases 2-3
have something to measure against.

* `validation/pathway_sources/ground_truth.py` is now the canonical
  home of the 20-pathway control panel. `investigate_thresholds.py`
  imports from it instead of carrying its own copy.
* `validation/pathway_sources/msigdb_downloader.py` no longer calls
  `gseapy.get_library`; it fetches the GMT-style library text directly
  from `https://maayanlab.cloud/Enrichr/geneSetLibrary`. A quick smoke
  test shows it now retrieves 50 pathways from `MSigDB_Hallmark_2020`.
* `validation/optimize_thresholds.py` now refuses to run on fewer than
  5 positives + 5 negatives (`RuntimeError`), and the composite-score
  tiebreaker uses `score_separation` directly (uncapped) instead of
  `min(separation/5.0, 1.0)`.

## Phase 2 — Score formula & gating-set curation

Two changes, both gated by new `PipelineConfig` fields:

| Field                  | Default | What it does                                                                 |
|------------------------|--------:|------------------------------------------------------------------------------|
| `bc_s_q_cap`           |   4.0   | `s_q = min(-log10(best_q), bc_s_q_cap)` — mirrors the `s_k` cap at 3.0       |
| `bc_max_gene_set_size` |  1000   | Drops every gating gene set larger than this from `_load_gene_set_sources`   |
| `bc_de_set_top_n`      |     0   | Truncate `*_DE_*`/`_UP`/`_DOWN` sets to top-N (disabled by default — see audit) |

### Why `max_size=1000` and not `top_n=200`

The audit (`validation/audit_post_phase2.py`) compared seven configurations
on the same 20-pathway panel. Per-pathway scores live in
`validation/optimization_results/audit_post_phase2.csv`; the summary:

| Configuration        | AUC   | Separation | RANDOM_A | Top negative                      |
|----------------------|------:|-----------:|---------:|-----------------------------------|
| baseline             | 0.708 |      3.604 |   15.034 | RANDOM_NEGATIVE_GENESET_A         |
| `s_q_cap=4`          | 0.724 |      3.541 |   11.500 | RANDOM_NEGATIVE_GENESET_A         |
| cap + max_size=1200  | 0.651 |      3.805 |    9.100 | RANDOM_NEGATIVE_GENESET_A         |
| **cap + max_size=1000** | **0.724** |  **3.903** | **0.623** | **KEGG_GLIOMA_MAP05214**       |
| cap + max_size=800   | 0.682 |      3.132 |    0.629 | KEGG_GLIOMA_MAP05214              |
| cap + max_size=600   | 0.740 |      4.089 |    0.666 | KEGG_GLIOMA_MAP05214              |
| cap + max_size=500   | 0.740 |      4.354 |    0.579 | KEGG_GLIOMA_MAP05214              |

* Anything tighter than 1000 (600 / 500) gives a slightly higher AUC, but
  it does so by **dropping every TCGA-BRCA `*_DOWN` set** *and* most
  `*_UP` sets, leaving 1–2 gating sets standing. That's brittle and
  loses the subtype signal we deliberately curated.
* `max_size = 1000` cleanly drops every `*_DOWN` set (DE_DOWN=1071,
  LUMINAL_A_DOWN=1095, LUMINAL_B_DOWN=1630, BASAL_DOWN=1387, HER2_DOWN=1461)
  while keeping all `*_UP` sets (484–803 genes) plus
  `TCGA_BRCA_RECURRENT_MUTATIONS`. Six gating sets total, with full
  subtype coverage.

Top-N truncation was tested (200 / 300 / 400 / 500) and dropped from the
final config. It hurts legitimate positives more than it helps:
`HALLMARK_ESTROGEN_RESPONSE_LATE` collapsed from 6.426 → 0.784, and
`BRCA1_BRCA2_DNA_DAMAGE_RESPONSE` from 4.888 → 1.243 at top_n=200.

### Per-pathway before/after on the 20-pathway panel

```
Pathway                              Label     Phase 0 (baseline)   Phase 2 (cap+max_1000)   Δ
KEGG_BREAST_CANCER_HSA05224          positive            11.867                  6.967     -4.900
REACTOME_ESR_MEDIATED_SIGNALING      positive            10.701                  6.633     -4.068
REACTOME_SIGNALING_BY_ERBB2          positive             7.737                  6.300     -1.437
HALLMARK_ESTROGEN_RESPONSE_LATE      positive             6.426                  1.047     -5.379
BRCA1_BRCA2_DNA_DAMAGE_RESPONSE      positive             4.888                  7.251     +2.363
HALLMARK_ESTROGEN_RESPONSE_EARLY     positive             4.444                  4.707     +0.263
HALLMARK_PI3K_AKT_MTOR_SIGNALING     positive             3.871                  4.134     +0.263
HALLMARK_P53_PATHWAY                 positive             0.000                  0.000      0.000
RANDOM_NEGATIVE_GENESET_A            negative            15.034                  0.623    -14.411
KEGG_GLIOMA_MAP05214                 negative             8.290                  6.300     -1.990
KEGG_PROSTATE_CANCER_MAP05215        negative             5.551                  5.814     +0.263
MUSCLE_CONTRACTION_KEGG_HSA04260     negative             4.396                  1.605     -2.791
TASTE_TRANSDUCTION_HSA04742          negative             4.140                  5.203     +1.063
OLFACTORY_TRANSDUCTION               negative             2.576                  1.175     -1.401
RANDOM_NEGATIVE_GENESET_B            negative             1.529                  1.792     +0.263
KEGG_PANCREATIC_CANCER_HSA05212      negative             1.360                  1.624     +0.264
KEGG_RENAL_CELL_CARCINOMA            negative             1.334                  1.597     +0.263
KEGG_HEPATOCELLULAR_CARCINOMA        negative             1.264                  1.527     +0.263
ALZHEIMERS_DISEASE_PATHWAY           negative             0.000                  0.000      0.000
PARKINSONS_DISEASE_PATHWAY           negative             0.000                  0.000      0.000
```

#### Acceptance against the plan's two pathological cases

* `RANDOM_NEGATIVE_GENESET_A` — **fixed.** Score collapsed from **15.034**
  (highest in the panel, beating every positive) to **0.623** (below 9
  of 12 negatives). It is no longer the top-scoring negative.
* `HALLMARK_P53_PATHWAY` — still **0.000**. None of the 6 surviving
  TCGA-BRCA gating sets has a significant overlap with the 158-gene
  Hallmark P53 pathway (best_k=0). This is structural to
  `BC_GATING_SOURCES`, which the plan explicitly lists as out-of-scope:
  > Reworking `BC_GATING_SOURCES` to add new disease databases (DisGeNET,
  > OpenTargets) — this is a separate research question.

  Phase 2 doesn't regress the P53 score (it was already 0.000 in baseline)
  but it can't fix it without expanding the gating gene-set library.

#### Confusion matrix at `bc_step2_min_score = 2.5`

Phase 0 (baseline):

|             | predicted ≥ 2.5 | predicted < 2.5 |
|-------------|----------------:|----------------:|
| **positive (8)** |       **7** |               1 |
| **negative (12)** |          6 |          **6** |

→ sensitivity 0.875, specificity 0.500.

Phase 2 (cap + max_size=1000):

|             | predicted ≥ 2.5 | predicted < 2.5 |
|-------------|----------------:|----------------:|
| **positive (8)** |       **6** |               2 |
| **negative (12)** |          3 |          **9** |

→ sensitivity 0.750, specificity 0.750. **F1 went from 0.625 → 0.706**;
specificity improved by 25 percentage points.

## Phase 3 — Re-tune and apply

The score-formula fix changed the score range substantially (positives
now max ~7.25 instead of ~11.9), so the plan-projected
`bc_step2_min_score = 4.0` is no longer optimal. We re-ran the
`investigate_thresholds.py` grid (378 combinations) with the new score
formula. Results live in
`validation/optimization_results/investigation_summary.json` and
`investigation_grid_results.csv`.

Grid best (sorted by step-2 F1 then score_separation):

| Parameter            | Value   |
|----------------------|--------:|
| `bc_step2_min_score` |   2.5   |
| `bc_q_gate`          |  1e-4   |
| `bc_k_gate`          |   2     |
| `step2_f1`           | 0.706   |
| `score_separation`   | 4.143   |
| `auc`                | 0.724   |

ROC-optimal `bc_step2_min_score` (Youden's J): **4.134**, but at the same
sensitivity/specificity (0.75 / 0.75) as the chosen 2.5 — the ROC curve
has a flat plateau across [2.5, 4.13], so we leave the threshold at 2.5
to keep marginal positives like `HALLMARK_PI3K_AKT_MTOR_SIGNALING` (4.13)
and `HALLMARK_ESTROGEN_RESPONSE_EARLY` (4.71) on the Step-2 candidate
list.

### Final defaults committed

`PipelineConfig` (in `src/pathway_discovery.py`) and `.env` now carry:

```python
bc_step2_min_score    = 2.5     # unchanged; ROC plateau across [2.5, 4.13]
bc_q_gate             = 0.0001  # tightened from 0.005 — true positives have q ≤ 1e-6
bc_k_gate             = 2       # loosened from 3 — captures HALLMARK_ESTROGEN_EARLY (k=2)
bc_w_q                = 1.0
bc_w_k                = 1.0
bc_w_sigcount         = 0.5
bc_w_evidence         = 0.5
bc_w_subtype          = 0.3
bc_s_q_cap            = 4.0     # NEW — caps the -log10(q) term
bc_de_set_top_n       = 0       # NEW — disabled (audit showed it hurts positives)
bc_max_gene_set_size  = 1000    # NEW — drops every TCGA-BRCA *_DOWN set
```

The previous (invalid) optimizer artefacts are preserved in
`validation/optimization_results/` (alongside a fresh
`run_<timestamp>/` subdirectory containing the post-fix results) so
future readers can compare.

## How to reproduce

```bash
# Phase 2 audit — re-scores the 20-pathway panel under 7 configurations.
python validation/audit_post_phase2.py

# Phase 3 grid search — runs the 378-cell grid on the 8+12 panel.
python validation/investigate_thresholds.py

# Phase 3 apply — copies optimized_parameters.json into PipelineConfig + .env.
python validation/apply_optimized_params.py --yes
```

## Outstanding work (out of scope for this plan)

* `HALLMARK_P53_PATHWAY` still scores 0.0. Fixing that requires expanding
  `BC_GATING_SOURCES` beyond the 11 TCGA-BRCA derived sets — likely
  adding DisGeNET / OpenTargets / COSMIC breast-cancer entries. The plan
  flags this as a separate research question.
* `validation/optimize_thresholds.py` evaluates F1 on `bc_relevance_pass`
  (the full q AND k AND evidence gate) rather than on the
  `bc_relevance_score > bc_step2_min_score` rank, so it can't tune the
  step-2 threshold directly. `investigate_thresholds.py` does the right
  thing and now serves as the canonical optimizer.
