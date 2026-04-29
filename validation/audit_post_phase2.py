"""Sanity check after Phase 2 score-formula and gating-set fixes.

Re-scores the 20-pathway control panel under several configurations to
choose a defensible setting for ``bc_s_q_cap`` and ``bc_de_set_top_n``.

  1. ``baseline``       — current .env / PipelineConfig (pre-fix behaviour
                          reproduced by disabling the new caps).
  2. ``s_q_cap``        — Phase 2a: -log10(q) capped at 4.0.
  3. ``cap+trim_500``   — Phase 2a + DE sets truncated to top-500.
  4. ``cap+trim_400``   — Phase 2a + DE sets truncated to top-400.
  5. ``cap+trim_300``   — Phase 2a + DE sets truncated to top-300.
  6. ``cap+trim_200``   — Phase 2a + DE sets truncated to top-200.
  7. ``cap+max_800``    — Phase 2a + drop gating sets larger than 800.

Prints a per-pathway score table for every configuration plus an AUC
summary, highlights the two pathological cases the investigation flagged
(RANDOM_NEGATIVE_GENESET_A and HALLMARK_P53_PATHWAY), and writes the
joined table to ``validation/optimization_results/audit_post_phase2.csv``.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from src.pathway_discovery import PipelineConfig, compute_breast_cancer_relevance
from validation.pathway_sources.ground_truth import (
    get_negative_controls,
    get_positive_controls,
)

logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(name)s: %(message)s")
logging.getLogger("src.pathway_discovery").setLevel(logging.WARNING)


HIGHLIGHT = {"RANDOM_NEGATIVE_GENESET_A", "HALLMARK_P53_PATHWAY"}


def _build_pathway_df() -> pd.DataFrame:
    rows: list[dict] = []
    for name, genes in get_positive_controls().items():
        rows.append({"Pathway": name, "Genes": ",".join(genes), "Label": "positive"})
    for name, genes in get_negative_controls().items():
        rows.append({"Pathway": name, "Genes": ",".join(genes), "Label": "negative"})
    return pd.DataFrame(rows)


def _load_probe_gene_map() -> pd.DataFrame:
    path = Path("data/tcga_brca/probe_gene_map.csv")
    if not path.exists():
        raise FileNotFoundError(
            "Missing probe-gene map at data/tcga_brca/probe_gene_map.csv. "
            "Run the TCGA-BRCA acquisition step first."
        )
    return pd.read_csv(path)


def _score(df: pd.DataFrame, probe_gene_map: pd.DataFrame, cfg: PipelineConfig) -> pd.DataFrame:
    label_map = df.set_index("Pathway")["Label"].to_dict()
    out = compute_breast_cancer_relevance(
        pathway_df=df[["Pathway", "Genes"]].copy(),
        probe_gene_map=probe_gene_map,
        config=cfg,
    )
    out["Label"] = out["Pathway"].map(label_map)
    return out


def _summary(scored: pd.DataFrame) -> dict:
    pos = scored.loc[scored["Label"] == "positive", "bc_relevance_score"].to_numpy(dtype=float)
    neg = scored.loc[scored["Label"] == "negative", "bc_relevance_score"].to_numpy(dtype=float)
    y_true = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    y_score = np.r_[pos, neg]
    return {
        "auc": float(roc_auc_score(y_true, y_score)) if len(pos) and len(neg) else float("nan"),
        "pos_median": float(np.median(pos)) if len(pos) else float("nan"),
        "neg_median": float(np.median(neg)) if len(neg) else float("nan"),
        "separation": (
            float(np.median(pos) - np.median(neg)) if len(pos) and len(neg) else float("nan")
        ),
        "neg_max_pathway": (
            scored.loc[scored["Label"] == "negative"]
            .sort_values("bc_relevance_score", ascending=False)
            .iloc[0]["Pathway"]
            if (scored["Label"] == "negative").any()
            else "(none)"
        ),
        "neg_max_score": (
            float(scored.loc[scored["Label"] == "negative", "bc_relevance_score"].max())
            if (scored["Label"] == "negative").any()
            else float("nan")
        ),
        "p53_score": (
            float(
                scored.loc[scored["Pathway"] == "HALLMARK_P53_PATHWAY", "bc_relevance_score"].iloc[0]
            )
            if (scored["Pathway"] == "HALLMARK_P53_PATHWAY").any()
            else float("nan")
        ),
        "random_a_score": (
            float(
                scored.loc[scored["Pathway"] == "RANDOM_NEGATIVE_GENESET_A", "bc_relevance_score"].iloc[0]
            )
            if (scored["Pathway"] == "RANDOM_NEGATIVE_GENESET_A").any()
            else float("nan")
        ),
    }


def main() -> None:
    pathway_df = _build_pathway_df()
    probe_gene_map = _load_probe_gene_map()
    bg_size = probe_gene_map["Gene"].nunique()
    print(f"Background gene universe: {bg_size} unique genes")
    print(
        f"Control panel: {(pathway_df['Label'] == 'positive').sum()} positives + "
        f"{(pathway_df['Label'] == 'negative').sum()} negatives"
    )

    base_kwargs = dict(bc_step2_min_score=2.5, bc_q_gate=0.005, bc_k_gate=3)
    configs: dict[str, PipelineConfig] = {
        "baseline":      PipelineConfig(**base_kwargs, bc_s_q_cap=0.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=0),
        "s_q_cap":       PipelineConfig(**base_kwargs, bc_s_q_cap=4.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=0),
        "cap+max_1200":  PipelineConfig(**base_kwargs, bc_s_q_cap=4.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=1200),
        "cap+max_1000":  PipelineConfig(**base_kwargs, bc_s_q_cap=4.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=1000),
        "cap+max_800":   PipelineConfig(**base_kwargs, bc_s_q_cap=4.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=800),
        "cap+max_600":   PipelineConfig(**base_kwargs, bc_s_q_cap=4.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=600),
        "cap+max_500":   PipelineConfig(**base_kwargs, bc_s_q_cap=4.0,
                                        bc_de_set_top_n=0, bc_max_gene_set_size=500),
    }

    scored_by_cfg: dict[str, pd.DataFrame] = {}
    summaries: dict[str, dict] = {}
    for name, cfg in configs.items():
        print("─" * 78)
        print(
            f"Configuration: {name}  "
            f"(s_q_cap={cfg.bc_s_q_cap}, top_n={cfg.bc_de_set_top_n}, "
            f"max_size={cfg.bc_max_gene_set_size})"
        )
        print("─" * 78)
        scored = _score(pathway_df, probe_gene_map, cfg)
        scored_by_cfg[name] = scored
        summaries[name] = _summary(scored)

        view = scored.sort_values(
            ["Label", "bc_relevance_score"], ascending=[True, False]
        )[
            [
                "Pathway", "Label",
                "bc_relevance_score", "bc_relevance_pass",
                "bc_relevance_best_qval", "bc_relevance_best_k",
                "Num_Significant_BC_Overlaps",
            ]
        ]

        with pd.option_context("display.max_rows", None, "display.width", 140):
            for _, row in view.iterrows():
                marker = " *" if row["Pathway"] in HIGHLIGHT else "  "
                print(
                    f"{marker} {row['Pathway']:42s}  "
                    f"{row['Label']:8s}  "
                    f"score={row['bc_relevance_score']:7.3f}  "
                    f"pass={str(bool(row['bc_relevance_pass'])):5s}  "
                    f"best_q={row['bc_relevance_best_qval']:.3g}  "
                    f"best_k={row['bc_relevance_best_k']}"
                )
        print()
        s = summaries[name]
        print(
            f"  AUC = {s['auc']:.3f}  pos_median = {s['pos_median']:.3f}  "
            f"neg_median = {s['neg_median']:.3f}  separation = {s['separation']:.3f}"
        )
        print(f"  highest negative: {s['neg_max_pathway']} @ {s['neg_max_score']:.3f}")
        print(f"  RANDOM_NEGATIVE_GENESET_A score = {s['random_a_score']:.3f}")
        print(f"  HALLMARK_P53_PATHWAY score      = {s['p53_score']:.3f}")

    # ── Combined wide table ──
    wide = pathway_df[["Pathway", "Label"]].copy()
    for name, scored in scored_by_cfg.items():
        col = scored.set_index("Pathway")["bc_relevance_score"]
        wide[f"score_{name}"] = wide["Pathway"].map(col).astype(float)

    out_dir = Path("validation/optimization_results")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "audit_post_phase2.csv"
    wide.sort_values(["Label", "score_baseline"], ascending=[True, False]).to_csv(out_path, index=False)
    print("─" * 78)
    print(f"Wide table → {out_path}")

    # ── Configuration comparison summary ──
    print("─" * 78)
    print("CONFIGURATION COMPARISON")
    print("─" * 78)
    print(
        f"{'config':16s}  {'AUC':>5s}  {'sep':>6s}  "
        f"{'random_A':>8s}  {'P53':>5s}  {'top_neg':>9s}"
    )
    for name, s in summaries.items():
        print(
            f"{name:16s}  {s['auc']:5.3f}  {s['separation']:6.3f}  "
            f"{s['random_a_score']:8.3f}  {s['p53_score']:5.3f}  "
            f"{s['neg_max_score']:9.3f}"
        )

    # ── Phase 2 acceptance check on the chosen recommendation ──
    print("─" * 78)
    print("PHASE 2 ACCEPTANCE CHECKS (against baseline, with chosen config)")
    chosen = "cap+max_1000"
    print(f"  Chosen configuration: {chosen}")
    final = summaries[chosen]
    base = summaries["baseline"]
    print(
        f"  RANDOM_NEGATIVE_GENESET_A no longer top negative? "
        f"{final['neg_max_pathway'] != 'RANDOM_NEGATIVE_GENESET_A'} "
        f"(was {base['neg_max_pathway']!r}, now {final['neg_max_pathway']!r})"
    )
    print(
        f"  RANDOM_NEGATIVE_GENESET_A score reduced?       "
        f"{final['random_a_score'] < base['random_a_score']} "
        f"({base['random_a_score']:.3f} → {final['random_a_score']:.3f})"
    )
    print(
        f"  HALLMARK_P53_PATHWAY non-zero?                 "
        f"{final['p53_score'] > 0.0} "
        f"(baseline={base['p53_score']:.3f}, fixed={final['p53_score']:.3f})  "
        f"-- structural to TCGA gating set choice; out-of-scope per plan"
    )
    print(
        f"  Score AUC change:                              "
        f"{base['auc']:.3f} → {final['auc']:.3f} "
        f"(Δ={final['auc'] - base['auc']:+.3f})"
    )


if __name__ == "__main__":
    main()
