"""Small unit tests for v2 BC scoring primitives.

Run:
    python -m validation.unit_test_bc_scoring_v2
"""

from __future__ import annotations

import unittest

import pandas as pd

from src.network_construction import Edge
from src.pathway_discovery import (
    PipelineConfig,
    compute_bc_relevance_v2,
    compute_topology_weights,
    context_weight,
    pathway_topology_multiplier,
)


class TestContextWeight(unittest.TestCase):
    def test_context_weight_defaults(self) -> None:
        cfg = PipelineConfig()
        w = context_weight([], cfg.context_weights)
        self.assertGreater(w, 0.0)

    def test_context_weight_promoter_island(self) -> None:
        cfg = PipelineConfig()
        w = context_weight(["TSS200", "Island"], cfg.context_weights)
        self.assertAlmostEqual(w, 1.0, places=12)

    def test_context_weight_body_opensea(self) -> None:
        cfg = PipelineConfig()
        w = context_weight(["Body", "OpenSea"], cfg.context_weights)
        self.assertAlmostEqual(w, 0.4 * 0.2, places=12)


class TestTopologyWeights(unittest.TestCase):
    def test_topology_weights_signed_out_degree(self) -> None:
        genes = ["A", "B", "C"]
        edges = [
            Edge(a="A", b="B", source="x", score=1.0, interaction_type="activation", directed=True, acting_on="B"),
            Edge(a="A", b="C", source="x", score=1.0, interaction_type="inhibition", directed=True, acting_on="C"),
        ]
        w = compute_topology_weights(genes, edges=edges, metric="out_degree_centrality", use_signed=True)
        self.assertIn("A", w)
        self.assertGreaterEqual(w["A"], w["B"])

    def test_topology_multiplier_range(self) -> None:
        weights = {"A": 1.0, "B": 0.0}
        t = pathway_topology_multiplier(weights, ["A", "B"], alpha=0.5)
        self.assertGreaterEqual(t, 0.5)
        self.assertLessEqual(t, 1.0)


class TestBCRelevanceV2(unittest.TestCase):
    def test_compute_bc_relevance_v2_deterministic(self) -> None:
        cfg = PipelineConfig()
        row = pd.Series({"bc_gsea_qval": 1e-6, "bc_nes": 3.0})
        gate = {"subtype_coverage": "luminal,basal", "evidence_types": "expression,mutation"}
        out = compute_bc_relevance_v2(
            gsea_row=row,
            gate=gate,
            annotation_hits=2,
            topology_multiplier=1.0,
            config=cfg,
        )
        self.assertIn("bc_score_v2", out)
        self.assertGreaterEqual(out["bc_score_v2"], 0.0)
        self.assertLessEqual(out["bc_score_v2"], 1.0)


if __name__ == "__main__":
    unittest.main()

