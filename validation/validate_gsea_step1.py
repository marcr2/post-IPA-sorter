"""Minimal sanity check for the Step-1 GSEA prerank wrapper.

Runs a tiny synthetic prerank where one gene set is concentrated at the top
of the ranking and a decoy set is mid-ranked. Ensures the positive set gets
the larger NES.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from src.pathway_discovery import PipelineConfig, run_gsea_step1


def main() -> None:
    rng = np.random.default_rng(42)
    genes = [f"G{i:03d}" for i in range(200)]
    scores = rng.normal(0, 1, size=len(genes))

    # Make the first 30 genes strongly positive.
    for i in range(30):
        scores[i] += 4.0

    rnk = pd.Series(scores, index=pd.Index(genes, name="Gene")).sort_values(ascending=False)

    pos = genes[:25]
    decoy = genes[80:105]
    gene_sets = {"POS_TOP": pos, "DECOY_MID": decoy}

    cfg = PipelineConfig()
    cfg.gsea_permutation_n = 200
    res = run_gsea_step1(rnk, gene_sets, cfg).set_index("Pathway")

    nes_pos = float(res.loc["POS_TOP", "bc_nes"])
    nes_decoy = float(res.loc["DECOY_MID", "bc_nes"])
    assert nes_pos > nes_decoy, (nes_pos, nes_decoy)

    print("OK: POS_TOP NES > DECOY_MID NES", nes_pos, nes_decoy)


if __name__ == "__main__":
    main()

