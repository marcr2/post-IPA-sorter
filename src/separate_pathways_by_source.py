"""Separate filtered pathways by source and assign their p-values and z-scores.

Reads the combined pathway table (both ny_np_strict and ny_paired_strict rows),
splits into per-source DataFrames, and writes each to a CSV in results/.
"""

from __future__ import annotations

import pandas as pd
from pathlib import Path

OUTPUT_DIR = Path("results")

RAW_DATA = [
    ("14-3-3-mediated Signaling", 0.04, 3, "ny_np_strict"),
    ("14-3-3-mediated Signaling", 0.0052, 3, "ny_paired_strict"),
    ("Acetylcholine Receptor Signaling Pathway", 0.0000169, 2.52, "ny_np_strict"),
    ("Acetylcholine Receptor Signaling Pathway", 0.000388, 3.21, "ny_paired_strict"),
    ("Actin Cytoskeleton Signaling", 0.02, 2.71, "ny_np_strict"),
    ("Actin Cytoskeleton Signaling", 0.04, 1.67, "ny_paired_strict"),
    ("Adrenergic Receptor Signaling Pathway (Enhanced)", 0.00000492, 1.96, "ny_np_strict"),
    ("Adrenergic Receptor Signaling Pathway (Enhanced)", 0.00123, 3.05, "ny_paired_strict"),
    ("Apelin Endothelial Signaling Pathway", 0.01, 2.53, "ny_np_strict"),
    ("Apelin Endothelial Signaling Pathway", 0.00305, 2.53, "ny_paired_strict"),
    ("Breast Cancer Regulation by Stathmin1", 0.02, 4.13, "ny_np_strict"),
    ("Breast Cancer Regulation by Stathmin1", 0.04, 3.71, "ny_paired_strict"),
    ("CCR3 Signaling in Eosinophils", 0.00287, 2.45, "ny_np_strict"),
    ("CCR3 Signaling in Eosinophils", 0.00691, 2.45, "ny_paired_strict"),
    ("CGRP in Inflammation and Nociception Signaling Pathway", 0.01, 2.11, "ny_np_strict"),
    ("CGRP in Inflammation and Nociception Signaling Pathway", 0.001, 2.71, "ny_paired_strict"),
    ("CREB Signaling in Neurons", 0.0000443, 4.64, "ny_np_strict"),
    ("CREB Signaling in Neurons", 0.00266, 4.2, "ny_paired_strict"),
    ("CXCR4 Signaling", 0.01, 2.71, "ny_np_strict"),
    ("CXCR4 Signaling", 0.00848, 2.53, "ny_paired_strict"),
    ("Calcium Signaling", 0.000198, 2.14, "ny_np_strict"),
    ("Calcium Signaling", 0.00287, 2.11, "ny_paired_strict"),
    ("Cardiac Hypertrophy Signaling", 0.00408, 2.84, "ny_np_strict"),
    ("Cardiac Hypertrophy Signaling", 0.03, 2.53, "ny_paired_strict"),
    ("Cardiac Hypertrophy Signaling (Enhanced)", 0.0000102, 4.8, "ny_np_strict"),
    ("Cardiac Hypertrophy Signaling (Enhanced)", 0.000368, 4.6, "ny_paired_strict"),
    ("Cardiac conduction", 0.000154, 2.67, "ny_np_strict"),
    ("Cardiac conduction", 0.00471, 3, "ny_paired_strict"),
    ("Cholecystokinin/Gastrin-mediated Signaling", 0.000693, 2.31, "ny_np_strict"),
    ("Cholecystokinin/Gastrin-mediated Signaling", 0.00233, 2.33, "ny_paired_strict"),
    ("Docosahexaenoic Acid (DHA) Signaling", 0.00112, 2.52, "ny_np_strict"),
    ("Docosahexaenoic Acid (DHA) Signaling", 0.00139, 2.84, "ny_paired_strict"),
    ("Dopamine-DARPP32 Feedback in cAMP Signaling", 0.0000125, 2.67, "ny_np_strict"),
    ("Dopamine-DARPP32 Feedback in cAMP Signaling", 0.000034, 2.71, "ny_paired_strict"),
    ("EGF Signaling", 0.01, 2.45, "ny_np_strict"),
    ("EGF Signaling", 0.01, 2.24, "ny_paired_strict"),
    ("ERBB4 Signaling", 0.03, 2.24, "ny_np_strict"),
    ("ERBB4 Signaling", 0.02, 2, "ny_paired_strict"),
    ("ERK/MAPK Signaling", 0.02, 2.11, "ny_np_strict"),
    ("ERK/MAPK Signaling", 0.02, 1.67, "ny_paired_strict"),
    ("Effects of PIP2 hydrolysis", 0.00201, 2.24, "ny_np_strict"),
    ("Effects of PIP2 hydrolysis", 0.00396, 2, "ny_paired_strict"),
    ("Egg-Sperm Fusion Signaling Pathway", 0.01, 2.33, "ny_np_strict"),
    ("Egg-Sperm Fusion Signaling Pathway", 0.02, 1.89, "ny_paired_strict"),
    ("Eicosanoid Signaling", 0.02, 2.18, "ny_np_strict"),
    ("Eicosanoid Signaling", 0.04, 2.31, "ny_paired_strict"),
    ("Endocannabinoid Neuronal Synapse Pathway", 0.00202, 1.51, "ny_np_strict"),
    ("Endocannabinoid Neuronal Synapse Pathway", 0.03, 2.12, "ny_paired_strict"),
    ("Endothelin-1 Signaling", 0.00721, 2.5, "ny_np_strict"),
    ("Endothelin-1 Signaling", 0.00841, 2.53, "ny_paired_strict"),
    ("FGF Signaling", 0.03, 2.65, "ny_np_strict"),
    ("FGF Signaling", 0.02, 2.45, "ny_paired_strict"),
    ("FLT3 Signaling", 0.01, 2.24, "ny_np_strict"),
    ("FLT3 Signaling", 0.01, 2, "ny_paired_strict"),
    ("Factors Promoting Cardiogenesis in Vertebrates", 0.04, 3.16, "ny_np_strict"),
    ("Factors Promoting Cardiogenesis in Vertebrates", 0.00407, 3.16, "ny_paired_strict"),
    ("Fcγ Receptor-mediated Phagocytosis in Macrophages and Monocytes", 0.04, 2.45, "ny_np_strict"),
    ("Fcγ Receptor-mediated Phagocytosis in Macrophages and Monocytes", 0.00778, 2.45, "ny_paired_strict"),
    ("G Beta Gamma Signaling", 0.0000407, 1.94, "ny_np_strict"),
    ("G Beta Gamma Signaling", 0.00136, 2.33, "ny_paired_strict"),
    ("G-Protein Coupled Receptor Signaling", 0.00167, 3.36, "ny_np_strict"),
    ("G-Protein Coupled Receptor Signaling", 0.00543, 3.66, "ny_paired_strict"),
    ("GNRH Signaling", 0.000371, 2.31, "ny_np_strict"),
    ("GNRH Signaling", 0.000971, 2.53, "ny_paired_strict"),
    ("GP6 Signaling Pathway", 0.00000186, 4, "ny_np_strict"),
    ("GP6 Signaling Pathway", 0.000312, 2.11, "ny_paired_strict"),
    ("GPCR-Mediated Nutrient Sensing in Enteroendocrine Cells", 0.0000587, 2.14, "ny_np_strict"),
    ("GPCR-Mediated Nutrient Sensing in Enteroendocrine Cells", 0.000689, 2.53, "ny_paired_strict"),
    ("Glioma Signaling", 0.03, 2.83, "ny_np_strict"),
    ("Glioma Signaling", 0.04, 2.45, "ny_paired_strict"),
    ("Glutaminergic Receptor Signaling Pathway (Enhanced)", 0.00000035, 3.9, "ny_np_strict"),
    ("Glutaminergic Receptor Signaling Pathway (Enhanced)", 0.00000628, 3.71, "ny_paired_strict"),
    ("Gαq Signaling", 0.00212, 2.31, "ny_np_strict"),
    ("Gαq Signaling", 0.00303, 2.33, "ny_paired_strict"),
    ("HGF Signaling", 0.000167, 3.32, "ny_np_strict"),
    ("HGF Signaling", 0.000381, 3.16, "ny_paired_strict"),
    ("HIF1α Signaling", 0.01, 2.67, "ny_np_strict"),
    ("HIF1α Signaling", 0.01, 2.11, "ny_paired_strict"),
    ("Insulin Secretion Signaling Pathway", 0.0000177, 2.84, "ny_np_strict"),
    ("Insulin Secretion Signaling Pathway", 0.0000255, 2.67, "ny_paired_strict"),
    ("Integration of energy metabolism", 0.0000196, 2.14, "ny_np_strict"),
    ("Integration of energy metabolism", 0.00134, 1.67, "ny_paired_strict"),
    ("L1CAM interactions", 0.00108, 3.46, "ny_np_strict"),
    ("L1CAM interactions", 0.01, 2.83, "ny_paired_strict"),
    ("Leukocyte Extravasation Signaling", 0.00721, 2.89, "ny_np_strict"),
    ("Leukocyte Extravasation Signaling", 0.02, 2.53, "ny_paired_strict"),
    ("Metabolism of water-soluble vitamins and cofactors", 0.02, 1.89, "ny_np_strict"),
    ("Metabolism of water-soluble vitamins and cofactors", 0.02, 1.63, "ny_paired_strict"),
    ("NF1 RAS Signaling Pathway", 0.00104, 3.31, "ny_np_strict"),
    ("NF1 RAS Signaling Pathway", 0.01, 2.13, "ny_paired_strict"),
    ("Netrin Signaling", 0.00000262, 2.83, "ny_np_strict"),
    ("Netrin Signaling", 0.000000321, 2.5, "ny_paired_strict"),
    ("Neuropathic Pain Signaling in Dorsal Horn Neurons", 0.000177, 2.89, "ny_np_strict"),
    ("Neuropathic Pain Signaling in Dorsal Horn Neurons", 0.00083, 2.33, "ny_paired_strict"),
    ("Nitric Oxide Signaling in the Cardiovascular System", 0.0000156, 2.89, "ny_np_strict"),
    ("Nitric Oxide Signaling in the Cardiovascular System", 0.000177, 2.33, "ny_paired_strict"),
    ("O-linked glycosylation", 0.00743, 3.16, "ny_np_strict"),
    ("O-linked glycosylation", 0.00848, 2.83, "ny_paired_strict"),
    ("Olfactory Signaling Pathway", 0.00000759, 3.46, "ny_np_strict"),
    ("Olfactory Signaling Pathway", 0.03, 2.24, "ny_paired_strict"),
    ("Opioid Signaling Pathway", 0.00000184, 2.13, "ny_np_strict"),
    ("Opioid Signaling Pathway", 0.0000767, 2.67, "ny_paired_strict"),
    ("Opioid Signalling", 0.00371, 1.67, "ny_np_strict"),
    ("Opioid Signalling", 0.00653, 1.89, "ny_paired_strict"),
    ("Orexin Signaling Pathway", 0.00000348, 2.86, "ny_np_strict"),
    ("Orexin Signaling Pathway", 0.000104, 3.64, "ny_paired_strict"),
    ("Oxytocin Signaling Pathway", 0.00000241, 2.89, "ny_np_strict"),
    ("Oxytocin Signaling Pathway", 0.000758, 3.15, "ny_paired_strict"),
    ("Oxytocin in Brain Signaling Pathway", 0.00000623, 1.61, "ny_np_strict"),
    ("Oxytocin in Brain Signaling Pathway", 0.0000378, 2.14, "ny_paired_strict"),
    ("P2Y Purinergic Receptor Signaling Pathway", 0.04, 1.67, "ny_np_strict"),
    ("P2Y Purinergic Receptor Signaling Pathway", 0.00573, 2.33, "ny_paired_strict"),
    ("Pancreatic Secretion Signaling Pathway", 0.00000121, 2.29, "ny_np_strict"),
    ("Pancreatic Secretion Signaling Pathway", 0.000000169, 2.84, "ny_paired_strict"),
    ("Phagosome Formation", 0.00147, 5.69, "ny_np_strict"),
    ("Phagosome Formation", 0.03, 4.6, "ny_paired_strict"),
    ("Proteasomal PSMD10 Signaling Pathway", 0.03, 3, "ny_np_strict"),
    ("Proteasomal PSMD10 Signaling Pathway", 0.03, 2.65, "ny_paired_strict"),
    ("Pyroptosis Signaling Pathway", 0.02, 2.45, "ny_np_strict"),
    ("Pyroptosis Signaling Pathway", 0.01, 2.24, "ny_paired_strict"),
    ("RHO GTPase cycle", 0.02, 2.86, "ny_np_strict"),
    ("RHO GTPase cycle", 0.03, 2.83, "ny_paired_strict"),
    ("RHOGDI Signaling", 0.000222, -2.89, "ny_np_strict"),
    ("RHOGDI Signaling", 0.000111, -3.05, "ny_paired_strict"),
    ("Renin-Angiotensin Signaling", 0.00931, 1.67, "ny_np_strict"),
    ("Renin-Angiotensin Signaling", 0.01, 1.89, "ny_paired_strict"),
    ("Role of NFAT in Cardiac Hypertrophy", 0.0000449, 3.27, "ny_np_strict"),
    ("Role of NFAT in Cardiac Hypertrophy", 0.000548, 3.36, "ny_paired_strict"),
    ("S100 Family Signaling Pathway", 0.000155, 5.4, "ny_np_strict"),
    ("S100 Family Signaling Pathway", 0.00181, 4.24, "ny_paired_strict"),
    ("SNARE Signaling Pathway", 0.00804, 2.53, "ny_np_strict"),
    ("SNARE Signaling Pathway", 0.02, 1.89, "ny_paired_strict"),
    ("Sensory processing of sound by inner hair cells of the cochlea", 0.03, 2.45, "ny_np_strict"),
    ("Sensory processing of sound by inner hair cells of the cochlea", 0.00146, 2.65, "ny_paired_strict"),
    ("Sensory processing of sound by outer hair cells of the cochlea", 0.04, 2.24, "ny_np_strict"),
    ("Sensory processing of sound by outer hair cells of the cochlea", 0.01, 2.24, "ny_paired_strict"),
    ("Serotonin Receptor Signaling", 0.00193, 3.53, "ny_np_strict"),
    ("Serotonin Receptor Signaling", 0.000654, 4.08, "ny_paired_strict"),
    ("Sertoli Cell-Sertoli Cell Junction Signaling", 0.000133, 2.84, "ny_np_strict"),
    ("Sertoli Cell-Sertoli Cell Junction Signaling", 0.0032, 3.21, "ny_paired_strict"),
    ("Signaling by TGF-beta Receptor Complex", 0.04, 2.24, "ny_np_strict"),
    ("Signaling by TGF-beta Receptor Complex", 0.00198, 2.45, "ny_paired_strict"),
    ("Sperm Motility", 0.00773, 2.53, "ny_np_strict"),
    ("Sperm Motility", 0.01, 2.12, "ny_paired_strict"),
    ("Synaptic Long Term Depression", 0.0000553, 2.98, "ny_np_strict"),
    ("Synaptic Long Term Depression", 0.000388, 3.21, "ny_paired_strict"),
    ("Synaptic Long Term Potentiation", 0.00116, 2.11, "ny_np_strict"),
    ("Synaptic Long Term Potentiation", 0.00345, 2.12, "ny_paired_strict"),
    ("Synaptogenesis Signaling Pathway", 0.000269, 3.41, "ny_np_strict"),
    ("Synaptogenesis Signaling Pathway", 0.00000395, 3.41, "ny_paired_strict"),
    ("Thrombin Signaling", 0.01, 2.67, "ny_np_strict"),
    ("Thrombin Signaling", 0.02, 2.53, "ny_paired_strict"),
    ("Transcriptional and post-translational regulation of MITF-M expression and activity", 0.02, 2.45, "ny_np_strict"),
    ("Transcriptional and post-translational regulation of MITF-M expression and activity", 0.02, 2.24, "ny_paired_strict"),
    ("VEGF Family Ligand-Receptor Interactions", 0.00273, 2.83, "ny_np_strict"),
    ("VEGF Family Ligand-Receptor Interactions", 0.0051, 2.45, "ny_paired_strict"),
    ("WNT/SHH Axonal Guidance Signaling Pathway", 0.00024, 1.81, "ny_np_strict"),
    ("WNT/SHH Axonal Guidance Signaling Pathway", 0.00131, 2.11, "ny_paired_strict"),
    ("eNOS Signaling", 0.00134, 1.9, "ny_np_strict"),
    ("eNOS Signaling", 0.02, 2.12, "ny_paired_strict"),
    ("fMLP Signaling in Neutrophils", 0.04, 2.65, "ny_np_strict"),
    ("fMLP Signaling in Neutrophils", 0.04, 2.45, "ny_paired_strict"),
    ("nNOS Signaling in Skeletal Muscle Cells", 0.0000444, 2.33, "ny_np_strict"),
    ("nNOS Signaling in Skeletal Muscle Cells", 0.00132, 2.45, "ny_paired_strict"),
    ("α-Adrenergic Signaling", 0.01, 1.63, "ny_np_strict"),
    ("α-Adrenergic Signaling", 0.02, 2, "ny_paired_strict"),
]


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(RAW_DATA, columns=["pathway", "p_value", "z_score", "source"])

    sources = {
        "ny_np_strict": "filtered_pathways_np.csv",
        "ny_paired_strict": "filtered_pathways_paired.csv",
    }

    for source_label, filename in sources.items():
        subset = (
            df[df["source"] == source_label]
            .drop(columns="source")
            .sort_values("pathway")
            .reset_index(drop=True)
        )
        out_path = OUTPUT_DIR / filename
        subset.to_csv(out_path, index=False)
        print(f"Wrote {len(subset)} pathways to {out_path}")

    print(f"\nTotal pathways in combined table: {len(df)}")
    print(f"  ny_np_strict:     {(df['source'] == 'ny_np_strict').sum()}")
    print(f"  ny_paired_strict: {(df['source'] == 'ny_paired_strict').sum()}")


if __name__ == "__main__":
    main()
