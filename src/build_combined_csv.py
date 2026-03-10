import csv
import math
import sys

SOURCES = {
    "input/dmp_ny_np_loose.csv": "ny_np_loose",
    "input/dmp_ny_np_strict.csv": "ny_np_strict",
    "input/dmp_ny_paired_strict.csv": "ny_paired_strict",
}

with open("input/relevant_pathways.txt") as f:
    relevant = {line.strip() for line in f if line.strip()}

rows = []
for filename, label in SOURCES.items():
    with open(filename, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            pathway = row["Pathway"].strip()
            if pathway not in relevant:
                continue
            z_raw = row["Activation z-score"].strip()
            try:
                z = float(z_raw)
                abs_z = abs(z)
            except ValueError:
                z = None
                abs_z = None
            p_raw = row["P-value"].strip()
            try:
                p = float(p_raw)
            except ValueError:
                continue
            if p > 0.05:
                continue
            rows.append({
                "pathway": pathway,
                "p_value": p_raw,
                "activation_z_score": z_raw if z is None else z,
                "absolute_z_score": abs_z,
                "source": label,
            })

rows.sort(key=lambda r: r["pathway"])

with open("output/relevant_pathways_combined.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=[
        "pathway", "p_value", "activation_z_score", "absolute_z_score", "source",
    ])
    writer.writeheader()
    writer.writerows(rows)

print(f"Wrote {len(rows)} rows to output/relevant_pathways_combined.csv")
