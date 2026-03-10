"""Filter shared pathways to those relevant to breast-cancer biology.

Reads matching_pathways.txt (produced by dmp_data_matcher.py) and keeps
only pathways whose name contains at least one keyword or a recognized
synonym.  Outputs the filtered list to the console and to a text file.
"""

from __future__ import annotations

import re
from pathlib import Path

# Each user keyword maps to a list of case-insensitive patterns that
# capture the term itself plus common synonyms / gene symbols.
KEYWORD_PATTERNS: dict[str, list[str]] = {
    "breast": [
        r"breast",
        r"mammary",
    ],
    "cancer": [
        r"cancer",
        r"carcinom",        # carcinoma, carcinomas
        r"tumor",
        r"tumour",
        r"oncogen",         # oncogenic, oncogene
        r"neoplas",         # neoplasm, neoplastic
        r"malignan",        # malignant, malignancy
        r"metastas",        # metastasis, metastatic
        r"leukemia",
        r"lymphoma",
        r"melanoma",
        r"glioma",
        r"glioblastoma",
        r"sarcoma",
        r"adenocarcinom",
        r"myeloma",
    ],
    "estrogen": [
        r"estrogen",
        r"oestrogen",
        r"\bESR\b",         # estrogen receptor gene symbol
        r"\bGPER",          # G protein-coupled estrogen receptor
    ],
    "progesterone": [
        r"progest",         # progesterone, progestin, progestogen
        r"\bPGR\b",         # progesterone receptor gene symbol
        r"pregnenolone",    # immediate biosynthetic precursor
    ],
    "HER2": [
        r"HER[-\s]?2",     # HER2, HER-2, HER 2
        r"ERBB",           # ERBB family (ERBB2 = HER2; includes ERBB3/4)
    ],
    "endocrine": [
        r"endocrine",
        r"hormone",         # also matches "hormonal"
        r"steroid.+receptor",
    ],
}


def build_master_regex(patterns: dict[str, list[str]]) -> re.Pattern[str]:
    """Combine all synonym patterns into one compiled regex."""
    all_patterns = [p for group in patterns.values() for p in group]
    combined = "|".join(f"(?:{p})" for p in all_patterns)
    return re.compile(combined, re.IGNORECASE)


def match_keyword_group(pathway: str, patterns: dict[str, list[str]]) -> list[str]:
    """Return which keyword groups a pathway matched (for annotation)."""
    matched: list[str] = []
    for keyword, pats in patterns.items():
        for p in pats:
            if re.search(p, pathway, re.IGNORECASE):
                matched.append(keyword)
                break
    return matched


def filter_pathways(
    input_path: str,
    output_path: str,
    patterns: dict[str, list[str]],
) -> list[tuple[str, list[str]]]:
    """Read pathways from *input_path*, keep those matching any keyword.

    Returns a sorted list of (pathway, matched_keywords) tuples and
    writes the filtered names to *output_path*.
    """
    text = Path(input_path).read_text(encoding="utf-8")
    pathways = [line.strip() for line in text.splitlines() if line.strip()]

    master_re = build_master_regex(patterns)
    hits: list[tuple[str, list[str]]] = []
    for pw in pathways:
        if master_re.search(pw):
            groups = match_keyword_group(pw, patterns)
            hits.append((pw, groups))

    hits.sort(key=lambda x: x[0])

    print(f"\n{'='*70}")
    print(f"  Filtered pathways ({len(hits)} of {len(pathways)} matched)")
    print(f"{'='*70}")
    for pw, groups in hits:
        tags = ", ".join(groups)
        print(f"  [{tags}]  {pw}")
    print()

    out = Path(output_path)
    out.write_text(
        "\n".join(pw for pw, _ in hits) + "\n",
        encoding="utf-8",
    )
    print(f"Filtered list saved to {out}")
    return hits


if __name__ == "__main__":
    filter_pathways(
        input_path="output/matching_pathways.txt",
        output_path="output/filtered_pathways.txt",
        patterns=KEYWORD_PATTERNS,
    )
