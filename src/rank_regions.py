"""Rank the four paratope regions (CDR1, CDR2, CDR3, framework = FR1-4) by
buried surface area for every protein/peptide complex.

Keeps complexes whose antigen includes PROTEIN or PEPTIDE (haptens/ions-only
antigens are dropped) and whose total interface BSA is >= 300 A^2 (smaller
interfaces are probably crystal contacts; none in the published set).

    python src/rank_regions.py

Reads  results/bsa/cdr_bsa.csv
Writes results/bsa/region_ranking.csv  -- one row per analysed complex:
       top / second region, their BSA (top_val, second_val, A^2) and share of
       nanobody BSA (top_pct, second_pct), plus the per-region BSA columns.
"""
import os
import sys

import pandas as pd

SRC = "results/bsa/cdr_bsa.csv"
OUT = "results/bsa/region_ranking.csv"
MIN_TOTAL_BSA = 300.0
REGION_COL = {"CDR1": "bsa_CDR1", "CDR2": "bsa_CDR2", "CDR3": "bsa_CDR3",
              "Framework": "bsa_framework"}

d = pd.read_csv(SRC)
n_all = len(d)
d = d[d.antigen_type.fillna("").str.contains("PROTEIN|PEPTIDE")]
n_prot = len(d)
d = d[d.bsa_total >= MIN_TOTAL_BSA].copy()


def top_two(row):
    # stable sort in CDR1, CDR2, CDR3, Framework order breaks exact ties
    ranked = sorted(REGION_COL, key=lambda r: row[REGION_COL[r]], reverse=True)
    return pd.Series({"top": ranked[0], "top_val": row[REGION_COL[ranked[0]]],
                      "second": ranked[1],
                      "second_val": row[REGION_COL[ranked[1]]]})


d = d.join(d.apply(top_two, axis=1))
d["top_pct"] = (100 * d.top_val / d.bsa_nanobody).round(2)
d["second_pct"] = (100 * d.second_val / d.bsa_nanobody).round(2)

cols = ["id", "pdb", "chain", "antigen_chains", "antigen_name", "antigen_type",
        "top", "top_val", "top_pct", "second", "second_val", "second_pct",
        "bsa_CDR1", "bsa_CDR2", "bsa_CDR3", "bsa_FR1", "bsa_FR2", "bsa_FR3",
        "bsa_FR4", "bsa_framework", "bsa_nanobody", "bsa_antigen", "bsa_total"]
d[cols].to_csv(OUT, index=False)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch_sabdab_vhh import update_counts  # noqa: E402
update_counts("results", protein_antigen=n_prot, analysed=len(d))

n_fw = int(((d.top == "Framework") | (d.second == "Framework")).sum())
print(f"{n_all} complexes -> {n_prot} protein/peptide antigen -> {len(d)} with "
      f"total BSA >= {MIN_TOTAL_BSA:.0f} A^2 -> {OUT}")
print("most-buried region:", d.top.value_counts().to_dict())
print(f"framework in top two: {n_fw} ({100 * n_fw / len(d):.0f}%)")
