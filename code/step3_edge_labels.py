"""STEP 3. Edge labels.
  rho(u,v) = Spearman correlation of u and v among the patients of the group
  mu(u,v)  = min(sigma(u), sigma(v)) * |rho(u,v)|      (so mu <= min sigma, as a fuzzy graph requires)
Reads step1 (data) and step2 (sigma), writes step3_edge_labels.xlsx.
Run:  python step3_edge_labels.py OUTFOLDER
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, edge_table, group_index, autofit


def main(folder):
    S, D, V, G = load_step1(folder)
    SIG = pd.read_excel(os.path.join(folder, "step2_vertex_labels.xlsx"), sheet_name="Sigma (vertex labels)", index_col=0)
    SIG.index = SIG.index.astype(str)
    E = []
    for g in ["All"] + G:
        e = edge_table(D[V], group_index(D, g), SIG.loc[g, V]); e.insert(0, "Group", g); E.append(e)
    E = pd.concat(E, ignore_index=True)
    assert (E.mu <= E.min_sigma + 1e-12).all()
    MU = E.pivot_table(index=["u", "v"], columns="Group", values="mu", sort=False)[["All"] + G]
    xl = os.path.join(folder, "step3_edge_labels.xlsx")
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        E.to_excel(w, sheet_name="Edges (all groups)", index=False)
        MU.to_excel(w, sheet_name="mu by group")
    autofit(xl)
    print(f"Step 3: {len(E)} edge labels ({len(V) * (len(V) - 1) // 2} pairs x {len(G) + 1} graphs)  ->  {xl}")


if __name__ == "__main__":
    main(sys.argv[1])
