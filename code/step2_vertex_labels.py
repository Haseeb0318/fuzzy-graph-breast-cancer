"""STEP 2. Vertex labels.
  h_i(v)   = mid-rank percentile of patient i on vertex v over the whole cohort:  h = (L + (E + 1) / 2) / N,
             L = patients with a smaller value, E = patients with the same value, N = all complete patients.
  sigma(v) = mean of h_i(v) over the patients of a group  (one value per group and vertex).
Reads step1_columns.xlsx, writes step2_vertex_labels.xlsx.
Run:  python step2_vertex_labels.py OUTFOLDER
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, memberships, sigma, group_index, autofit


def main(folder):
    S, D, V, G = load_step1(folder)
    H = memberships(D[V])
    SIG = pd.DataFrame({g: sigma(H, group_index(D, g)) for g in ["All"] + G}).T
    SIG.insert(0, "n", [len(group_index(D, g)) for g in SIG.index])
    # worked example for the first patient, so the formula can be checked by hand
    N = len(D); rows = []
    for v in V:
        x = D[v]; x0 = x.iloc[0]; L = int((x < x0).sum()); E = int((x == x0).sum())
        rows.append({"Vertex": v, "value of patient 1": x0, "L (smaller)": L, "E (equal)": E, "N": N,
                     "h = (L + (E+1)/2) / N": (L + (E + 1) / 2) / N, "h from table": H[v].iloc[0]})
    W = pd.DataFrame(rows)
    assert np.allclose(W.iloc[:, 5], W.iloc[:, 6])
    out = pd.concat([D[["ID", "Group"]], H.add_prefix("h_")], axis=1)
    xl = os.path.join(folder, "step2_vertex_labels.xlsx")
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        SIG.rename_axis("Group").to_excel(w, sheet_name="Sigma (vertex labels)")
        out.to_excel(w, sheet_name="Membership h", index=False)
        W.to_excel(w, sheet_name="Worked example", index=False)
    autofit(xl)
    print(f"Step 2: sigma for {len(SIG)} graphs (All + {len(G)} groups) x {len(V)} vertices  ->  {xl}")


if __name__ == "__main__":
    main(sys.argv[1])
