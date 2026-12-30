"""STEP 5. Degrees.
  d(v) = sum over the other vertices u of mu(u,v).   Check: sum of all degrees = 2 x size S.
Reads step4, writes step5_degrees.xlsx.
Run:  python step5_degrees.py OUTFOLDER
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, degrees, autofit


def main(folder):
    S, D, V, G = load_step1(folder)
    EA = pd.read_excel(os.path.join(folder, "step4_fuzzy_graphs.xlsx"), sheet_name="Edges (mu, CONN, type)")
    EA["Group"] = EA.Group.astype(str)
    rows = {}
    for g in ["All"] + G:
        E = EA[EA.Group == g]; d = degrees(V, E)
        assert abs(d.sum() - 2 * E.mu.sum()) < 1e-9
        rows[g] = d
    DEG = pd.DataFrame(rows).T.rename_axis("Group")
    DEG["sum of degrees"] = DEG[V].sum(axis=1); DEG["2 x size S"] = [2 * EA[EA.Group == g].mu.sum() for g in DEG.index]
    long = DEG[V].stack().rename("degree").reset_index().rename(columns={"level_1": "Vertex"})
    xl = os.path.join(folder, "step5_degrees.xlsx")
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        DEG.to_excel(w, sheet_name="Degrees")
        long.to_excel(w, sheet_name="Degrees (long)", index=False)
    autofit(xl)
    print(f"Step 5: degrees of {len(V)} vertices in {len(DEG)} graphs  ->  {xl}")


if __name__ == "__main__":
    main(sys.argv[1])
