"""STEP 6. Fuzzy topological indices, and (if an event column was given) the sequence check.
  TI(G) = sum over edges uv of sigma(u) sigma(v) mu(u,v) F(d(u), d(v))     for the four indices in fuzzy_core.INDICES
  Order O = sum sigma, Size S = sum mu (descriptive only).
Sequence check: the groups are ranked by event rate (e.g. cancer death %) and by each index; Spearman r_s with an
exact permutation p. "Same sequence" = the index orders the groups exactly as the event rate does (r_s = 1).
Reads step1, step2, step4, step5; writes step6_indices.xlsx and step6_sequence_check.png.
Run:  python step6_indices.py OUTFOLDER
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, all_indices, sp_exact, INDICES, FORMULA, SELECTION, group_index, autofit


def rank_str(s):
    return " > ".join(s.astype(float).sort_values(ascending=False).index)


def main(folder):
    S, D, V, G = load_step1(folder)
    SIG = pd.read_excel(os.path.join(folder, "step2_vertex_labels.xlsx"), sheet_name="Sigma (vertex labels)", index_col=0)
    SIG.index = SIG.index.astype(str)
    EA = pd.read_excel(os.path.join(folder, "step4_fuzzy_graphs.xlsx"), sheet_name="Edges (mu, CONN, type)"); EA["Group"] = EA.Group.astype(str)
    DEG = pd.read_excel(os.path.join(folder, "step5_degrees.xlsx"), sheet_name="Degrees", index_col=0); DEG.index = DEG.index.astype(str)
    GR = ["All"] + G
    IV = pd.DataFrame({g: all_indices(SIG.loc[g, V], EA[EA.Group == g].reset_index(drop=True), DEG.loc[g, V]) for g in GR}).T
    IV.insert(0, "n", SIG.loc[GR, "n"].astype(int))
    has_event = "Event" in D.columns and S.get("event column", "")
    if has_event:
        IV.insert(1, "event rate %", [100 * D.loc[group_index(D, g), "Event"].mean() for g in GR])
    FT = pd.DataFrame([{"Index": k, "Symbol": s, "Family": fam, "F(x, y)": FORMULA[k],
                        "Fuzzy form": f"Σ σ(u)σ(v)μ(uv)·F(d(u), d(v)) with F = {FORMULA[k]}"} for k, (s, f, fam) in INDICES.items()])
    xl = os.path.join(folder, "step6_indices.xlsx")
    SC = None
    if has_event and len(G) >= 3:
        ev = IV.loc[G, "event rate %"]; rows = []
        for k in ["Order O", "Size S"] + list(INDICES):
            s = IV.loc[G, k].astype(float); ok = s.notna().all()
            r, p = sp_exact(s, ev) if ok else (np.nan, np.nan)
            rows.append({"Index": k, "Family": "descriptive" if k in ("Order O", "Size S") else INDICES[k][2],
                         "Index ranking (high to low)": rank_str(s) if ok else "not defined", "Event ranking": rank_str(ev),
                         "r_s": r, "exact p (unadjusted)": p, "Same sequence": bool(ok and r > 0.999)})
        SC = pd.DataFrame(rows)
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        IV.rename_axis("Group").to_excel(w, sheet_name="Indices by group")
        IV.T.rename_axis("Index").to_excel(w, sheet_name="Indices (transposed)")
        FT.to_excel(w, sheet_name="Formulas", index=False)
        if SC is not None:
            SC.round(4).to_excel(w, sheet_name="Sequence check", index=False)
            SC[SC["Same sequence"] & (SC.Family != "descriptive")].round(4).to_excel(w, sheet_name="Same-sequence indices", index=False)
    autofit(xl)
    if SC is not None:
        from openpyxl import load_workbook
        from openpyxl.styles import Font, PatternFill
        wb = load_workbook(xl); ws = wb["Sequence check"]
        for row in ws.iter_rows(min_row=2):
            if row[6].value is True:
                for c in row: c.font = Font(bold=True); c.fill = PatternFill("solid", fgColor="D9F2EC")
        wb.save(xl)
        T = SC[SC.Family != "descriptive"].sort_values("r_s")
        fig, ax = plt.subplots(figsize=(7.5, 2.8))
        ax.barh(T.Index, T.r_s.fillna(0), color=np.where(T["Same sequence"], "#00a37a", "#9aa5b1"))
        ax.axvline(0, color="#333", lw=0.8); ax.set_xlim(-1.05, 1.05)
        ax.set_xlabel("Spearman r_s between index and event rate across groups")
        ax.set_title("Order of the groups by index and by event rate (green: same sequence, r_s = 1)", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False); fig.tight_layout()
        fig.savefig(os.path.join(folder, "step6_sequence_check.png"), dpi=150); plt.close(fig)
        m = SC[SC["Same sequence"] & (SC.Family != "descriptive")].Index.tolist()
        print(f"Step 6: event ranking {rank_str(IV.loc[G, 'event rate %'])}")
        print(f"        {len(m)} indices give the same sequence: {', '.join(m) if m else 'none'}")
        print(f"        {SELECTION}")
    print(f"Step 6: {len(INDICES)} indices for {len(GR)} graphs  ->  {xl}")


if __name__ == "__main__":
    main(sys.argv[1])
