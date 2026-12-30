"""STEP 7. Final results workbook and conclusion.
Collects the results of steps 1 to 6 into one file, FINAL_RESULTS.xlsx, whose first sheet "Conclusion" says in words
what the data gave: which columns became vertices, the fuzzy graph of each group, the event ranking of the groups,
and which indices give the same sequence. The same text is saved as CONCLUSION.txt.
Run:  python step7_report.py OUTFOLDER
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, INDICES, autofit


def rd(folder, f, sheet, **k):
    return pd.read_excel(os.path.join(folder, f), sheet_name=sheet, **k)


def main(folder):
    S, D, V, G = load_step1(folder)
    A = rd(folder, "step1_columns.xlsx", "All columns"); VT = rd(folder, "step1_columns.xlsx", "Vertices")
    SIG = rd(folder, "step2_vertex_labels.xlsx", "Sigma (vertex labels)", index_col=0)
    E = rd(folder, "step4_fuzzy_graphs.xlsx", "Edges (mu, CONN, type)")
    DEG = rd(folder, "step5_degrees.xlsx", "Degrees", index_col=0)
    IV = rd(folder, "step6_indices.xlsx", "Indices by group", index_col=0); IV.index = IV.index.astype(str)
    xs = pd.ExcelFile(os.path.join(folder, "step6_indices.xlsx"))
    SC = rd(folder, "step6_indices.xlsx", "Sequence check") if "Sequence check" in xs.sheet_names else None

    L = []
    L.append(f"INPUT: {S['input']}  ({S['patients (all rows)']} rows, {len(A)} columns)")
    L.append(f"Patients with all vertex values: {S['patients (complete)']}")
    L.append("")
    L.append(f"1. COLUMNS. {len(V)} columns became the vertices of the fuzzy graph:")
    for r in VT.itertuples():
        L.append(f"     {r.Vertex:<22} <- {r._2}  ({r.Encoding}, {r._4}% missing)")
    cnt = A.Decision.value_counts()
    L.append("   Other columns: " + ", ".join(f"{k} {v}" for k, v in cnt.items() if k != "VERTEX") + "  (reasons in sheet 'Step1 All columns')")
    L.append("")
    L.append(f"2. GROUPS. One fuzzy graph for all patients and one for each group of '{S['group column'] or '-'}': "
             + ", ".join(f"{g} (n={int(SIG.loc[g, 'n'])})" for g in SIG.index))
    L.append("")
    L.append("3. VERTEX LABELS sigma (mean percentile membership; above 0.5 = higher than the cohort):")
    for g in G:
        hi = SIG.loc[g, V].astype(float).sort_values(ascending=False)
        L.append(f"     {g:<12} highest: {hi.index[0]} ({hi.iloc[0]:.3f}), lowest: {hi.index[-1]} ({hi.iloc[-1]:.3f})")
    L.append("")
    L.append("4. EDGE LABELS mu = min sigma x |Spearman rho|. Strongest edge in each graph:")
    for g in ["All"] + G:
        e = E[E.Group.astype(str) == g].sort_values("mu", ascending=False).iloc[0]
        L.append(f"     {g:<12} {e.u} - {e.v}  (mu = {e.mu:.3f}, rho = {e.rho:.3f})")
    L.append("   Check mu <= min sigma for every edge: " + ("passed" if E["mu <= min sigma"].all() else "FAILED"))
    L.append("")
    L.append("5. DEGREES d(v) = sum of mu. Vertex with the highest degree (hub):")
    for g in ["All"] + G:
        d = DEG.loc[g, V].astype(float)
        L.append(f"     {g:<12} {d.idxmax()} (d = {d.max():.3f})")
    L.append("")
    L.append(f"6. INDICES. {len(INDICES)} fuzzy degree-based indices computed for every graph (sheet 'Step6 Indices').")
    L.append("")
    if SC is not None:
        same = SC[(SC["Same sequence"] == True) & (SC.Family != "descriptive")]
        near = SC[(SC["Same sequence"] != True) & (SC.Family != "descriptive") & (SC.r_s >= 0.9)]
        L.append("7. CONCLUSION (sequence check)")
        L.append(f"   Event column: '{S['event column']}'" + (f", event = {S['event positive']}" if S['event positive'] else ""))
        L.append(f"   Groups ranked by event rate (high to low): {SC.iloc[0]['Event ranking']}")
        L.append("     " + ", ".join(f"{g} {IV.loc[g, 'event rate %']:.1f}%" for g in G))
        if len(same):
            L.append(f"   {len(same)} of {len(INDICES)} indices order the groups EXACTLY as the event rate (r_s = 1, exact p = {same['exact p'].iloc[0]:.3f}):")
            for _, r in same.iterrows():
                L.append(f"     * {r['Index']} ({r['Family']} family)")
            fam = same.Family.value_counts()
            L.append(f"   Most of them are {fam.index[0]}-type indices.")
            L.append("   So the graph built only from the clinical/genomic columns (without using the outcome) ranks the groups")
            L.append("   in the same order as their observed event rate when measured by these indices.")
        else:
            L.append("   No index orders the groups exactly as the event rate.")
        if len(near):
            L.append("   Close (r_s >= 0.9, one swap): " + ", ".join(f"{r['Index']} ({r['r_s']:.2f})" for _, r in near.iterrows()))
        L.append(f"   Note: with {len(G)} groups, one index matches (or exactly reverses) the order by chance with the exact p shown above;")
        L.append("   when many indices are screened, confirm on a second cohort or with the bootstrap before calling an index reliable.")
    else:
        L.append("7. CONCLUSION: no outcome column (or fewer than 3 groups), so the sequence check was not run.")
    text = "\n".join(L)
    open(os.path.join(folder, "CONCLUSION.txt"), "w", encoding="utf-8").write(text)

    xl = os.path.join(folder, "FINAL_RESULTS.xlsx")
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        pd.DataFrame({"Conclusion": L}).to_excel(w, sheet_name="Conclusion", index=False)
        if SC is not None:
            SC.to_excel(w, sheet_name="Step6 Sequence check", index=False)
        IV.rename_axis("Group").to_excel(w, sheet_name="Step6 Indices")
        rd(folder, "step6_indices.xlsx", "Formulas").to_excel(w, sheet_name="Step6 Formulas", index=False)
        A.to_excel(w, sheet_name="Step1 All columns", index=False)
        VT.to_excel(w, sheet_name="Step1 Vertices", index=False)
        SIG.rename_axis("Group").to_excel(w, sheet_name="Step2 Sigma")
        rd(folder, "step2_vertex_labels.xlsx", "Worked example").to_excel(w, sheet_name="Step2 Worked example", index=False)
        rd(folder, "step3_edge_labels.xlsx", "mu by group").to_excel(w, sheet_name="Step3 mu by group", index=False)
        E.to_excel(w, sheet_name="Step4 Edges", index=False)
        DEG.rename_axis("Group").to_excel(w, sheet_name="Step5 Degrees")
    autofit(xl)
    from openpyxl import load_workbook
    from openpyxl.drawing.image import Image as XLImage
    from openpyxl.styles import Font, PatternFill
    wb = load_workbook(xl)
    ws = wb["Conclusion"]; ws.column_dimensions["A"].width = 130; ws.freeze_panes = None
    for row in ws.iter_rows(min_row=2):
        t = str(row[0].value or "")
        if t[:2] in ("1.", "2.", "3.", "4.", "5.", "6.", "7.") or t.startswith("INPUT"): row[0].font = Font(bold=True)
        if t.strip().startswith("*"): row[0].font = Font(bold=True, color="00704F")
    if "Step6 Sequence check" in wb.sheetnames:
        ws = wb["Step6 Sequence check"]
        for row in ws.iter_rows(min_row=2):
            if row[6].value is True:
                for c in row: c.font = Font(bold=True); c.fill = PatternFill("solid", fgColor="D9F2EC")
    for name, png in [("Fuzzy graphs (figure)", "step4_fuzzy_graphs.png"), ("Sequence check (figure)", "step6_sequence_check.png")]:
        f = os.path.join(folder, png)
        if os.path.exists(f):
            ws = wb.create_sheet(name); img = XLImage(f); img.width, img.height = img.width * 0.55, img.height * 0.55; ws.add_image(img, "A1")
    wb.save(xl)
    print(text)
    print(f"\nStep 7: everything in one file  ->  {xl}")


if __name__ == "__main__":
    main(sys.argv[1])
