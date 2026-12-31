"""STEP 11. Final results workbook and conclusion.
Collects the results of all steps into one file, FINAL_RESULTS.xlsx, whose first sheet "Conclusion" says in words
what the data gave: which columns became vertices, the fuzzy graph of each group, the event ranking of the groups,
and which indices give the same sequence. The same text is saved as CONCLUSION.txt.
Run:  python step11_report.py OUTFOLDER
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, INDICES, autofit


def rd(folder, f, sheet, **k):
    return pd.read_excel(os.path.join(folder, f), sheet_name=sheet, **k)


METHOD = {"Order": "Order O (sum of vertex labels)", "Mean membership": "Order O (sum of vertex labels)", "Mean z-profile": "Mean z-profile", "crisp edges": "Crisp network, number of edges",
          "crisp first Zagreb": "Crisp network, first Zagreb", "crisp Randić": "Crisp network, Randić", "weighted Randić": "|rho|-weighted network, Randić", "Cox mean risk": "Cox regression, mean risk"}
END = {"crude": "Cancer death, crude rate (%)", "KM60": "Cancer death, 5-year Kaplan-Meier (%)", "KM120": "Cancer death, 10-year Kaplan-Meier (%)",
       "any crude": "Any death, crude rate (%)", "any KM60": "Any death, 5-year Kaplan-Meier (%)"}
FOUR = ["Randić", "Harmonic", "Product-connectivity Gourava", "Modified second Zagreb"]


def statistics(folder):
    """Tables and conclusion lines of steps 7 to 9 (empty when these steps were not run)."""
    R = os.path.join(folder, "statistics")
    if not os.path.exists(os.path.join(R, "paired_patient.csv")): return {}, []
    r = json.load(open(os.path.join(R, "main.json"), encoding="utf-8")); b = json.load(open(os.path.join(R, "boot.json")))
    t = lambda n, **k: pd.read_csv(os.path.join(R, n + ".csv"), **{"index_col": 0, **k})
    T, L = {}, []; name = lambda k: METHOD.get(k, "Fuzzy " + k)
    g = pd.DataFrame(r["data"]["groups"]).T.rename(columns={"n": "Patients", "dead": "Deaths, any cause", "dss": "Cancer deaths", "dss_known": "Cancer status known"})
    T["Step7 Mortality"] = pd.concat([g, pd.DataFrame(r["ends"]).rename(columns=END)], axis=1).rename(index={"NA": "No subtype label"}).rename_axis("Group").reset_index()
    S = t("screen"); K = {"crude": "cancer death crude", "KM60": "cancer death 5-year", "KM120": "cancer death 10-year", "any crude": "any death crude", "any KM60": "any death 5-year"}
    T["Step7 Rank agreement"] = S.rename(columns={f"{a} {k}": f"{'r_s' if a == 'rs' else 'exact p'}, {v}" for k, v in K.items() for a in ("rs", "p")}).reset_index()
    T["Step7 Vertices left out"] = pd.DataFrame([{"Vertices": k, **{f"r_s {q}": v[q][0] for q in v}} for k, v in r["sens"].items()])
    m = r["methods"]; T["Step7 Methods compared"] = pd.DataFrame([{"Method": name(k), **{f"r_s, {n} variables (N = {m[n]['N']})": m[n][k] for n in m}} for k in m["7"] if k not in ("N", "order")])
    P = t("death_profile"); T["Step7 Cox regression"] = pd.DataFrame({"Vertex": P.index, "sigma deceased": P.sig_dead.values, "95% low": P.lo.values, "95% high": P.hi.values, "sigma living": P.sig_alive.values, "death profile weight": P.w.values,
        **{f"{c}, {l}": P[f"{k}_{e}"].values for e, l in (("OS", "any death"), ("DSS", "cancer death")) for k, c in (("HR", "HR per 0.1"), ("HRlo", "HR 95% low"), ("HRhi", "HR 95% high"), ("p", "p"))}})
    c = r["cindex"]; T["Step7 C-index"] = pd.DataFrame([{"Score": k, "Any death": v["OS"], "Cancer death": v["DSS"]} for k, v in c.items()])
    h = r["heldout"]["thirds_mean"]; T["Step7 Risk thirds"] = pd.DataFrame({"Held-out death profile": ["lowest third", "middle third", "highest third"], "Any death (%)": h[0], "Cancer death (%)": h[1]})
    B = t("bootstrap"); T["Step8 Bootstrap"] = pd.DataFrame({"Method": [name(k) for k in B.index], "mean r_s": B["mean"].values, "95% low": B.lo.values, "95% high": B.hi.values, "r_s > 0 (%)": 100 * B.share_pos.values, "r_s <= 0 (%)": 100 * B.p_le0.values, "r_s = 1 (%)": 100 * B.share1.values, "CV of the index (%)": B.CV.values})
    T["Step8 Stability of edges"] = pd.DataFrame({"Quantity": ["Median width of the 95% interval, vertex labels sigma", "Median width of the 95% interval, edge labels mu", "Crisp edges (|rho| >= 0.2) present in 10% to 90% of the resamples (%)"], "Value": [b["sigma_width"], b["mu_width"], b["unstable"]]})
    Q = t("regression"); rows = []
    for k in Q.index:
        for e, l in list(END.items())[:3]: rows.append({"Predictor": name(k), "Outcome": l, **{n: Q.loc[k, f"{q} {e}"] for q, n in (("a", "intercept a"), ("b", "slope b"), ("r", "r"), ("R2", "R2 (%)"), ("SE", "SE"), ("F", "F(1,3)"), ("p", "p"), ("LOO", "leave-one-out error"), ("MAE0", "error of the mean alone"), ("conc", "pairs in the right order (%)"))}})
    T["Step9 Regression"] = pd.DataFrame(rows)
    D = t("paired_subtype", index_col=None); D["Fuzzy"], D["Other"] = D.Fuzzy.map(name), D.Other.map(name)
    T["Step9 Methods paired"] = D.rename(columns={"Fuzzy": "Fuzzy index", "Other": "Compared with", "n": "resamples", "mean": "mean difference in r_s", "lo": "95% low", "hi": "95% high", "better": "fuzzy better (%)", "equal": "equal (%)", "worse": "fuzzy worse (%)"})
    PP = t("paired_patient", index_col=None); PP["End"] = PP.End.map({"OS": "Any death", "DSS": "Cancer death"})
    T["Step9 Patient scores"] = PP.rename(columns={"End": "Outcome", "C": "pairs ordered correctly (%)", "lo": "95% low", "hi": "95% high", "diff": "death profile minus score", "dlo": "difference 95% low", "dhi": "difference 95% high"})
    s = r["selection"]; f4 = lambda q, c_, d=1: f"{q.loc[FOUR, c_].min():.{d}f} to {q.loc[FOUR, c_].max():.{d}f}"
    L += ["8. MORTALITY AND SURVIVAL", "   Cancer death rate at 5 years (Kaplan-Meier): " + ", ".join(f"{k} {v:.1f}%" for k, v in r["ends"]["KM60"].items()),
          f"   Log-rank test between the groups: cancer death p = {r['loglogrank_subtype']['DSS']:.3f}, any death p = {r['loglogrank_subtype']['OS']:.3f}",
          f"   Chance that at least one of the {s['n_defined']} defined indices matches a random death order exactly: {s['p_any']:.3f}",
          f"   Rank agreement of the {len(FOUR)} indices ({', '.join(FOUR)}): crude cancer death {f4(S, 'rs crude')}, 5-year {f4(S, 'rs KM60')}, 10-year {f4(S, 'rs KM120')}, any death {f4(S, 'rs any crude')}",
          f"   C-index for cancer death: held-out death profile {c['Death profile (held out)']['DSS']:.3f}, held-out Cox regression {c['Cox regression (held out)']['DSS']:.3f}, sum of z-scores {c['Sum of z-scores']['DSS']:.3f}", "",
          "9. BOOTSTRAP (500 resamples)", "   r_s > 0 in: " + ", ".join(f"{name(k)} {100 * B.share_pos[k]:.0f}%" for k in ("Randić", "Mean z-profile", "Cox mean risk", "crisp Randić")),
          f"   Crisp edges that appear and disappear (10% to 90% of the resamples): {b['unstable']:.0f}%", "",
          "10. LINEAR REGRESSION of the mortality on the four indices (5 subtypes)", f"   Explained variation R2: crude cancer death rate {f4(Q, 'R2 crude')}%, 5-year {f4(Q, 'R2 KM60')}%, 10-year {f4(Q, 'R2 KM120')}%",
          f"   Error when a subtype is predicted from the other four: {f4(Q, 'LOO crude')} percentage points, against {Q['MAE0 crude'].iloc[0]:.1f} for the mean alone"]
    return T, L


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
    ST, SL = statistics(folder)
    if SL: L += [""] + SL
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
        for n, t in ST.items(): t.to_excel(w, sheet_name=n, index=False)
    autofit(xl)
    from openpyxl import load_workbook
    from openpyxl.drawing.image import Image as XLImage
    from openpyxl.styles import Font, PatternFill
    wb = load_workbook(xl)
    ws = wb["Conclusion"]; ws.column_dimensions["A"].width = 130; ws.freeze_panes = None
    for row in ws.iter_rows(min_row=2):
        t = str(row[0].value or "")
        if t.split(".")[0].isdigit() or t.startswith("INPUT"): row[0].font = Font(bold=True)
        if t.strip().startswith("*"): row[0].font = Font(bold=True, color="00704F")
    if "Step6 Sequence check" in wb.sheetnames:
        ws = wb["Step6 Sequence check"]
        for row in ws.iter_rows(min_row=2):
            if row[6].value is True:
                for c in row: c.font = Font(bold=True); c.fill = PatternFill("solid", fgColor="D9F2EC")
    figs = [("Fuzzy graphs (figure)", "step4_fuzzy_graphs.png"), ("Sequence check (figure)", "step6_sequence_check.png")]
    if ST: figs += [(f"{n} (figure)", f"figures/{p}.png") for n, p in [("Labels and degrees", "labels_degrees"), ("Index agreement", "index_agreement"), ("Death profile", "death_profile"), ("Survival", "heldout_survival"),
                    ("Regression", "regression"), ("Bootstrap", "bootstrap"), ("Edge stability", "edge_stability"), ("Patient scores", "patient_comparison")]]
    for name, png in figs:
        f = os.path.join(folder, png)
        if os.path.exists(f):
            ws = wb.create_sheet(name); img = XLImage(f); img.width, img.height = img.width * 0.55, img.height * 0.55; ws.add_image(img, "A1")
    wb.save(xl)
    print(text)
    print(f"\nStep 11: everything in one file  ->  {xl}")


if __name__ == "__main__":
    main(sys.argv[1])
