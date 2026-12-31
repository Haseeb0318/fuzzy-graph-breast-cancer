"""Check: every number of steps 2 to 6 must equal the number used by the statistics of steps 7 to 9; stops if any differs."""
import sys
if len(sys.argv) < 2: sys.exit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import sys, json
from fuzzy_tcga import *
P = sys.argv[1] + "/"; R = P + "statistics"; G = ["All"] + SUBS
N = {"Diagnosis_Age": "Age", "Aneuploidy_Score": "Aneuploidy", "TMB_nonsynonymous": "TMB", "MSIsensor_Score": "MSIsensor", "Tumor_Break_Load": "BreakLoad", "T_stage": "T_stage", "N_stage": "N_stage"}
rd = lambda n: pd.read_csv(f"{R}/{n}.csv", index_col=0); same = []
def cmp(name, a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); assert a.shape == b.shape and (np.isnan(a) == np.isnan(b)).all(), name
    d = np.nanmax(np.abs(a - b)); assert d < 1e-9, (name, d); same.append(a.size); print(f"{name}: {a.size} values, largest difference {d:.1e}")
S = pd.read_excel(P + "step2_vertex_labels.xlsx", index_col=0).rename(columns=N); cmp("vertex labels", S.loc[G, V].T, rd("sigma").loc[V, G])
E = pd.read_excel(P + "step3_edge_labels.xlsx"); E["k"] = ["|".join(sorted((N[a], N[b]), key=V.index)) for a, b in zip(E.u, E.v)]
for c in ("rho", "mu"): T = E.pivot(index="k", columns="Group", values=c); q = rd(c); cmp({"rho": "correlations", "mu": "edge labels"}[c], T.loc[q.index, G], q[G])
D = pd.read_excel(P + "step5_degrees.xlsx", index_col=0).rename(columns=N); cmp("degrees", D.loc[G, V].T, rd("degree").loc[V, G])
I = pd.read_excel(P + "step6_indices.xlsx").set_index("Group").rename(columns={"Order O": "Order", "Size S": "Size", "Extended (symmetric division)": "Symmetric division (extended)"}); q = rd("indices"); cmp("indices", I.loc[G, q.index].T, q[G])
cmp("cancer death rates", I.loc[SUBS, "event rate %"], pd.Series(json.load(open(f"{R}/main.json"))["ends"]["crude"])[SUBS])
C = pd.read_excel(P + "step6_indices.xlsx", sheet_name="Same-sequence indices"); print("same-sequence indices of the pipeline:", sorted(C.iloc[:, 0].astype(str)))
print(f"All {sum(same)} values are the same.")
