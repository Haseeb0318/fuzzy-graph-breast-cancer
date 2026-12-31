"""STEP 9. Linear regression of cancer mortality on the indices, and paired bootstrap comparisons of the methods.
Uses the tables of steps 7 and 8 in OUTFOLDER/statistics."""
import sys
if len(sys.argv) < 2: sys.exit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import sys, json, itertools, warnings; warnings.filterwarnings("ignore")
from fuzzy_tcga import *
from scipy.stats import linregress, f as fdist
OUT = sys.argv[1]; R = load(); F, H = complete(R); N = len(F); M = H.values; X = F[V].values; res = {}
I = pd.read_csv(f"{OUT}/indices.csv", index_col=0)[SUBS]; ends = json.load(open(f"{OUT}/main.json"))["ends"]
Z = (X - X.mean(0)) / X.std(0, ddof=1); T = {k: I.loc[k] for k in FOUR + ["Order", "First Zagreb"]}; o = {}
for g in SUBS:
    i = np.where(F.Subtype == g)[0]; c, _, _ = crisp(build_graph(X[i], M[i])[1]); o[g] = {"Mean z-profile": Z[i].mean(0).sum(), "crisp Randić": c["crisp Randić"], "crisp edges": c["crisp edges"]}
for k, s in pd.DataFrame(o).iterrows(): T[k] = s
rows = []
for k, s in T.items():
    x = s[SUBS].values.astype(float); d = dict(Predictor=k)
    for e in ("crude", "KM60", "KM120"):
        y = np.array([ends[e][g] for g in SUBS]); L = linregress(x, y); r2 = L.rvalue ** 2; res_ = y - L.intercept - L.slope * x
        loo = [y[j] - np.polyval(np.polyfit(np.delete(x, j), np.delete(y, j), 1), x[j]) for j in range(5)]
        pr = list(itertools.combinations(range(5), 2)); conc = np.mean([(.5 if x[a] == x[b] else float((x[a] - x[b]) * (y[a] - y[b]) > 0)) for a, b in pr]) * 100
        d.update({f"r {e}": L.rvalue, f"R2 {e}": 100 * r2, f"a {e}": L.intercept, f"b {e}": L.slope, f"SE {e}": np.sqrt((res_ ** 2).sum() / 3), f"F {e}": r2 / (1 - r2) * 3, f"p {e}": L.pvalue, f"LOO {e}": np.mean(np.abs(loo)), f"MAE0 {e}": np.mean([abs(y[j] - np.delete(y, j).mean()) for j in range(5)]), f"conc {e}": conc})
    rows.append(d)
Q = pd.DataFrame(rows).set_index("Predictor"); Q.to_csv(f"{OUT}/regression.csv"); print(Q.round(3).T.to_string())
# paired bootstrap comparison at subtype level
RS = pd.read_csv(f"{OUT}/bootstrap_rs.csv"); D = []
for k in ["crisp Randić", "crisp edges", "weighted Randić", "Mean z-profile", "Order", "Cox mean risk"]:
    for f_ in ("Randić", "Harmonic"):
        z = RS[[f_, k]].dropna(); d = (z[f_] - z[k]).round(9); D.append(dict(Fuzzy=f_, Other=k, n=len(d), mean=d.mean(), lo=d.quantile(.025), hi=d.quantile(.975), better=100 * (d > 0).mean(), equal=100 * (d == 0).mean(), worse=100 * (d < 0).mean()))
D = pd.DataFrame(D); D.to_csv(f"{OUT}/paired_subtype.csv", index=False); print(D.round(3).to_string())
# patient level: held-out scores averaged over 20 repetitions, 1,000 bootstrap resamples of patients
arr = lambda c: F[c].values.astype(float); prof = lambda i: (lambda w: w / w.sum())(np.maximum(M[i].mean(0) - .5, 0)); sp = np.zeros(N); sc = {e: np.zeros(N) for e in ("OS", "DSS")}
for rep in range(20):
    fo = np.random.default_rng(100 + rep).permutation(N) % 5
    for k in range(5):
        tr, te = fo != k, fo == k; sp[te] += M[te] @ prof(np.where(tr & (F.OS_e == 1))[0]) / 20
        for e in sc: sc[e][te] += M[te] @ cox(M[tr], arr(e + "_t")[tr], arr(e + "_e")[tr]).params / 20
dg = build_graph(X, M)[3]; cd = crisp(build_graph(X, M)[1])[2]; rng = np.random.default_rng(11); ixs = [rng.integers(0, N, N) for _ in range(1000)]; P = []
for e in sc:
    S = {"Death profile (held out)": sp, "Cox regression (held out)": sc[e], "Sum of z-scores": Z.sum(1), "Sum of memberships": M.sum(1), "Fuzzy-degree weights": M @ dg, "Crisp-degree weights": M @ cd, "N stage alone": M[:, 6]}
    t, ev = arr(e + "_t"), arr(e + "_e"); B = np.array([[cindex(t[ix], ev[ix], s[ix]) for s in S.values()] for ix in ixs]) * 100
    for j, (k, s) in enumerate(S.items()):
        d = B[:, 0] - B[:, j]; P.append(dict(End=e, Score=k, C=100 * cindex(t, ev, s), lo=np.percentile(B[:, j], 2.5), hi=np.percentile(B[:, j], 97.5), diff=100 * (cindex(t, ev, sp) - cindex(t, ev, s)), dlo=np.percentile(d, 2.5), dhi=np.percentile(d, 97.5), p=min(1, 2 * min((d <= 0).mean(), (d >= 0).mean()))))
P = pd.DataFrame(P); P.to_csv(f"{OUT}/paired_patient.csv", index=False); print(P.round(3).to_string())
