"""STEP 8. Bootstrap stability of the indices and of the edges (500 resamples within subtype, one seed per resample so the result does not depend on the number of processes)."""
import sys
if __name__ == "__main__" and len(sys.argv) < 2: sys.exit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import sys, json, warnings; warnings.filterwarnings("ignore")
import os; os.environ.setdefault("OMP_NUM_THREADS", "1")
from fuzzy_tcga import *
from multiprocessing import Pool
R = load(); F, _ = complete(R); lab = F.Subtype.values; X0 = F[V].values; T, E = F.DSS_t.values.astype(float), F.DSS_e.values.astype(float)
STR = [np.where(lab == g)[0] for g in SUBS + ["NA"]]; iu, ju = np.triu_indices(7, 1)
def one(b):
    rng = np.random.default_rng([2026, b]); ix = np.concatenate([rng.choice(s, len(s)) for s in STR]); X = X0[ix]; g_ = lab[ix]
    M = pd.DataFrame(X).rank(pct=True).values; Z = (X - X.mean(0)) / X.std(0, ddof=1); lp = M @ cox(M, T[ix], E[ix]).params
    vals, d, sg, mus, cr = {}, [], [], [], []
    for g in SUBS:
        i = np.where(g_ == g)[0]; s, r, m, dg = build_graph(X[i], M[i]); c, A, _ = crisp(r)
        vals[g] = {"Mean z-profile": Z[i].mean(0).sum(), **c, **indices(s, m, dg), "Cox mean risk": lp[i].mean()}
        d.append(np.nanmean(E[ix][i])); sg.append(s); mus.append(m[iu, ju]); cr.append(A[iu, ju])
    A = pd.DataFrame(vals); return {k: rs(A.loc[k], d) for k in A.index}, A, sg, mus, cr
if __name__ == "__main__":
    OUT = sys.argv[1]
    try:
        with Pool(4) as p: Q = p.map(one, range(500), chunksize=10)
    except (OSError, EOFError): Q = [one(b) for b in range(500)]        # no parallel processes on this system: same numbers, only slower
    RS = pd.DataFrame([q[0] for q in Q]); vals = np.array([q[1].values for q in Q]); keys = list(Q[0][1].index)
    CV = pd.Series(np.median(100 * vals.std(0, ddof=1) / np.abs(vals.mean(0)), axis=1), keys)
    o = pd.DataFrame({"mean": RS.mean(), "lo": RS.quantile(.025), "hi": RS.quantile(.975), "share_pos": (RS > 0).mean(), "p_le0": (RS <= 0).mean(), "share1": (RS > 1 - 1e-9).mean(), "undefined": RS.isna().mean(), "CV": CV}).loc[keys]
    o.to_csv(f"{OUT}/bootstrap.csv"); RS.to_csv(f"{OUT}/bootstrap_rs.csv", index=False)
    sg, mu, cr = (np.array([q[k] for q in Q]) for k in (2, 3, 4)); w = lambda a: np.percentile(a, 97.5, 0) - np.percentile(a, 2.5, 0); pr = cr.mean(0) * 100
    np.savetxt(f"{OUT}/crisp_presence.csv", pr, delimiter=",")
    s = dict(sigma_width=float(np.median(w(sg))), mu_width=float(np.median(w(mu))), unstable=float(((pr >= 10) & (pr <= 90)).mean() * 100)); json.dump(s, open(f"{OUT}/boot.json", "w"))
    print(o.round(3).to_string()); print(s)
