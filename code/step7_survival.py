"""STEP 7. Mortality and survival: death rates of the subtypes, rank agreement of the indices with them, vertices left out,
comparison with other methods, death profile, Cox regression, held-out C-index and log-rank tests.
Called by run_pipeline.py; writes tables to OUTFOLDER/statistics."""
import sys
if len(sys.argv) < 2: sys.exit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import sys, json, warnings; warnings.filterwarnings("ignore")
from fuzzy_tcga import *
from scipy.stats import mannwhitneyu
OUT = sys.argv[1]; res = {}
R = load(); F, H = complete(R); N = len(F); X = F[V].values; M = H.values
arr = lambda c: F[c].values.astype(float)
grp = {"All": np.arange(N), **{g: np.where(F.Subtype == g)[0] for g in SUBS}}
res["data"] = dict(all=len(R), sex=R.Sex.value_counts().to_dict(), age=[R.Age.min(), R.Age.median(), R.Age.max()], missing=R[V].isna().sum().to_dict(), N=N,
   deaths=int(F.OS_e.sum()), dss=int(F.DSS_e.sum()), dss_unknown=int(F.DSS_e.isna().sum()), os_follow_median=float(F.OS_t.median()), alive_follow=float(F.OS_t[F.OS_e == 0].median()),
   groups={g: dict(n=len(i), dead=int(F.OS_e[i].sum()), dss=int(F.DSS_e[i].sum()), dss_known=int(F.DSS_e[i].notna().sum())) for g, i in {**grp, "NA": np.where(F.Subtype == "NA")[0]}.items()})
G = {g: build_graph(X[i], M[i]) for g, i in grp.items()}
sigT = pd.DataFrame({g: G[g][0] for g in G}, index=V); degT = pd.DataFrame({g: G[g][3] for g in G}, index=V)
iu, ju = np.triu_indices(7, 1); names = [f"{V[a]}|{V[b]}" for a, b in zip(iu, ju)]
muT = pd.DataFrame({g: G[g][2][iu, ju] for g in G}, index=names); rhoT = pd.DataFrame({g: G[g][1][iu, ju] for g in G}, index=names)
for n, t in dict(sigma=sigT, degree=degT, mu=muT, rho=rhoT).items(): t.to_csv(f"{OUT}/{n}.csv")
res["max_ratio"] = float(max((G[g][2] / np.minimum.outer(G[g][0], G[g][0])).max() for g in G))
res["alpha"] = {str(a): {g: int((muT[g] >= a).sum()) for g in G} for a in (0, .05, .1, .2)}
I = pd.DataFrame({g: indices(*[G[g][k] for k in (0, 2, 3)]) for g in G}); I.to_csv(f"{OUT}/indices.csv")
ends = {"crude": pd.Series({g: 100 * F.DSS_e[grp[g]].mean() for g in SUBS})}
for y in (60, 120): ends[f"KM{y}"] = pd.Series({g: 100 * (1 - km_at(arr("DSS_t")[grp[g]], arr("DSS_e")[grp[g]], y)) for g in SUBS})
ends["any crude"] = pd.Series({g: 100 * F.OS_e[grp[g]].mean() for g in SUBS}); ends["any KM60"] = pd.Series({g: 100 * (1 - km_at(arr("OS_t")[grp[g]], arr("OS_e")[grp[g]], 60)) for g in SUBS})
res["ends"] = {k: v.to_dict() for k, v in ends.items()}
rk = lambda s: " > ".join(SHORT[g] for g in s.astype(float).sort_values(ascending=False).index)
scr = []
for k in I.index:
    s = I.loc[k, SUBS]
    if s.isna().any(): scr.append(dict(Index=k, Ranking="not defined")); continue
    d = dict(Index=k, Ranking=rk(s)); 
    for e in ends: d[f"rs {e}"], d[f"p {e}"] = rs_exact(s, ends[e])
    scr.append(d)
S = pd.DataFrame(scr).set_index("Index"); S.to_csv(f"{OUT}/screen.csv")
cand = [k for k in INDICES if S.Ranking[k] != "not defined"]
# selection: over all 120 possible death orders, how often would >=1 (>=4) of the screened indices match perfectly?
hits = [sum(rs(I.loc[k, SUBS], np.array(q)) > 1 - 1e-9 for k in cand) for q in itertools.permutations(range(5))]
res["selection"] = dict(n_defined=len(cand), distinct=len({S.Ranking[k] for k in cand}), p_any=float(np.mean(np.array(hits) >= 1)), p_ge4=float(np.mean(np.array(hits) >= 4)), hits=sorted(hits)[-15:])
res["loglogrank_subtype"] = {e: logrank(arr(e + "_t")[F.Subtype != "NA"], arr(e + "_e")[F.Subtype != "NA"], F.Subtype[F.Subtype != "NA"].values) for e in ("OS", "DSS")}
# leave-one-vertex-out and variable sets, on the same patients
sens = {}
sets = {f"without {LAB[v]}": [i for i, w in enumerate(V) if w != v] for v in V}; sets["without T and N stage"] = [0, 1, 2, 3, 4]
for n, ks in sets.items():
    J = pd.DataFrame({g: indices(*[build_graph(X[grp[g]][:, ks], M[grp[g]][:, ks])[k] for k in (0, 2, 3)], FOUR) for g in SUBS})
    sens[n] = {k: [rs(J.loc[k], ends["crude"]), rk(J.loc[k])] for k in FOUR}
res["sens"] = sens
# methods at subtype level for three variable sets
def methods(F_, H_, vs):
    X_, M_ = F_[vs].values, H_.values; Z = (X_ - X_.mean(0)) / X_.std(0, ddof=1); b = cox(M_, F_.DSS_t.values.astype(float), F_.DSS_e.values.astype(float)).params; lp = M_ @ b; o = {}
    for g in SUBS:
        i = np.where(F_.Subtype == g)[0]; s, r, m, d = build_graph(X_[i], M_[i]); c, _, _ = crisp(r)
        o[g] = {"Mean z-profile": Z[i].mean(0).sum(), "Mean membership": s.sum(), **c, **{k: v for k, v in indices(s, m, d, FOUR).items() if k in FOUR}, "Cox mean risk": lp[i].mean()}
    return pd.DataFrame(o), pd.Series({g: F_.DSS_e[F_.Subtype == g].mean() for g in SUBS})
mt = {}
for n, vs in {"7": V, "5": ["Age", "Aneuploidy", "TMB", "T_stage", "N_stage"], "4": ["Age", "TMB", "T_stage", "N_stage"]}.items():
    F_, H_ = complete(R, vs); A, d = methods(F_, H_, vs); mt[n] = {"N": len(F_), **{k: rs(A.loc[k], d) for k in A.index}, "order": rk(d)}
res["methods"] = mt
# patient level
dead = np.where(F.OS_e == 1)[0]; alive = np.where(F.OS_e == 0)[0]; rng = np.random.default_rng(7)
bs = np.array([M[rng.choice(dead, len(dead))].mean(0) for _ in range(2000)])
prof = lambda i: (lambda w: w / w.sum())(np.maximum(M[i].mean(0) - .5, 0))
cz = {e: cox(M * 10, arr(e + "_t"), arr(e + "_e")) for e in ("OS", "DSS")}; cu = {e: [cox(M[:, [k]] * 10, arr(e + "_t"), arr(e + "_e")) for k in range(7)] for e in cz}
P = pd.DataFrame({"sig_dead": M[dead].mean(0), "lo": np.percentile(bs, 2.5, 0), "hi": np.percentile(bs, 97.5, 0), "sig_alive": M[alive].mean(0), "w": prof(dead),
    "mw_p": [mannwhitneyu(M[dead, k], M[alive, k]).pvalue for k in range(7)]}, index=V)
for e in cz:
    ci = np.exp(cz[e].conf_int()); P[f"HR_{e}"] = np.exp(cz[e].params); P[f"HRlo_{e}"], P[f"HRhi_{e}"], P[f"p_{e}"] = ci[:, 0], ci[:, 1], cz[e].pvalues
    P[f"uHR_{e}"] = [float(np.exp(c.params[0])) for c in cu[e]]; P[f"up_{e}"] = [float(c.pvalues[0]) for c in cu[e]]
P.to_csv(f"{OUT}/death_profile.csv")
gd, ga = build_graph(X[dead], M[dead]), build_graph(X[alive], M[alive]); res["TN_edge"] = dict(dead=float(gd[2][5, 6]), alive=float(ga[2][5, 6]))
def critic(Y): Z = (Y - Y.min(0)) / (Y.max(0) - Y.min(0)); c = Z.std(0, ddof=1) * (1 - np.corrcoef(Z.T)).sum(0); return c / c.sum()
def topsis(Y, w): Q = Y / np.sqrt((Y ** 2).sum(0)) * w; a = np.sqrt(((Q - Q.max(0)) ** 2).sum(1)); b = np.sqrt(((Q - Q.min(0)) ** 2).sum(1)); return b / (a + b)
Z = (X - X.mean(0)) / X.std(0, ddof=1); cd = crisp(G["All"][1])[2]; wc = critic(M); res["critic_w"] = dict(zip(V, wc)); res["degree_w"] = dict(zip(V, G["All"][3] / G["All"][3].sum()))
fix = {"Sum of z-scores": Z.sum(1), "Sum of memberships": M.sum(1), "Crisp-degree weights": M @ cd, "Fuzzy-degree weights": M @ G["All"][3], "TOPSIS, CRITIC weights": topsis(M, wc), "N stage alone": M[:, 6]}
ci = {k: {e: cindex(arr(e + "_t"), arr(e + "_e"), s) for e in cz} for k, s in fix.items()}
cv = {"Death profile (held out)": {"OS": [], "DSS": []}, "Cox regression (held out)": {"OS": [], "DSS": []}}; lr = {"OS": [], "DSS": []}; third = []
for rep in range(20):
    fo = np.random.default_rng(100 + rep).permutation(N) % 5; sp = np.zeros(N); sc = {e: np.zeros(N) for e in cz}
    for k in range(5):
        tr, te = fo != k, fo == k; w = prof(np.where(tr & (F.OS_e == 1))[0]); sp[te] = M[te] @ w
        for e in cz: sc[e][te] = M[te] @ cox(M[tr], arr(e + "_t")[tr], arr(e + "_e")[tr]).params
    q = pd.qcut(pd.Series(sp).rank(method="first"), 3, labels=False).values
    if rep == 0: F.assign(score=sp, third=q)[["OS_t", "OS_e", "DSS_t", "DSS_e", "third"]].to_csv(f"{OUT}/heldout.csv", index=False)
    third.append([[np.nanmean(arr(e + "_e")[q == j]) * 100 for j in range(3)] for e in cz])
    for e in cz:
        cv["Death profile (held out)"][e].append(cindex(arr(e + "_t"), arr(e + "_e"), sp)); cv["Cox regression (held out)"][e].append(cindex(arr(e + "_t"), arr(e + "_e"), sc[e])); lr[e].append(logrank(arr(e + "_t"), arr(e + "_e"), q))
for k in cv: ci[k] = {e: float(np.mean(cv[k][e])) for e in cz}; ci[k]["range"] = {e: [min(cv[k][e]), max(cv[k][e])] for e in cz}
res["cindex"] = ci; res["heldout"] = dict(sig={e: int((np.array(lr[e]) < .05).sum()) for e in lr}, first_p={e: lr[e][0] for e in lr}, thirds_first=third[0], thirds_mean=np.mean(third, 0).tolist())
s = M[alive] @ prof(dead); t, e = arr("PFS_t")[alive], arr("PFS_e")[alive]; f = cox(((s - s.mean()) / s.std())[:, None], t, e); hc = np.exp(f.conf_int()[0])
res["living"] = dict(n=len(alive), events=int(np.nansum(e)), C=cindex(t, e, s), HR=float(np.exp(f.params[0])), lo=float(hc[0]), hi=float(hc[1]), p=float(f.pvalues[0]))
res["dead_only"] = {}
Jd = pd.DataFrame({g: indices(*[build_graph(X[i], M[i])[k] for k in (0, 2, 3)], FOUR) for g in SUBS for i in [np.intersect1d(grp[g], dead)]})
for k in FOUR: res["dead_only"][k] = [rs(Jd.loc[k], ends["crude"]), rk(Jd.loc[k])]
Ja = pd.DataFrame({g: indices(*[build_graph(X[i], M[i])[k] for k in (0, 2, 3)], FOUR) for g in SUBS for i in [np.intersect1d(grp[g], alive)]})
res["alive_only"] = {k: [rs(Ja.loc[k], ends["crude"]), rk(Ja.loc[k])] for k in FOUR}
# published weighting (Kalathian et al. 2020; Islam & Pal): the arguments of F are sigma(v)d(v) and the edge label is not a factor
pub = {}
for g in SUBS:
    s_, _, m_, d_ = G[g]; a = s_ * d_; pub[g] = {k: float(INDICES[k](a[iu], a[ju]).sum() / 2) for k in FOUR}
pub = pd.DataFrame(pub); res["published"] = {k: [pub.loc[k].to_dict(), rs(pub.loc[k], ends["crude"]), rk(pub.loc[k])] for k in FOUR}
res["bound"] = {g: [float((G[g][0] ** 2).sum() / 2), float(I.loc["Randić", g] / ((G[g][0] ** 2).sum() / 2))] for g in G}
json.dump(res, open(f"{OUT}/main.json", "w"), indent=1, default=float, ensure_ascii=False)
print(json.dumps(res, indent=None, default=float, ensure_ascii=False)); print(I.round(3)); print(S.round(3).to_string()); print(P.round(3).to_string())
