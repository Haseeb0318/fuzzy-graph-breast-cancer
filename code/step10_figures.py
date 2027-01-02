"""STEP 10. Figures of all results, as PNG and EPS, in OUTFOLDER/figures."""
import sys
if len(sys.argv) < 2: sys.exit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import sys, json
from fuzzy_tcga import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
RES, FIG = sys.argv[1:3]
FLAT = {"orientation": "horizontal"} if tuple(int(x) for x in matplotlib.__version__.split(".")[:2]) >= (3, 10) else {"vert": False}      # the name changed in matplotlib 3.10
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix", "ps.fonttype": 42, "font.size": 9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#555555", "axes.linewidth": .7, "xtick.color": "#333333", "ytick.color": "#333333"})
BL, OR, INK, GR_, LG = "#1f5fa8", "#d9622b", "#1a1a1a", "#6b6b6b", "#dddddd"
def save(f, n): f.savefig(f"{FIG}/{n}.eps", format="eps", bbox_inches="tight", pad_inches=.03); f.savefig(f"{FIG}/{n}.png", dpi=200, bbox_inches="tight", pad_inches=.03); plt.close(f)
sig, deg, mu = (pd.read_csv(f"{RES}/{n}.csv", index_col=0) for n in ("sigma", "degree", "mu")); GR = ["All"] + SUBS
D0 = json.load(open(f"{RES}/main.json"))["data"]; n1, nd = D0["N"], D0["deaths"]
f, ax = plt.subplots(1, 2, figsize=(6.9, 2.9)); from matplotlib.colors import LinearSegmentedColormap as LC
for a, T, t, c in [(ax[0], sig, r"Vertex label $\sigma(v;S)$", LC.from_list("o", ["#fff6f0", OR])), (ax[1], deg, r"Vertex degree $d(v;S)$", LC.from_list("b", ["#f3f7fc", "#5b8fcb"]))]:
    A = T[GR].values; lo, hi = A.min(), A.max()
    for i in range(7):
        for j in range(6): a.add_patch(plt.Rectangle((j, 6 - i), 1, 1, fc=c((A[i, j] - lo) / (hi - lo)), ec="white", lw=1.2)); a.text(j + .5, 6.5 - i, f"{A[i, j]:.2f}", ha="center", va="center", fontsize=8.5)
    a.set_xlim(0, 6); a.set_ylim(0, 7); a.set_xticks(np.arange(6) + .5); a.set_xticklabels(["All", "Luminal\nA", "Luminal\nB", "HER2-\nenriched", "Basal-\nlike", "Normal-\nlike"], fontsize=7.6); a.set_yticks(np.arange(7)[::-1] + .5); a.set_yticklabels([LAB[v] for v in V] if a is ax[0] else [])
    a.tick_params(length=0); a.set_title(t, fontsize=10)
    for s in a.spines.values(): s.set_visible(False)
f.subplots_adjust(wspace=.06); save(f, "labels_degrees")
B = pd.read_csv(f"{RES}/bootstrap.csv", index_col=0); SC = pd.read_csv(f"{RES}/screen.csv", index_col=0)
f, a = plt.subplots(figsize=(5.6, 2.1)); K = FOUR[::-1]
for i, k in enumerate(K):
    r = B.loc[k]; a.plot([r.lo, r.hi], [i, i], color="#8fb0d8", lw=2.2); a.plot(r["mean"], i, "o", color=BL, ms=6); a.plot(SC.loc[k, "rs crude"], i, "D", mfc="white", mec=INK, ms=6, mew=1.2, clip_on=False, zorder=5)
    a.text(1.14, i, f"{r.p_le0:.3f}", va="center", fontsize=8.5)
a.text(1.14, 3.55, r"share $r_s\leq 0$", fontsize=8.5, va="bottom", ha="center"); a.set_yticks(range(4)); a.set_yticklabels(K); a.axvline(0, color=GR_, lw=.8); a.set_xlim(-.6, 1.05); a.set_ylim(-.5, 3.5); a.set_xlabel(r"Rank agreement $r_s$ with the cancer death ranking")
a.legend(handles=[Line2D([], [], marker="D", ls="", mfc="white", mec=INK, label="Observed"), Line2D([], [], marker="o", color="#8fb0d8", mfc=BL, mec=BL, label="Bootstrap mean, 95% interval")], frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(-.02, 1), ncol=2); save(f, "index_agreement")
P = pd.read_csv(f"{RES}/death_profile.csv", index_col=0); f, a = plt.subplots(figsize=(5.4, 2.7)); y = np.arange(7)[::-1]
a.hlines(y, P.lo, P.hi, color="#efb497", lw=2.4); a.plot(P.sig_dead, y, "o", color=OR, ms=6, label=f"Deceased (n = {nd}), 95% interval"); a.plot(P.sig_alive, y, "D", color=BL, ms=5, label=f"Living (n = {n1 - nd})")
a.axvline(.5, color=GR_, lw=.8, ls="--"); a.set_yticks(y); a.set_yticklabels([LAB[v] for v in V]); a.set_xlim(.43, .67); a.set_xlabel(r"Vertex label $\sigma(v)$")
for v, q in zip(V, y): a.text(.665, q, f"{P.w[v]:.2f}", va="center", ha="right", fontsize=8.5)
a.text(.665, 6.6, r"weight $w(v)$", ha="right", va="bottom", fontsize=8.5); a.legend(frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(-.02, 1), ncol=2, columnspacing=1); save(f, "death_profile")
H = pd.read_csv(f"{RES}/heldout.csv"); f, ax = plt.subplots(1, 2, figsize=(6.9, 2.8), sharey=True)
for a, e, t in [(ax[0], "OS", "Death from any cause"), (ax[1], "DSS", "Cancer death")]:
    for j, (c, l, nm) in enumerate(zip([BL, "#777777", OR], ["-", "--", "-"], ["lowest", "middle", "highest"])):
        h = H[H.third == j]; h = h[h[e + "_t"].notna() & h[e + "_e"].notna()]; x, q = km(h[e + "_t"] / 12, h[e + "_e"]); a.step(x, q, where="post", color=c, ls=l, lw=1.5, label=f"{nm} third: {int(h[e + '_e'].sum())}/{len(h)} deaths")
    a.set_xlim(0, 10); a.set_ylim(.4, 1.01); a.set_title(t, fontsize=10); a.set_xlabel("Years since diagnosis"); a.legend(frameon=False, fontsize=8, loc="lower left"); a.grid(axis="y", color=LG, lw=.5)
ax[0].set_ylabel("Survival probability"); f.subplots_adjust(wspace=.08); save(f, "heldout_survival")
RS = pd.read_csv(f"{RES}/bootstrap_rs.csv"); M = ["Mean z-profile", "crisp Randić", "weighted Randić", "Randić", "Harmonic", "Cox mean risk"][::-1]; L = dict(zip(M, ["Cox regression", "Fuzzy harmonic", "Fuzzy Randić", r"$|\rho|$-weighted Randić", "Crisp Randić", "Mean z-profile"]))
f, a = plt.subplots(figsize=(5.4, 2.6)); b = a.boxplot([RS[m].dropna().round(9) for m in M], **FLAT, widths=.55, showfliers=False, patch_artist=True, medianprops=dict(color=INK, lw=1.3))
for bx, m in zip(b["boxes"], M): bx.set(facecolor="#f5c3a9" if m in FOUR else "#c9d9ec", edgecolor="#555555", linewidth=.8)
for i, m in enumerate(M): a.text(1.2, i + 1, f"{100 * B.share_pos[m]:.0f}%", va="center", ha="center", fontsize=8.5)
a.text(1.2, 6.6, r"$r_s>0$", ha="center", va="bottom", fontsize=8.5); a.set_yticklabels([L[m] for m in M]); a.axvline(0, color=GR_, lw=.8); a.set_xlim(-1.05, 1.08); a.set_xlabel(r"$r_s$ over 500 bootstrap resamples"); save(f, "bootstrap")
pr = np.loadtxt(f"{RES}/crisp_presence.csv", delimiter=",").ravel(); f, a = plt.subplots(figsize=(4.4, 2.4)); a.axvspan(10, 90, color="#efefef", zorder=0); a.hist(pr, bins=np.arange(0, 101, 10), color="#7fa5d3", ec="white"); a.set_xlabel("Resamples in which the crisp edge is present (%)"); a.set_ylabel("Number of edges"); a.set_xlim(0, 100); save(f, "edge_stability")

# regression and patient-level comparison
Q = pd.read_csv(f"{RES}/regression.csv", index_col=0); I = pd.read_csv(f"{RES}/indices.csv", index_col=0); E = pd.Series(json.load(open(f"{RES}/main.json"))["ends"]["crude"])
f, ax = plt.subplots(2, 2, figsize=(6.6, 4.9), sharey=True)
for a, k in zip(ax.flat, FOUR):
    x = I.loc[k, SUBS].astype(float); q = Q.loc[k]; r = x.max() - x.min(); g = np.array([x.min() - .1 * r, x.max() + .1 * r]); a.plot(g, q["a crude"] + q["b crude"] * g, color=BL, lw=1.4, zorder=1); a.plot(x, E[SUBS], "o", color=OR, ms=6.5, zorder=2)
    for s in SUBS:
        up = E[s] >= q["a crude"] + q["b crude"] * x[s]
        if s == "Basal": a.annotate("Basal-like", (x[s], E[s]), xytext=(7, 0), textcoords="offset points", ha="left", va="center", fontsize=8.5); continue
        a.annotate(NAME[s], (x[s], E[s]), xytext=(-6 if up else 6, 3 if up else -4), textcoords="offset points", ha="right" if up else "left", va="bottom" if up else "top", fontsize=8.5)
    a.set_title(k, fontsize=10); a.set_xlim(x.min() - .22 * r, x.max() + .38 * r); a.set_ylim(1, 13); a.text(.96, .06, f"$R^2$ = {q['R2 crude']:.1f}%,  $p$ = {q['p crude']:.3f}", transform=a.transAxes, va="bottom", ha="right", fontsize=8.5); a.grid(axis="y", color=LG, lw=.5); a.set_axisbelow(True)
for a in ax[:, 0]: a.set_ylabel("Crude cancer death rate (%)")
for a in ax[1]: a.set_xlabel("Index value")
f.subplots_adjust(wspace=.08, hspace=.36); save(f, "regression")
P2 = pd.read_csv(f"{RES}/paired_patient.csv"); K = ["Sum of z-scores", "Death profile (held out)", "Cox regression (held out)", "Sum of memberships", "N stage alone", "Fuzzy-degree weights", "Crisp-degree weights"]
f, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True); y = np.arange(7)[::-1]
for a, e, t in [(ax[0], "OS", "Death from any cause"), (ax[1], "DSS", "Cancer death")]:
    q = P2[P2.End == e].set_index("Score").loc[K]; cl = [OR if "profile" in k else BL for k in K]; a.hlines(y, q.lo, q.hi, color=["#efb497" if "profile" in k else "#8fb0d8" for k in K], lw=2.4); a.scatter(q.C, y, c=cl, s=34, zorder=3)
    for v, z in zip(q.C, y): a.text(86.5, z, f"{v:.1f}", va="center", ha="right", fontsize=8.5)
    a.axvline(50, color=GR_, lw=.8, ls="--"); a.set_xlim(48, 87); a.set_title(t, fontsize=10); a.set_xlabel("Patient pairs ordered correctly (%)")
ax[0].set_yticks(y); ax[0].set_yticklabels(["Sum of z-scores", "Death profile, held out", "Cox regression, held out", "Sum of memberships", "N stage alone", "Fuzzy-degree weights", "Crisp-degree weights"]); f.subplots_adjust(wspace=.08); save(f, "patient_comparison")
