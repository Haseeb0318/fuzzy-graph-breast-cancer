"""Shared functions of steps 7 to 10: TCGA breast cancer data, fuzzy graphs, indices, survival statistics.
Survival data are loaded here but never enter the memberships, the graphs or the indices."""
if __name__ == "__main__": raise SystemExit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import os, re, itertools
import numpy as np, pandas as pd
from step1_select_columns import read_table
DATA = os.environ.get("CLINICAL_FILE", "")
V = ["Age", "Aneuploidy", "TMB", "MSIsensor", "BreakLoad", "T_stage", "N_stage"]
LAB = dict(zip(V, ["Age", "Aneuploidy", "TMB", "MSIsensor", "Break load", "T stage", "N stage"]))
SUBS = ["LumA", "LumB", "Her2", "Basal", "Normal"]
NAME = {"All": "All patients", "LumA": "Luminal A", "LumB": "Luminal B", "Her2": "HER2-enriched", "Basal": "Basal-like", "Normal": "Normal-like"}
SHORT = {"LumA": "LumA", "LumB": "LumB", "Her2": "HER2", "Basal": "Basal", "Normal": "Normal"}

def load():
    na = ["[Not Available]", "[Not Applicable]", "[Unknown]", "[Discrepancy]", "[Not Evaluated]"]
    d = read_table(DATA, os.environ.get("CLINICAL_SHEET", "")).replace(na, np.nan)
    if "Patient Identifier" not in d: d = d.rename(columns={"Patient ID": "Patient Identifier"})
    d = d.sort_values("Patient Identifier", kind="stable").reset_index(drop=True)      # the seeded resampling does not depend on the row order
    def code(p):
        def f(x):
            m = re.match(p + r"(\d)", str(x)) if pd.notna(x) else None
            return float(m.group(1)) if m else np.nan
        return f
    num = lambda c: pd.to_numeric(d[c], errors="coerce")
    ev = lambda c: pd.to_numeric(d[c].astype(str).str[0], errors="coerce")
    return pd.DataFrame({"Patient": d["Patient Identifier"], "Subtype": d["Subtype"].str.replace("BRCA_", "").fillna("NA"),
        "Sex": d["Sex"] if "Sex" in d else np.nan,
        "Age": num("Diagnosis Age"), "Aneuploidy": num("Aneuploidy Score"), "TMB": num("TMB (nonsynonymous)").round(4),
        "MSIsensor": num("MSIsensor Score"), "BreakLoad": num("Tumor Break Load"),
        "T_raw": d["American Joint Committee on Cancer Tumor Stage Code"], "N_raw": d["Neoplasm Disease Lymph Node Stage American Joint Committee on Cancer Code"],
        "T_stage": d["American Joint Committee on Cancer Tumor Stage Code"].map(code("T")),
        "N_stage": d["Neoplasm Disease Lymph Node Stage American Joint Committee on Cancer Code"].map(code("N")),
        "OS_t": num("Overall Survival (Months)"), "OS_e": ev("Overall Survival Status"),
        "DSS_t": num("Months of disease-specific survival"), "DSS_e": ev("Disease-specific Survival status"),
        "PFS_t": num("Progress Free Survival (Months)"), "PFS_e": ev("Progression Free Status")})

def complete(R, vs=V):
    F = R.dropna(subset=vs).reset_index(drop=True); return F, F[vs].rank(pct=True)

def rho_matrix(X):
    r = pd.DataFrame(X).rank().values; r = r - r.mean(0); s = np.sqrt((r ** 2).sum(0)); s[s == 0] = np.inf
    return (r / s).T @ (r / s)

def build_graph(X, H):
    """X raw values (n x k), H memberships (n x k) of one patient group -> sigma, rho, mu, degree"""
    sig = np.asarray(H).mean(0); rho = rho_matrix(X)
    mu = np.minimum.outer(sig, sig) * np.abs(rho); np.fill_diagonal(mu, 0); return sig, rho, mu, mu.sum(1)

with np.errstate(all="ignore"):
    INDICES = {
    "Randić": lambda x, y: 1 / np.sqrt(x * y), "Harmonic": lambda x, y: 2 / (x + y),
    "Product-connectivity Gourava": lambda x, y: 1 / np.sqrt((x + y) * x * y), "Modified second Zagreb": lambda x, y: 1 / (x * y),
    "Sum-connectivity": lambda x, y: 1 / np.sqrt(x + y), "Geometric-arithmetic": lambda x, y: 2 * np.sqrt(x * y) / (x + y),
    "Sum-connectivity Gourava": lambda x, y: 1 / np.sqrt(x + y + x * y), "Inverse sum indeg": lambda x, y: x * y / (x + y),
    "Inverse degree": lambda x, y: x ** -2 + y ** -2, "Modified first Zagreb": lambda x, y: x ** -3 + y ** -3,
    "Symmetric division (extended)": lambda x, y: .5 * (x / y + y / x),
    "Atom-bond connectivity": lambda x, y: np.where(x + y >= 2, np.sqrt(np.maximum(x + y - 2, 0) / (x * y)), np.nan),
    "Augmented Zagreb": lambda x, y: (x * y / (x + y - 2)) ** 3,
    "First Zagreb": lambda x, y: x + y, "Second Zagreb": lambda x, y: x * y, "First hyper-Zagreb": lambda x, y: (x + y) ** 2,
    "Second hyper-Zagreb": lambda x, y: (x * y) ** 2, "Forgotten (F-index)": lambda x, y: x ** 2 + y ** 2,
    "First Gourava": lambda x, y: x + y + x * y, "Second Gourava": lambda x, y: (x + y) * x * y,
    "First hyper-Gourava": lambda x, y: (x + y + x * y) ** 2, "Second hyper-Gourava": lambda x, y: ((x + y) * x * y) ** 2,
    "Reciprocal Randić": lambda x, y: np.sqrt(x * y), "Reciprocal sum-connectivity": lambda x, y: np.sqrt(x + y),
    "Albertson": lambda x, y: np.abs(x - y), "Sigma": lambda x, y: (x - y) ** 2}
FOUR = ["Randić", "Harmonic", "Product-connectivity Gourava", "Modified second Zagreb"]

def indices(sig, mu, deg, names=None):
    i, j = np.triu_indices(len(sig), 1); w = sig[i] * sig[j] * mu[i, j]
    out = {"Order": sig.sum(), "Size": mu[i, j].sum()}
    for n in (names or INDICES): out[n] = float((w * INDICES[n](deg[i], deg[j])).sum())
    return out

def rs_exact(a, b):
    a, b = (pd.Series(np.asarray(z, float)).rank().values for z in (a, b)); r = np.corrcoef(a, b)[0, 1]
    if np.isnan(r): return np.nan, np.nan
    return float(r), float(np.mean([abs(np.corrcoef(a, q)[0, 1]) >= abs(r) - 1e-12 for q in itertools.permutations(b)]))

def rs(a, b):
    a, b = (pd.Series(np.asarray(z, float)).rank().values for z in (a, b))
    return np.nan if a.std() == 0 or b.std() == 0 else float(np.corrcoef(a, b)[0, 1])

def cindex(t, e, r):
    t, e, r = (np.asarray(z, float) for z in (t, e, r)); ok = ~(np.isnan(t) | np.isnan(e) | np.isnan(r)); t, e, r = t[ok], e[ok], r[ok]
    k = np.where(e == 1)[0]; T = t[None] > t[k][:, None]; D = r[k][:, None] - r[None]
    return ((T & (D > 0)).sum() + .5 * (T & (D == 0)).sum()) / T.sum()

def km(t, e):
    t, e = np.asarray(t, float), np.asarray(e, float); ok = ~(np.isnan(t) | np.isnan(e)); t, e = t[ok], e[ok]
    xs, ys, s = [0.], [1.], 1.
    for u in np.unique(t[e == 1]): s *= 1 - ((t == u) & (e == 1)).sum() / (t >= u).sum(); xs.append(u); ys.append(s)
    return np.array(xs + [t.max()]), np.array(ys + [s])
def km_at(t, e, at):
    x, y = km(t, e); return float(y[x <= at][-1])

def logrank(t, e, g):
    from scipy.stats import chi2
    t, e, g = np.asarray(t, float), np.asarray(e, float), np.asarray(g); ok = ~(np.isnan(t) | np.isnan(e)); t, e, g = t[ok], e[ok], g[ok]
    G = np.unique(g); k = len(G); O = np.zeros(k); E = np.zeros(k); W = np.zeros((k, k))
    for u in np.unique(t[e == 1]):
        at = t >= u; n = at.sum(); d = ((t == u) & (e == 1)).sum(); ni = np.array([(at & (g == x)).sum() for x in G])
        O += [((t == u) & (e == 1) & (g == x)).sum() for x in G]; E += d * ni / n
        if n > 1: W += d * (n - d) / (n - 1) * (np.diag(ni / n) - np.outer(ni / n, ni / n))
    z = (O - E)[:-1]; return float(chi2.sf(z @ np.linalg.pinv(W[:-1, :-1]) @ z, k - 1))

def cox(X, t, e):
    from statsmodels.duration.hazard_regression import PHReg
    ok = ~(np.isnan(t) | np.isnan(e)); return PHReg(t[ok], X[ok], status=e[ok], ties="efron").fit()

def crisp(rho, thr=.2):
    a = np.abs(rho).copy(); np.fill_diagonal(a, 0); A = (a >= thr).astype(float); i, j = np.triu_indices(len(a), 1); d = A.sum(1); w = a.sum(1)
    R = sum(1 / np.sqrt(d[p] * d[q]) for p, q in zip(i, j) if A[p, q])
    return {"crisp edges": A[i, j].sum(), "crisp first Zagreb": (d ** 2).sum(), "crisp Randić": R, "weighted Randić": (a[i, j] / np.sqrt(w[i] * w[j])).sum()}, A, d
