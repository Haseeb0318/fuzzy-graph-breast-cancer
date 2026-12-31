"""Shared formulas of the pipeline.

  Vertex label   h_i(v)  = mid-rank percentile of patient i on variable v           (membership in "high v")
                 sigma(v) = mean of h_i(v) over the patients of a group               (vertex membership)
  Edge label     rho(u,v) = Spearman correlation of u and v inside the group
                 mu(u,v)  = min(sigma(u), sigma(v)) * |rho(u,v)|                       (edge membership, mu <= min sigma)
  Degree         d(v)     = sum over u of mu(u,v)
  Index          TI(G)    = sum over edges uv of sigma(u) sigma(v) mu(u,v) F(d(u), d(v))
                 (each crisp degree-based index TI = sum F(d(u), d(v)) is fuzzified as the fuzzy Randic index;
                  Zhang, You, Liu & Fang 2022, Table 1; Kalathian et al. 2020; Islam & Pal 2021)

Every step script imports this file, so a formula is written once and used everywhere.
"""
if __name__ == "__main__": raise SystemExit("This file is a part of the program. Please run run_pipeline.py: it asks for the Excel sheet and does everything.")
import itertools, re
import numpy as np, pandas as pd

# ------------------------------------------------------------------ index list: name -> (symbol, F(x, y), family)
INDICES = {
    "Randić":                        ("R",    lambda x, y: 1 / np.sqrt(x * y),                 "denominator"),
    "Modified second Zagreb":        ("mM2",  lambda x, y: 1 / (x * y),                        "denominator"),
    "Sum-connectivity":              ("SCI",  lambda x, y: 1 / np.sqrt(x + y),                 "denominator"),
    "Harmonic":                      ("H",    lambda x, y: 2 / (x + y),                        "denominator"),
    "Geometric-arithmetic":          ("GA",   lambda x, y: 2 * np.sqrt(x * y) / (x + y),       "denominator"),
    "Product-connectivity Gourava":  ("PCG",  lambda x, y: 1 / np.sqrt((x + y) * x * y),       "denominator"),
    "Sum-connectivity Gourava":      ("SCG",  lambda x, y: 1 / np.sqrt(x + y + x * y),         "denominator"),
    "Inverse sum indeg":             ("ISI",  lambda x, y: x * y / (x + y),                    "denominator"),
    "Inverse degree":                ("ID",   lambda x, y: 1 / x ** 2 + 1 / y ** 2,            "denominator"),
    "Modified first Zagreb":         ("mM1",  lambda x, y: 1 / x ** 3 + 1 / y ** 3,            "denominator"),
    "Extended (symmetric division)": ("ED",   lambda x, y: 0.5 * (x / y + y / x),              "denominator"),
    "Atom-bond connectivity":        ("ABC",  lambda x, y: np.sqrt((x + y - 2) / (x * y)) if x + y >= 2 else np.nan, "denominator"),
    "Augmented Zagreb":              ("AZI",  lambda x, y: (x * y / (x + y - 2)) ** 3,         "denominator"),
    "First Zagreb":                  ("M1",   lambda x, y: x + y,                              "polynomial"),
    "Second Zagreb":                 ("M2",   lambda x, y: x * y,                              "polynomial"),
    "First hyper-Zagreb":            ("HM1",  lambda x, y: (x + y) ** 2,                       "polynomial"),
    "Second hyper-Zagreb":           ("HM2",  lambda x, y: (x * y) ** 2,                       "polynomial"),
    "Forgotten (F-index)":           ("FI",   lambda x, y: x ** 2 + y ** 2,                    "polynomial"),
    "First Gourava":                 ("GO1",  lambda x, y: x + y + x * y,                      "polynomial"),
    "Second Gourava":                ("GO2",  lambda x, y: (x + y) * x * y,                    "polynomial"),
    "First hyper-Gourava":           ("HGO1", lambda x, y: (x + y + x * y) ** 2,               "polynomial"),
    "Second hyper-Gourava":          ("HGO2", lambda x, y: ((x + y) * x * y) ** 2,             "polynomial"),
    "Reciprocal Randić":             ("RR",   lambda x, y: np.sqrt(x * y),                     "polynomial"),
    "Reciprocal sum-connectivity":   ("RSCI", lambda x, y: np.sqrt(x + y),                     "polynomial"),
    "Albertson":                     ("Alb",  lambda x, y: abs(x - y),                         "irregularity"),
    "Sigma":                         ("Sig",  lambda x, y: (x - y) ** 2,                       "irregularity"),
}
FORMULA = {"Randić": "1/√(xy)", "Modified second Zagreb": "1/(xy)", "Sum-connectivity": "1/√(x+y)", "Harmonic": "2/(x+y)",
           "Geometric-arithmetic": "2√(xy)/(x+y)", "Product-connectivity Gourava": "1/√((x+y)xy)", "Sum-connectivity Gourava": "1/√(x+y+xy)",
           "Inverse sum indeg": "xy/(x+y)", "Inverse degree": "1/x² + 1/y²", "Modified first Zagreb": "1/x³ + 1/y³",
           "Extended (symmetric division)": "½(x/y + y/x)", "Atom-bond connectivity": "√((x+y−2)/(xy))", "Augmented Zagreb": "(xy/(x+y−2))³",
           "First Zagreb": "x + y", "Second Zagreb": "xy", "First hyper-Zagreb": "(x+y)²", "Second hyper-Zagreb": "(xy)²",
           "Forgotten (F-index)": "x² + y²", "First Gourava": "x + y + xy", "Second Gourava": "(x+y)xy", "First hyper-Gourava": "(x+y+xy)²",
           "Second hyper-Gourava": "((x+y)xy)²", "Reciprocal Randić": "√(xy)", "Reciprocal sum-connectivity": "√(x+y)",
           "Albertson": "|x − y|", "Sigma": "(x − y)²"}


# ------------------------------------------------------------------ step 2: vertex labels
def memberships(X):
    """h_i(v): mid-rank percentile of each value over the whole cohort (ties share the mean rank)."""
    return X.rank(pct=True)


def sigma(H, ix):
    """sigma(v) of a group = mean membership of its patients."""
    return H.loc[ix].mean()


# ------------------------------------------------------------------ step 3: edge labels
def edge_table(X, ix, sig):
    """One row per vertex pair: Spearman rho inside the group, min sigma, mu = min sigma * |rho|."""
    V = list(X.columns)
    rho = X.loc[ix].corr(method="spearman").fillna(0.0)
    rows = []
    for u, v in itertools.combinations(V, 2):
        ms = min(sig[u], sig[v])
        rows.append({"u": u, "v": v, "rho": rho.loc[u, v], "min_sigma": ms, "mu": ms * abs(rho.loc[u, v])})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ step 4: graph properties
def connectivity(V, E):
    """CONN(u,v): strength of the strongest path (max over paths of the min mu on the path)."""
    k = len(V); idx = {v: i for i, v in enumerate(V)}; C = np.zeros((k, k))
    for r in E.itertuples():
        C[idx[r.u], idx[r.v]] = C[idx[r.v], idx[r.u]] = r.mu
    for t in range(k):
        C = np.maximum(C, np.minimum(C[:, [t]], C[[t], :]))
    return C, idx


def edge_types(V, E, tol=1e-12):
    """alpha-strong: mu > CONN without the edge; beta-strong: equal; delta: weaker (Mathew & Sunitha 2009)."""
    out = []
    for r in E.itertuples():
        C, idx = connectivity(V, E[~((E.u == r.u) & (E.v == r.v))])
        cw = C[idx[r.u], idx[r.v]]
        out.append("α-strong" if r.mu > cw + tol else "β-strong" if abs(r.mu - cw) <= tol else "δ")
    return out


# ------------------------------------------------------------------ step 5: degrees
def degrees(V, E):
    return pd.Series({v: E.loc[(E.u == v) | (E.v == v), "mu"].sum() for v in V})


# ------------------------------------------------------------------ step 6: indices
def all_indices(sig, E, deg):
    out = {"Order O": float(sig.sum()), "Size S": float(E.mu.sum())}
    for name, (sym, f, fam) in INDICES.items():
        with np.errstate(divide="ignore", invalid="ignore"):
            vals = [sig[r.u] * sig[r.v] * r.mu * f(deg[r.u], deg[r.v]) for r in E.itertuples()]
        out[name] = float(np.sum(vals)) if np.all(np.isfinite(vals)) else np.nan
    return out


def sp_exact(a, b):
    """Spearman r_s with an exact permutation p (all orderings; fine for up to about 8 groups)."""
    a = pd.Series(np.asarray(a, float)).rank().values; b = pd.Series(np.asarray(b, float)).rank().values
    r = np.corrcoef(a, b)[0, 1]
    if np.isnan(r): return np.nan, np.nan
    p = np.mean([abs(np.corrcoef(a, np.array(q))[0, 1]) >= abs(r) - 1e-12 for q in itertools.permutations(b)])
    return float(r), float(p)


# ------------------------------------------------------------------ helpers for reading outcomes
def parse_event(s, positive=None):
    """0/1 event from a status column. positive: list of exact labels counted as 1. Otherwise a leading digit
    ('1:DECEASED', '0:LIVING') or words such as dead / died / deceased / recurred are read."""
    def f(x):
        if pd.isna(x): return np.nan
        t = str(x).strip()
        if positive:
            return 1.0 if t in positive else 0.0
        m = re.match(r"^\s*([01])\b", t)
        if m: return float(m.group(1))
        tl = t.lower()
        if any(w in tl for w in ["dead", "died", "deceased", "recurred", "progress", "with tumor"]): return 1.0
        if any(w in tl for w in ["alive", "living", "censor", "disease free", "diseasefree", "tumor free"]): return 0.0
        try: return float(t)
        except ValueError: return np.nan
    return s.map(f)


def read_settings(folder):
    s = pd.read_excel(f"{folder}/step1_columns.xlsx", sheet_name="Settings").set_index("Setting")["Value"]
    return {k: ("" if pd.isna(v) else str(v)) for k, v in s.items()}


def load_step1(folder):
    """Data (selected and encoded columns, complete cases), list of vertices, list of groups."""
    S = read_settings(folder)
    D = pd.read_excel(f"{folder}/step1_columns.xlsx", sheet_name="Data")
    V = [v for v in S["vertices"].split("|") if v]
    G = [g for g in S["groups"].split("|") if g]
    return S, D, V, G


def group_index(D, g):
    return D.index if g == "All" else D.index[D["Group"].astype(str) == g]


def autofit(path):
    """Bold header row and sensible column widths in every sheet of an xlsx file."""
    from openpyxl import load_workbook
    from openpyxl.styles import Font
    wb = load_workbook(path)
    for ws in wb.worksheets:
        for c in ws[1]: c.font = Font(bold=True)
        for col in ws.columns:
            w = max(len(str(x.value)) if x.value is not None else 0 for x in col[:200])
            ws.column_dimensions[col[0].column_letter].width = min(60, max(9, w + 2))
        ws.freeze_panes = "B2"
    wb.save(path)
