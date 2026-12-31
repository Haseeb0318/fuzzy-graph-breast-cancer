"""STEP 4. Build and label the fuzzy graph of every group.
G = (sigma, mu): vertices labelled sigma(v) (step 2), edges labelled mu(u,v) (step 3).
Also reported: CONN(u,v) (strength of the strongest path) and the edge type
(alpha-strong / beta-strong / delta, Mathew & Sunitha 2009). One labelled drawing per group.
Reads step2 and step3, writes step4_fuzzy_graphs.xlsx and step4_fuzzy_graphs.png.
Run:  python step4_fuzzy_graph.py OUTFOLDER
"""
import functools, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, connectivity, edge_types, autofit


PRETTY = {"Diagnosis_Age": "Age", "Aneuploidy_Score": "Aneuploidy", "TMB_nonsynonymous": "TMB", "MSIsensor_Score": "MSIsensor",
          "Tumor_Break_Load": "Break load", "T_stage": "T stage", "N_stage": "N stage"}
TITLE = {"All": "All patients", "LumA": "Luminal A", "LumB": "Luminal B", "Her2": "HER2-enriched", "Basal": "Basal-like", "Normal": "Normal-like"}
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix", "ps.fonttype": 42})


WEAK = "#9a9a9a"   # weak edges (delta-arcs) are drawn grey and dashed


def label(x):
    """Edge weight as printed: 3 decimals, and 4 when it would otherwise read 0.000."""
    return "0" if x < 1e-12 else f"{x:.4f}" if x < 0.0005 else f"{x:.3f}"


def shade(a):
    """The blue of an edge, mixed with white (EPS has no transparency)."""
    c = np.array([42, 111, 181]) / 255; return tuple(1 - a * (1 - c))


@functools.lru_cache(None)
def places(k):
    """Where the label of each edge stands: t in (0, 1) along the edge i-j, for k vertices on a circle.
    Chosen once by a small search so that labels keep away from each other, from other edges and from vertices."""
    P = np.array([(np.cos(a), np.sin(a)) for a in np.pi / 2 - 2 * np.pi * np.arange(k) / k])
    ed = [(i, j) for i in range(k) for j in range(i + 1, k)]
    if k <= 3: return {e: 0.5 for e in ed}
    T = np.linspace(.2, .8, 49); A = P[[e[0] for e in ed]]; B = P[[e[1] for e in ed]]; m = len(ed)
    Q = A[:, None] + T[None, :, None] * (B - A)[:, None]                      # candidate points, edge x t
    own = 0.6 * (T - .5) ** 2 + np.zeros((m, 1))
    for e in range(m):
        own[e] += 60 * np.clip(.27 - np.linalg.norm(Q[e][:, None] - P[None], axis=2), 0, None).max(1) ** 2 * 10
        for f in range(m):
            if f != e:
                d = B[f] - A[f]; w = np.clip(((Q[e] - A[f]) @ d) / (d @ d), 0, 1)
                own[e] += 40 * np.clip(.10 - np.linalg.norm(Q[e] - A[f] - w[:, None] * d, axis=1), 0, None) ** 2
    def clash(x, y): return 8 * np.clip(1.25 - np.maximum(np.abs(x[..., 0] - y[..., 0]) / .27, np.abs(x[..., 1] - y[..., 1]) / .125), 0, None) ** 2
    best = (np.inf, None); rng = np.random.default_rng(1)
    for _ in range(40):
        c = rng.integers(0, len(T), m)
        for _ in range(30):
            old = c.copy()
            for e in range(m):
                cur = Q[np.arange(m), c]; o = np.arange(m) != e
                c[e] = np.argmin(own[e] + clash(Q[e][:, None], cur[o][None]).sum(1))
            if (c == old).all(): break
        cur = Q[np.arange(m), c]; tot = own[np.arange(m), c].sum() + sum(clash(cur[e], cur[e + 1:]).sum() for e in range(m))
        if tot < best[0]: best = (tot, c.copy())
    return {e: float(T[i]) for e, i in zip(ed, best[1])}


def draw(ax, V, sig, E, title=None, mmax=None):
    """Every edge is drawn and labelled with its mu. Labels sit at different points along the edges
    (see places) so that they do not cover each other."""
    k = len(V); ang = np.pi / 2 - 2 * np.pi * np.arange(k) / k
    pos = {v: np.array([np.cos(a), np.sin(a)]) for v, a in zip(V, ang)}
    at = {v: i for i, v in enumerate(V)}
    mmax = mmax or max(E.mu.max(), 1e-9)
    for r in E.sort_values("mu").itertuples():
        p1, p2 = pos[r.u], pos[r.v]
        weak = r.mu <= 1e-12 or getattr(r, "kind", "strong") == "weak"
        ax.plot(*zip(p1, p2), color=WEAK if weak and r.mu > 1e-12 else shade(0.35 + 0.6 * r.mu / mmax), lw=0.4 + 3 * r.mu / mmax, ls=(0, (4, 2.5)) if weak and r.mu > 1e-12 else "--" if weak else "-", zorder=0.9 if weak else 1, solid_capstyle="butt", dash_capstyle="butt")
    for r in E.itertuples():
        p1, p2 = pos[r.u], pos[r.v]
        i, j = at[r.u], at[r.v]; t = places(k)[min(i, j), max(i, j)]; t = t if i < j else 1 - t
        x, y = p1 + t * (p2 - p1)
        ax.text(x, y, label(r.mu), fontsize=6.2, ha="center", va="center", color="#10243d", bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none"), zorder=3)
    for v in V:
        x, y = pos[v]
        ax.scatter([x], [y], s=20 + 330 * sig[v], color="#f2a600", edgecolor="#7a5300", linewidth=.7, zorder=2)
        X = x * (1.42 if abs(x) > .5 else 1.25); Y = (y * 1.24 if k > 3 else y * 1.32 - (.10 if y < 0 else 0)) - (.09 if y < -.4 else 0)
        ax.text(X, Y + .075, PRETTY.get(v, v), fontsize=7.6, ha="center", va="center"); ax.text(X, Y - .075, f"$\\sigma$ = {sig[v]:.3f}", fontsize=7.6, ha="center", va="center")
    if title: ax.set_title(title, fontsize=9.5, weight="bold", pad=3)
    ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.45, 1.45); ax.set_aspect("equal"); ax.axis("off")


def main(folder):
    S, D, V, G = load_step1(folder)
    SIG = pd.read_excel(os.path.join(folder, "step2_vertex_labels.xlsx"), sheet_name="Sigma (vertex labels)", index_col=0)
    SIG.index = SIG.index.astype(str)
    EA = pd.read_excel(os.path.join(folder, "step3_edge_labels.xlsx"), sheet_name="Edges (all groups)")
    EA["Group"] = EA.Group.astype(str)
    GR = ["All"] + sorted(G, key=lambda g: list(TITLE).index(g) if g in TITLE else 99); out, vert = [], []
    ncol = min(2, len(GR)); nrow = int(np.ceil(len(GR) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.5 * ncol, 3.0 * nrow)); axs = np.atleast_1d(axs).ravel()
    for i, g in enumerate(GR):
        E = EA[EA.Group == g].reset_index(drop=True).copy(); sig = SIG.loc[g, V]
        C, idx = connectivity(V, E)
        E["CONN"] = [C[idx[r.u], idx[r.v]] for r in E.itertuples()]
        E["edge type"] = edge_types(V, E)
        E["mu <= min sigma"] = E.mu <= E.min_sigma + 1e-12
        out.append(E)
        vert.append(pd.DataFrame({"Group": g, "Vertex": V, "sigma": sig.values}))
        draw(axs[i], V, sig, E.assign(kind=np.where(E["edge type"] == "δ", "weak", "strong")), f"{TITLE.get(g, g)} (n = {int(SIG.loc[g, 'n'])})")
    for ax in axs[len(GR):]: ax.axis("off")
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=shade(.9), lw=2.4, label="strong edge"), Line2D([], [], color=WEAK, lw=1.3, ls=(0, (4, 2.5)), label=r"weak edge ($\delta$-arc)")],
               loc="upper center", bbox_to_anchor=(.5, .0), ncol=2, frameon=False, fontsize=8.5)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=.97, wspace=.02, hspace=.1); png = os.path.join(folder, "step4_fuzzy_graphs.png")
    fig.savefig(png, dpi=200, bbox_inches="tight", pad_inches=.03); fig.savefig(png[:-3] + "eps", format="eps", bbox_inches="tight", pad_inches=.03); plt.close(fig)
    xl = os.path.join(folder, "step4_fuzzy_graphs.xlsx")
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        pd.concat(vert).to_excel(w, sheet_name="Vertices (sigma)", index=False)
        pd.concat(out).to_excel(w, sheet_name="Edges (mu, CONN, type)", index=False)
    from openpyxl import load_workbook
    from openpyxl.drawing.image import Image as XLImage
    autofit(xl); wb = load_workbook(xl); ws = wb.create_sheet("Drawing")
    img = XLImage(png); img.width, img.height = img.width * 0.55, img.height * 0.55; ws.add_image(img, "A1"); wb.save(xl)
    print(f"Step 4: {len(GR)} labelled fuzzy graphs  ->  {xl}, {png}")


if __name__ == "__main__":
    main(sys.argv[1])
