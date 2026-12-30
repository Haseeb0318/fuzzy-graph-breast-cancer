"""STEP 4. Build and label the fuzzy graph of every group.
G = (sigma, mu): vertices labelled sigma(v) (step 2), edges labelled mu(u,v) (step 3).
Also reported: CONN(u,v) (strength of the strongest path) and the edge type
(alpha-strong / beta-strong / delta, Mathew & Sunitha 2009). One labelled drawing per group.
Reads step2 and step3, writes step4_fuzzy_graphs.xlsx and step4_fuzzy_graphs.png.
Run:  python step4_fuzzy_graph.py OUTFOLDER
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import load_step1, connectivity, edge_types, autofit


def draw(ax, V, sig, E, title):
    """Every edge is drawn and labelled with its mu. Labels sit at different points along the edges
    (by how many steps apart the two vertices are on the circle) so that they do not cover each other."""
    k = len(V); ang = np.pi / 2 - 2 * np.pi * np.arange(k) / k
    pos = {v: np.array([np.cos(a), np.sin(a)]) for v, a in zip(V, ang)}
    at = {v: i for i, v in enumerate(V)}
    mmax = max(E.mu.max(), 1e-9)
    for r in E.itertuples():
        p1, p2 = pos[r.u], pos[r.v]
        ax.plot(*zip(p1, p2), color="#2a6fb5", lw=0.6 + 5 * r.mu / mmax, alpha=0.35 + 0.6 * r.mu / mmax, zorder=1)
    for r in E.itertuples():
        p1, p2 = pos[r.u], pos[r.v]
        hop = min((at[r.v] - at[r.u]) % k, (at[r.u] - at[r.v]) % k)
        t = {1: 0.5, 2: 0.28, 3: 0.40}.get(hop, 0.5)
        if (at[r.v] - at[r.u]) % k != hop: t = 1 - t          # same side for every edge of one length
        x, y = p1 + t * (p2 - p1)
        ax.text(x, y, f"{r.mu:.3f}", fontsize=6.5, ha="center", va="center", color="#1b3d66",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#c9d6e6", lw=0.4, alpha=0.95), zorder=3)
    for v in V:
        x, y = pos[v]
        ax.scatter([x], [y], s=300 + 1400 * sig[v], color="#f2a600", edgecolor="#7a5300", zorder=2)
        ax.text(x * 1.32, y * 1.22, f"{v}\nσ = {sig[v]:.3f}", fontsize=8, ha="center", va="center")
    ax.set_title(title, fontsize=10); ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.55, 1.55); ax.set_aspect("equal"); ax.axis("off")


def main(folder):
    S, D, V, G = load_step1(folder)
    SIG = pd.read_excel(os.path.join(folder, "step2_vertex_labels.xlsx"), sheet_name="Sigma (vertex labels)", index_col=0)
    SIG.index = SIG.index.astype(str)
    EA = pd.read_excel(os.path.join(folder, "step3_edge_labels.xlsx"), sheet_name="Edges (all groups)")
    EA["Group"] = EA.Group.astype(str)
    GR = ["All"] + G; out, vert = [], []
    ncol = min(3, len(GR)); nrow = int(np.ceil(len(GR) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(6.5 * ncol, 6.0 * nrow)); axs = np.atleast_1d(axs).ravel()
    for i, g in enumerate(GR):
        E = EA[EA.Group == g].reset_index(drop=True).copy(); sig = SIG.loc[g, V]
        C, idx = connectivity(V, E)
        E["CONN"] = [C[idx[r.u], idx[r.v]] for r in E.itertuples()]
        E["edge type"] = edge_types(V, E)
        E["mu <= min sigma"] = E.mu <= E.min_sigma + 1e-12
        out.append(E)
        vert.append(pd.DataFrame({"Group": g, "Vertex": V, "sigma": sig.values}))
        draw(axs[i], V, sig, E, f"{g} (n = {int(SIG.loc[g, 'n'])})")
    for ax in axs[len(GR):]: ax.axis("off")
    fig.suptitle("Fuzzy graphs: vertex label = σ(v), every edge labelled with μ(u,v)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96]); png = os.path.join(folder, "step4_fuzzy_graphs.png"); fig.savefig(png, dpi=150); plt.close(fig)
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
