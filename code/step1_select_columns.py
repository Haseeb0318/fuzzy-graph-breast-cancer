"""STEP 1. Read any Excel/CSV sheet, audit every column, and pick the vertex columns automatically.

Each column is put through the rules below in order, and the first rule that applies decides it:
  0. if --group / --event are not given, a subtype column and an outcome (death status) column are looked for by name
  1. columns named by the user: --group (splits patients into subgraphs), --event (outcome, only to check results),
     --id, --drop (always dropped), --keep (always a candidate if it can be read as numbers)
  2. name says it is an ID or administrative          -> drop
  3. name says it is an outcome, follow-up, date      -> set aside (never used to build graphs)
  4. name says it is a treatment                      -> drop (given after diagnosis)
  5. more than --max-missing % missing                -> drop
     (receptor status columns such as ER / PR / HER2 status are not treated as outcomes)
  6. cannot be read as numbers or as stage codes      -> drop (text / category)
     (stage codes such as T1, T2a, N0, N3 are coded 1, 2, 0, 3; TX / NX become missing)
  7. one value only, one value in >= 90% of patients,
     or coefficient of variation < 0.2                -> drop (too little spread)
  7b. gene-expression signature scores (hypoxia etc.) -> drop; two names for one measurement (Aneuploidy Score /
     Fraction Genome Altered, TMB / Mutation Count, MSIsensor / MSI MANTIS) -> keep only the preferred one
  8. remaining candidates are SORTED by missing % (least missing first); a candidate whose |Spearman rho| with an
     already kept column is >= 0.9 is dropped as a duplicate
  9. the first --n-vars candidates become the vertices.
Or give --columns "A|B|C" to skip the automatic choice.

Writes step1_columns.xlsx: sheet "All columns" (decision and reason for every column, in sorted order),
"Vertices", "Correlations", "Data" (ID, group, event and the vertex columns for complete cases), "Settings".
Run:  python step1_select_columns.py INPUT.xlsx OUTFOLDER --group Subtype --event "Disease-specific Survival status"
"""
import argparse, os, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fuzzy_core import parse_event, autofit

NA_WORDS = {"", "na", "n/a", "nan", "none", "null", "unknown", "not available", "not applicable", "missing", "-", "?"}
KW_ID = r"\b(id|ids|identifier|barcode|uuid|cohort|site|consent|form|version|icd|accession|batch|center|centre|pathway analysis)\b|_id\b|^id_|sample type"
KW_OUT = r"surviv|status|month|days?\b|death|dead|vital|follow|recurr|relapse|progress|disease[- ]free|\brfs|\bos_|\bdss|\bpfs|\bdfs|last|contact|date|time|event"
KW_RECEPTOR = r"\b(er|pr|pgr|her2)\b|(^|_)(er|pr|her2)_|receptor"     # ER/PR/HER2 status is a tumour feature, not an outcome
KW_EXPR = r"hypoxia|signature|expression|mrna|rna[- ]?seq|z[- ]?score"          # gene-expression scores, not clinical/DNA measures
# Columns that measure the same thing under different names. Only the first one present is kept (preferred first).
CONCEPTS = {"copy-number burden": [r"aneuploidy", r"cna[_ ]?burden", r"fraction genome altered"],
            "mutation burden":    [r"\btmb\b|tmb[_ ]", r"mutation count"],
            "microsatellite instability": [r"msisensor", r"msi[_ ]?mantis"]}
KW_TREAT = r"therap|chemo|radiat|treat|surgery|neoadjuvant|adjuvant|drug|dose"


def clean_missing(s):
    def f(x):
        if pd.isna(x): return np.nan
        t = str(x).strip()
        if t.lower() in NA_WORDS or re.fullmatch(r"\[.*\]", t): return np.nan
        return x
    return s.map(f)


def encode(s):
    """Return (numeric series, how) or (None, reason)."""
    nn = s.dropna()
    if len(nn) == 0: return None, "empty"
    num = pd.to_numeric(nn, errors="coerce")
    if num.notna().mean() >= 0.9:
        return pd.to_numeric(s, errors="coerce"), "numeric"
    txt = nn.astype(str).str.strip()
    unknown = txt.str.fullmatch(r"[A-Za-z]{1,2}[Xx]")           # TX, NX, MX = not assessed
    m = txt[~unknown].str.extract(r"^([A-Za-z]{1,2})(\d)")
    ok = m[1].notna()
    if len(m) and ok.mean() >= 0.8 and m.loc[ok, 0].str.upper().value_counts(normalize=True).iloc[0] >= 0.95 and m.loc[ok, 1].nunique() <= 10:
        pre = m.loc[ok, 0].str.upper().value_counts().index[0]
        def code(x):
            if pd.isna(x): return np.nan
            q = re.match(r"^([A-Za-z]{1,2})(\d)", str(x).strip())
            return float(q.group(2)) if q and q.group(1).upper() == pre else np.nan
        return s.map(code), f"stage code {pre}0, {pre}1, ... -> 0, 1, ..."
    k = nn.nunique()
    return None, f"text / category with {k} values" + (" (could be used as --group)" if 2 <= k <= 10 else "")


def read_table(path, sheet=""):
    """Excel (.xlsx/.xls) or text table (.csv/.tsv/.txt). For text files the separator is the character
    (tab, comma, semicolon) that splits the header line into the most columns; cBioPortal '#' lines are skipped."""
    if not path.lower().endswith((".csv", ".tsv", ".txt", ".tab")):
        return pd.read_excel(path, sheet_name=sheet if sheet else 0)
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        lines = [l for l in (f.readline() for _ in range(50)) if l]
    header = next((l for l in lines if not l.startswith("#")), lines[0] if lines else "")
    sep = max(["\t", ",", ";"], key=lambda c: header.count(c))
    return pd.read_csv(path, sep=sep, comment=None, encoding="utf-8-sig", low_memory=False,
                       skiprows=[i for i, l in enumerate(lines) if l.startswith("#")])


def detect_group(d):
    """First column (by priority) whose name looks like a subtype / class column and that has 2 to 10 categories."""
    for pat in [r"pam50|claudin", r"^subtype$", r"subtype", r"class|cluster|group"]:
        hits = [c for c in d.columns if re.search(pat, str(c).lower()) and 2 <= d[c].nunique() <= 10
                and pd.to_numeric(d[c].dropna(), errors="coerce").isna().mean() > 0.5]
        if hits: return sorted(hits, key=lambda c: d[c].isna().mean())[0]
    return ""


def detect_event(d):
    """Outcome column: disease-specific status first, then vital status, then overall survival status.
    For a vital-status column with 'Died of Disease', only cancer deaths count as events."""
    for pat in [r"disease[- ]?specific.*status|dss.*status|status.*dss", r"vital", r"overall survival status|os_status|^os status"]:
        hits = [c for c in d.columns if re.search(pat, str(c).lower()) and 2 <= d[c].nunique() <= 4]
        if hits:
            c = sorted(hits, key=lambda c: d[c].isna().mean())[0]
            vals = [str(v) for v in d[c].dropna().unique()]
            pos = [v for v in vals if "disease" in v.lower() and ("died" in v.lower() or "dead" in v.lower())]
            return c, "|".join(pos)
    return "", ""


def main(a):
    if not a.out:
        a.out = os.path.join(os.path.dirname(os.path.abspath(a.input)), os.path.splitext(os.path.basename(a.input))[0] + "_results")
    os.makedirs(a.out, exist_ok=True)
    d = read_table(a.input, a.sheet)
    d = d.apply(clean_missing)
    if not a.group and not a.no_group:
        a.group = detect_group(d)
        if a.group: print(f"Step 1: group column detected automatically: {a.group!r}")
    if not a.event and not a.no_event:
        a.event, auto_pos = detect_event(d)
        if a.event:
            if not a.event_positive: a.event_positive = auto_pos
            print(f"Step 1: outcome column detected automatically: {a.event!r}" + (f" (event = {a.event_positive})" if a.event_positive else ""))
    drop = set(x for x in a.drop.split("|") if x); keep = set(x for x in a.keep.split("|") if x)
    forced = [x for x in a.columns.split("|") if x]
    for c in list(drop | keep) + forced + [x for x in [a.group, a.event, a.id] if x]:
        if c not in d.columns: sys.exit(f"Column not found in the sheet: {c!r}")

    rows, cand = [], {}
    for c in d.columns:
        s = d[c]; miss = 100 * s.isna().mean(); vc = s.value_counts()
        r = {"Column": c, "Missing %": round(miss, 1), "Distinct values": int(s.nunique()),
             "Most common": f"{vc.index[0]} ({vc.iloc[0]})" if len(vc) else "", "Encoding": "", "Decision": "", "Reason": ""}
        name = str(c).lower()
        x, how = encode(s)
        if x is not None:                                   # TX / NX etc. count as missing after encoding
            miss = 100 * x.isna().mean(); r["Missing %"] = round(miss, 1)
        if c == a.group:   r.update(Decision="GROUP", Reason="splits patients into subgraphs (--group)")
        elif c == a.event: r.update(Decision="OUTCOME", Reason="event used only to check the indices (--event)")
        elif c == a.id:    r.update(Decision="ID", Reason="patient ID (--id)")
        elif forced:
            if c in forced and x is not None: r.update(Decision="VERTEX", Reason="named in --columns", Encoding=how); cand[c] = x
            else: r.update(Decision="not used", Reason="not named in --columns" if c not in forced else f"cannot be read as numbers: {how}")
        elif c in drop:    r.update(Decision="DROP", Reason="named in --drop")
        elif c in keep and x is not None: r.update(Decision="CANDIDATE", Reason="named in --keep", Encoding=how); cand[c] = x
        elif re.search(KW_ID, name):    r.update(Decision="DROP", Reason="ID or administrative column")
        elif re.search(KW_OUT, name) and not re.search(KW_RECEPTOR, name):   r.update(Decision="SET ASIDE", Reason="outcome, follow-up or date: never used to build the graph")
        elif re.search(KW_TREAT, name): r.update(Decision="DROP", Reason="treatment given after diagnosis")
        elif re.search(KW_EXPR, name):  r.update(Decision="DROP", Reason="gene-expression signature score, not a clinical or DNA measurement")
        elif miss > a.max_missing:      r.update(Decision="DROP", Reason=f"more than {a.max_missing:g}% missing")
        elif x is None:                 r.update(Decision="DROP", Reason=how)
        else:
            xn = x.dropna(); share = xn.value_counts(normalize=True).iloc[0] if len(xn) else 1
            cv = xn.std() / abs(xn.mean()) if len(xn) and xn.mean() != 0 else np.inf
            r["Encoding"] = how
            if xn.nunique() <= 1:     r.update(Decision="DROP", Reason="same value for everyone")
            elif share >= 0.9:        r.update(Decision="DROP", Reason=f"one value in {100 * share:.0f}% of patients")
            elif xn.nunique() >= 20 and cv < 0.2: r.update(Decision="DROP", Reason=f"little spread (coefficient of variation {cv:.2f} < 0.2)")
            else: r.update(Decision="CANDIDATE", Reason=f"{how}; CV {cv:.2f}"); cand[c] = x
        rows.append(r)
    A = pd.DataFrame(rows).set_index("Column")

    # same measurement under two names (e.g. Aneuploidy Score and Fraction Genome Altered): keep the preferred one
    for concept, pats in CONCEPTS.items():
        present = []
        for pat in pats:
            present += [c for c in cand if re.search(pat, str(c).lower()) and c not in present]
        for c in present[1:]:
            if c in keep or forced: continue
            A.loc[c, ["Decision", "Reason"]] = ["DROP", f"measures the same thing ({concept}) as {present[0]}"]; cand.pop(c)
        # sort candidates and remove duplicates, then keep the first n
    if forced:
        V = [c for c in forced]
    else:
        order = sorted(cand, key=lambda c: (A.loc[c, "Missing %"], str(c)))
        kept = []
        for c in order:
            rr = [abs(pd.concat([cand[c], cand[k]], axis=1).corr(method="spearman").iloc[0, 1]) for k in kept]
            if rr and max(rr) >= a.dup_rho:
                k = kept[int(np.argmax(rr))]; A.loc[c, ["Decision", "Reason"]] = ["DROP", f"duplicate of {k} (|rho| = {max(rr):.2f})"]; continue
            kept.append(c)
        V = kept[:a.n_vars]
        for i, c in enumerate(kept):
            A.loc[c, "Decision"] = "VERTEX" if c in V else "CANDIDATE (not in top n)"
            A.loc[c, "Reason"] = f"rank {i + 1} of {len(kept)} by missing %; " + A.loc[c, "Reason"]
        if len(V) < 3: sys.exit(f"Only {len(V)} usable numeric columns found; a fuzzy graph needs at least 3. Use --keep or --columns.")

    # short safe vertex names
    short, given = {}, [x for x in a.names.split("|") if x]
    for i, c in enumerate(V):
        how = A.loc[c, "Encoding"]
        if i < len(given): s = given[i]
        elif how.startswith("stage code"): s = how.split()[2][:-2] + "_stage"
        else:
            words = re.sub(r"[^0-9A-Za-z]+", " ", str(c)).split(); s = words[0][:20] if words else "v"
            for w_ in words[1:]:
                if len(s) + 1 + len(w_) > 20: break
                s += "_" + w_
        while s in short.values(): s += "_"
        short[c] = s
    D = pd.DataFrame({short[c]: cand[c] for c in V})
    D.insert(0, "ID", d[a.id] if a.id else np.arange(1, len(d) + 1))
    if a.group:
        g = d[a.group].astype("string")
        pre = os.path.commonprefix(list(g.dropna().unique()))
        if "_" in pre: g = g.str.slice(len(pre[:pre.rindex("_") + 1]))
        D.insert(1, "Group", g)
    else:
        D.insert(1, "Group", "All")
    if a.event:
        pos = [x for x in a.event_positive.split("|") if x] or None
        D["Event"] = parse_event(d[a.event], pos)
    complete = D[list(short.values())].notna().all(axis=1)
    D = D[complete].reset_index(drop=True)

    counts = D["Group"].value_counts()
    if a.groups:
        G = [x for x in a.groups.split("|") if x]
    else:
        G = [x for x in counts.index if pd.notna(x) and counts[x] >= a.min_group]
    A["Decision order"] = A.Decision.map({"VERTEX": 0, "CANDIDATE (not in top n)": 1, "GROUP": 2, "OUTCOME": 3, "ID": 4,
                                         "SET ASIDE": 5, "DROP": 6, "not used": 7, "CANDIDATE": 1})
    A = A.sort_values(["Decision order", "Missing %"]).drop(columns="Decision order").reset_index()
    VT = pd.DataFrame({"Vertex": [short[c] for c in V], "Source column": V, "Encoding": [A.set_index("Column").loc[c, "Encoding"] for c in V],
                       "Missing %": [A.set_index("Column").loc[c, "Missing %"] for c in V],
                       "Median": [D[short[c]].median() for c in V], "Min": [D[short[c]].min() for c in V], "Max": [D[short[c]].max() for c in V]})
    C = D[list(short.values())].corr(method="spearman")
    S = pd.DataFrame({"Setting": ["input", "group column", "event column", "event positive", "vertices", "groups", "patients (complete)", "patients (all rows)"],
                      "Value": [os.path.basename(a.input), a.group, a.event, a.event_positive, "|".join(short[c] for c in V), "|".join(G),
                                len(D), len(d)]})
    GC = counts.rename_axis("Group").reset_index(name="complete patients")
    GC["used"] = GC.Group.isin(G)
    if a.event: GC["event rate %"] = [100 * D.loc[D.Group == g, "Event"].mean() for g in GC.Group]
    xl = os.path.join(a.out, "step1_columns.xlsx")
    with pd.ExcelWriter(xl, engine="openpyxl") as w:
        A.to_excel(w, sheet_name="All columns", index=False)
        VT.to_excel(w, sheet_name="Vertices", index=False)
        C.round(4).to_excel(w, sheet_name="Correlations")
        GC.to_excel(w, sheet_name="Groups", index=False)
        D.to_excel(w, sheet_name="Data", index=False)
        S.to_excel(w, sheet_name="Settings", index=False)
    autofit(xl)
    print(f"Step 1: {d.shape[1]} columns read, {len(V)} vertices: {', '.join(short[c] for c in V)}")
    print(f"        {len(D)} of {len(d)} rows complete; groups used: {', '.join(G)}  ->  {xl}")


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", nargs="?", default="", help="Excel or CSV file (if left out, a file window opens)")
    p.add_argument("out", nargs="?", default="", help="folder for the results (default: <input name>_results next to the input)")
    p.add_argument("--sheet", default="", help="sheet name (default: first sheet)")
    p.add_argument("--id", default="", help="patient ID column")
    p.add_argument("--group", default="", help="column that splits patients into groups (one fuzzy graph per group)")
    p.add_argument("--groups", default="", help='groups to use, e.g. "LumA|LumB|Her2|Basal|Normal" (default: all with >= --min-group patients)')
    p.add_argument("--no-group", action="store_true", help="do not look for a group column (one graph for all patients)")
    p.add_argument("--no-event", action="store_true", help="do not look for an outcome column")
    p.add_argument("--min-group", type=int, default=20)
    p.add_argument("--event", default="", help="outcome column (0/1, '1:DEAD', 'Died of Disease', ...), used only to check the indices")
    p.add_argument("--event-positive", default="", help='labels counted as an event, e.g. "Died of Disease"')
    p.add_argument("--n-vars", type=int, default=7, help="number of vertices to keep (default 7)")
    p.add_argument("--columns", default="", help='choose the vertices yourself, e.g. "Age|TMB|Grade"')
    p.add_argument("--names", default="", help='short vertex names in the same order as the vertices, e.g. "Age|TMB|Grade"')
    p.add_argument("--keep", default="", help="columns always treated as candidates")
    p.add_argument("--drop", default="", help="columns always dropped")
    p.add_argument("--max-missing", type=float, default=30.0)
    p.add_argument("--dup-rho", type=float, default=0.9)
    return p


if __name__ == "__main__":
    main(parser().parse_args())
