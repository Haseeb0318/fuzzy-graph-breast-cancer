"""ONE COMMAND FOR EVERYTHING: Excel sheet in, all steps and a conclusion out.

  Easiest:        python run_pipeline.py                 (a window opens; choose the Excel file)
  Or:             python run_pipeline.py data.xlsx       (results go to the folder data_results next to the file)
  With options:   python run_pipeline.py data.xlsx results --group Subtype --event "Disease-specific Survival status"

What it does (each step is its own script and writes its own Excel file, so each can be checked or re-run alone):
  step 1  read the sheet, sort and choose the vertex columns       -> step1_columns.xlsx
  step 2  vertex labels sigma                                       -> step2_vertex_labels.xlsx
  step 3  edge labels mu                                            -> step3_edge_labels.xlsx
  step 4  labelled fuzzy graph of every group (with a drawing)      -> step4_fuzzy_graphs.xlsx / .png
  step 5  degrees                                                   -> step5_degrees.xlsx
  step 6  four fuzzy topological indices + same-sequence check      -> step6_indices.xlsx / .png
  step 7  mortality and survival: death rates, Kaplan-Meier, Cox regression, C-index, other methods
  step 8  bootstrap with 500 resamples
  step 9  linear regression of the mortality on the indices, paired comparisons
  step 10 figures of all results                                    -> figures/ (PNG and EPS)
  step 11 everything in one workbook with a written conclusion      -> FINAL_RESULTS.xlsx, CONCLUSION.txt
Steps 7 to 10 are written for the TCGA breast cancer file of cBioPortal. For any other sheet they are left out and the
workbook holds steps 1 to 6.
If --group / --event are not given, a subtype column and a death-status column are found by name.
Python packages that are missing are installed at the start (internet needed the first time).
All options: python step1_select_columns.py -h
"""
import importlib.util, os, re, subprocess, sys, sysconfig, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
PACKAGES = {"numpy": (1, 24), "pandas": (2, 0), "scipy": (1, 10), "statsmodels": (0, 14), "matplotlib": (3, 7), "openpyxl": (3, 1)}     # oldest versions tested


def ensure_packages():
    """Install the packages that are missing for the Python that runs this file, then start the program again."""
    if sys.version_info < (3, 8):
        sys.exit("This program needs Python 3.8 or newer; this is Python %d.%d. Please install a newer Python from python.org." % sys.version_info[:2])
    from importlib.metadata import version
    def old(p):
        try: return tuple(int(x) for x in re.findall(r"\d+", version(p))[:2]) < PACKAGES[p]
        except Exception: return False
    missing = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
    outdated = [p for p in PACKAGES if p not in missing and old(p)]
    if not missing and not outdated: return
    py, quiet, names = sys.executable, {"stdout": subprocess.DEVNULL, "stderr": subprocess.DEVNULL}, ", ".join(missing + outdated)
    works = lambda: subprocess.call([py, "-c", "import " + ", ".join(PACKAGES)], **quiet) == 0
    managed = sys.prefix == sys.base_prefix and os.path.exists(os.path.join(sysconfig.get_path("stdlib"), "EXTERNALLY-MANAGED"))
    if managed or outdated:
        # the system does not allow packages in its own Python, or has old ones that other programs may need: use a private copy in the program folder
        env = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".venv")
        py = os.path.join(env, *(("Scripts", "python.exe") if os.name == "nt" else ("bin", "python")))
        if not os.path.exists(py) or subprocess.call([py, "--version"], **quiet): subprocess.call([sys.executable, "-m", "venv", "--clear", env])
        if not os.path.exists(py): sys.exit(f"These Python packages are missing or too old: {names}. Please install them and run the program again.")
    if not works():
        print(f"First start: installing the Python packages {names}. This can take a few minutes ...", flush=True)
        if subprocess.call([py, "-m", "pip", "--version"], **quiet): subprocess.call([py, "-m", "ensurepip", "--upgrade"], **quiet)
        subprocess.call([py, "-m", "pip", "install", "--disable-pip-version-check", "--prefer-binary", *PACKAGES])
        if not works():
            sys.exit("\nThe packages could not be installed. Check the internet connection and run the program again, or install them with:\n"
                     f'  "{py}" -m pip install {" ".join(PACKAGES)}\n'
                     f"If the internet works, this Python ({sys.version.split()[0]}) may not fit the packages: then use another Python, for example the 64-bit Python 3.13.")
        print("Packages installed.\n", flush=True)
    sys.exit(subprocess.call([py, os.path.abspath(__file__), *sys.argv[1:]]))


if __name__ == "__main__": ensure_packages()        # before the imports below, which need the packages
import step1_select_columns, step2_vertex_labels, step3_edge_labels, step4_fuzzy_graph, step5_degrees, step6_indices, step11_report

HERE = os.path.dirname(os.path.abspath(__file__))
TCGA = {"Diagnosis Age", "Aneuploidy Score", "TMB (nonsynonymous)", "MSIsensor Score", "Tumor Break Load",
        "American Joint Committee on Cancer Tumor Stage Code", "Neoplasm Disease Lymph Node Stage American Joint Committee on Cancer Code"}
SURVIVAL = {"Overall Survival (Months)", "Overall Survival Status", "Months of disease-specific survival", "Disease-specific Survival status",
            "Progress Free Survival (Months)", "Progression Free Status"}


def choose_file():
    try:
        import tkinter as tk
        from tkinter import filedialog
        root = tk.Tk(); root.withdraw()
        f = filedialog.askopenfilename(title="Choose the Excel sheet", filetypes=[("Excel, CSV, TSV or TXT", "*.xlsx *.xls *.csv *.tsv *.txt"), ("All files", "*.*")])
        root.destroy()
        if f: return f
    except Exception:
        pass
    try: return input("Path of the Excel file: ").strip().strip('"')
    except EOFError: return ""


def is_tcga(out):
    """True when step 1 chose the seven TCGA variables, the five PAM50 subtypes and the cancer death status."""
    import pandas as pd
    x = lambda n: pd.read_excel(os.path.join(out, "step1_columns.xlsx"), sheet_name=n)
    st = dict(x("Settings").astype(str).values)
    return (set(x("Vertices")["Source column"]) == TCGA and SURVIVAL <= set(x("All columns")["Column"]) and st["event column"] == "Disease-specific Survival status"
            and set(st["groups"].split("|")) == {"LumA", "LumB", "Her2", "Basal", "Normal"})


def statistics(a):
    """Steps 7 to 10, each in its own process."""
    res, fig = os.path.join(a.out, "statistics"), os.path.join(a.out, "figures"); os.makedirs(res, exist_ok=True); os.makedirs(fig, exist_ok=True)
    env = {**os.environ, "PYTHONUTF8": "1", "MPLBACKEND": "Agg", "CLINICAL_FILE": os.path.abspath(a.input), "CLINICAL_SHEET": a.sheet}
    for title, script, args in [("Step 7: mortality and survival", "step7_survival.py", [res]), ("Step 8: bootstrap, 500 resamples", "step8_bootstrap.py", [res]),
                                ("Step 9: regression and paired comparisons", "step9_regression.py", [res]), ("Check: steps 2 to 6 against steps 7 to 9", "check_consistency.py", [a.out]),
                                ("Step 10: figures", "step10_figures.py", [res, fig])]:
        t = time.time(); print(f"{title} ...", end=" ", flush=True)
        p = subprocess.run([sys.executable, os.path.join(HERE, script), *args], env=env, capture_output=True, text=True, encoding="utf-8")
        if p.returncode: sys.exit("\n" + p.stdout[-1500:] + p.stderr[-3000:])
        print(p.stdout.strip().splitlines()[-1] if script.startswith("check") else f"done in {time.time() - t:.0f} s")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"): sys.stdout.reconfigure(errors="replace")
    a = step1_select_columns.parser().parse_args()
    if not a.input:
        a.input = choose_file()
        if not a.input: sys.exit("No file chosen. The file can also be given in the command: python run_pipeline.py data.xlsx")
    step1_select_columns.main(a)
    for step in (step2_vertex_labels, step3_edge_labels, step4_fuzzy_graph, step5_degrees, step6_indices):
        step.main(a.out)
    if is_tcga(a.out): statistics(a)
    else: print("Steps 7 to 10 left out: the sheet does not have the TCGA breast cancer columns.")
    step11_report.main(a.out)
    print(f"\nDone. Open {os.path.join(a.out, 'FINAL_RESULTS.xlsx')} (first sheet = Conclusion).")
