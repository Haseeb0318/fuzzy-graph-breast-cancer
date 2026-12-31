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
  step 6  26 fuzzy topological indices + same-sequence check        -> step6_indices.xlsx / .png
  step 7  mortality and survival: death rates, Kaplan-Meier, Cox regression, C-index, other methods
  step 8  bootstrap with 500 resamples
  step 9  linear regression of the mortality on the indices, paired comparisons
  step 10 figures of all results                                    -> figures/ (PNG and EPS)
  step 11 everything in one workbook with a written conclusion      -> FINAL_RESULTS.xlsx, CONCLUSION.txt
Steps 7 to 10 are written for the TCGA breast cancer file of cBioPortal. For any other sheet they are left out and the
workbook holds steps 1 to 6.
If --group / --event are not given, a subtype column and a death-status column are found by name.
All options: python step1_select_columns.py -h
"""
import os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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
    return input("Path of the Excel file: ").strip().strip('"')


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
        if not a.input: sys.exit("No file chosen.")
    step1_select_columns.main(a)
    for step in (step2_vertex_labels, step3_edge_labels, step4_fuzzy_graph, step5_degrees, step6_indices):
        step.main(a.out)
    if is_tcga(a.out): statistics(a)
    else: print("Steps 7 to 10 left out: the sheet does not have the TCGA breast cancer columns.")
    step11_report.main(a.out)
    print(f"\nDone. Open {os.path.join(a.out, 'FINAL_RESULTS.xlsx')} (first sheet = Conclusion).")
