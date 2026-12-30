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
  step 7  everything in one workbook with a written conclusion      -> FINAL_RESULTS.xlsx, CONCLUSION.txt
If --group / --event are not given, a subtype column and a death-status column are found by name.
All options: python step1_select_columns.py -h
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import step1_select_columns, step2_vertex_labels, step3_edge_labels, step4_fuzzy_graph, step5_degrees, step6_indices, step7_report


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


if __name__ == "__main__":
    a = step1_select_columns.parser().parse_args()
    if not a.input:
        a.input = choose_file()
        if not a.input: sys.exit("No file chosen.")
    step1_select_columns.main(a)
    for step in (step2_vertex_labels, step3_edge_labels, step4_fuzzy_graph, step5_degrees, step6_indices, step7_report):
        step.main(a.out)
    print(f"\nDone. Open {os.path.join(a.out, 'FINAL_RESULTS.xlsx')} (first sheet = Conclusion).")
