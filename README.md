# Fuzzy graphs from clinical data

A Python program that builds fuzzy graphs from a sheet of clinical data and computes fuzzy topological indices, and then compares the indices with patient mortality (survival, regression and bootstrap analysis). It is used here with the TCGA breast cancer data from cBioPortal, with one graph for all patients and one for each PAM50 subtype.

## Contents

| Folder | Content |
|---|---|
| `RUN_WINDOWS.bat` | Starts the program on Windows with a double-click |
| `code/` | The Python program |
| `data/` | TCGA breast cancer clinical data from cBioPortal, unchanged download |

## How to run

Python 3.8 or newer is needed, on Windows, macOS or Linux.

**On Windows**

1. Download everything (on GitHub: Code, Download ZIP) and unzip the whole folder.
2. Double-click `RUN_WINDOWS.bat`. You can also open `code/run_pipeline.py` in an editor such as VS Code and press Run.
3. A window opens. Choose your cBioPortal file (`.xlsx`, `.csv` or `.tsv`), for example the one from `data/`.

**In the browser, without downloading anything (GitHub Codespaces)**

1. Sign in to GitHub. On the page of this repository press Code, then the tab Codespaces, then "Create codespace on main".
2. Wait for the terminal at the bottom, paste this line and press Enter:

```
python code/run_pipeline.py data/brca_tcga_pan_can_atlas_2018_clinical_data.tsv results
```

3. When "Done" appears, the results are in the folder `results` on the left. Right-click `FINAL_RESULTS.xlsx` and choose Download to open it in Excel.

No window opens there to choose a file, so the file is given in the line. For your own file, drag it into the file list on the left and write its name in place of `data/...tsv`.

**In a terminal, on any system**

```
python code/run_pipeline.py
```

The same window opens. The file can also be given directly: `python code/run_pipeline.py my_file.xlsx my_results`.

The first time, the program installs the Python packages that are missing (numpy, pandas, scipy, statsmodels, matplotlib, openpyxl), so the internet is needed. Then it does everything by itself in about one to three minutes.

`run_pipeline.py` is the only file to run. The other files in `code/` are its parts.

## What you get

The results are written next to the chosen file, in a folder with the name of the file plus `_results` (or in the folder you name). Close `FINAL_RESULTS.xlsx` in Excel before running the same file again.

| Output | Content |
|---|---|
| `FINAL_RESULTS.xlsx` | All results in one workbook, one sheet per table, with the figures. The first sheet is a written conclusion |
| `CONCLUSION.txt` | The same conclusion as text |
| `step4_fuzzy_graphs.png`, `.eps` | The labelled fuzzy graphs; weak edges are dashed |
| `figures/` | The other figures (PNG and EPS): labels and degrees, index agreement, death profile, survival curves, regression, bootstrap, edge stability, patient scores |
| `step1_...xlsx` to `step6_...xlsx`, `statistics/` | The numbers of every single step |

## Method in short

1. **Membership.** Each value becomes a degree between 0 and 1 by its mid-rank percentile among all patients.
2. **Vertex label.** σ(v) is the mean membership of a patient group.
3. **Edge label.** μ(u,v) = min(σ(u), σ(v)) · |ρ(u,v)|, where ρ is the Spearman correlation within the group.
4. **Degree.** d(v) is the sum of the labels of the edges at v.
5. **Index.** The sum over all edges of σ(u) σ(v) μ(u,v) F(d(u), d(v)), for four choices of F: Randić 1/√(xy), harmonic 2/(x+y), product-connectivity Gourava 1/√((x+y)xy) and modified second Zagreb 1/(xy). These four were selected from a wider screening because they match the cancer death ranking of the subtypes, so the p-value of that match is not adjusted for the selection.
6. **Mortality and survival.** Rank agreement of the indices with the death rates of the subtypes, Kaplan-Meier estimates, log-rank test, Cox regression, and patient-level scores tested on held-out patients (C-index).
7. **Bootstrap.** 500 resamples show how stable the indices and the edges are, compared with a crisp network, a mean profile and Cox regression.
8. **Regression.** Linear regression of the mortality of the subtypes on each index.

Survival data are never used to build the graphs.

## Program files

| File | Purpose |
|---|---|
| `run_pipeline.py` | The one command that runs all steps |
| `step1_select_columns.py` | Reads the sheet and chooses the vertex columns |
| `step2_vertex_labels.py` | Vertex labels σ |
| `step3_edge_labels.py` | Edge labels μ |
| `step4_fuzzy_graph.py` | Fuzzy graph of each group, with drawing |
| `step5_degrees.py` | Degrees |
| `step6_indices.py` | The four indices and their order against the death rates |
| `step7_survival.py` | Mortality, survival, Cox regression, C-index, other methods |
| `step8_bootstrap.py` | 500 bootstrap resamples |
| `step9_regression.py` | Linear regression and paired comparisons |
| `step10_figures.py` | Figures |
| `step11_report.py` | The workbook and the written conclusion |
| `check_consistency.py` | Checks that steps 2 to 6 and steps 7 to 9 use the same numbers |
| `fuzzy_core.py`, `fuzzy_tcga.py` | Shared formulas |

Steps 7 to 10 are written for the TCGA breast cancer file in `data/`. With any other sheet the program leaves them out and gives the results of steps 1 to 6.

## Data source

`brca_tcga_pan_can_atlas_2018_clinical_data.tsv` holds the clinical data of the study **Breast Invasive Carcinoma (TCGA, PanCancer Atlas)**: 1,084 patients, 63 columns. It is the unchanged download from [cBioPortal](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018) (study identifier `brca_tcga_pan_can_atlas_2018`).

### Terms of use

* cBioPortal states that, unless otherwise noted, its data are available under the [Open Database License (ODbL) v1.0](https://opendatacommons.org/licenses/odbl/1-0/), provided that the original studies are attributed ([cBioPortal FAQ](https://docs.cbioportal.org/user-guide/faq/)). This file stays under those terms. The licence of the code does not apply to it.
* The data are public and de-identified. Do not try to identify individual participants ([GDC data access policies](https://gdc.cancer.gov/access-data/data-access-policies)).

### Please cite

* K. A. Hoadley et al., Cell-of-origin patterns dominate the molecular classification of 10,000 tumors from 33 types of cancer, *Cell* 173 (2018) 291-304.
* E. Cerami et al., The cBio cancer genomics portal, *Cancer Discovery* 2 (2012) 401-404.
* J. Gao et al., Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal, *Science Signaling* 6 (2013) pl1.

The data were generated by the TCGA Research Network: https://www.cancer.gov/tcga

## Licence

The code is released under the [MIT License](LICENSE): anyone may use, change and share it, as long as the copyright notice is kept. The licence covers the code only. The cBioPortal/TCGA data file in `data/` stays under its own terms, given above.

### Reproducibility
Data sourced from public TCGA studies via cBioPortal (see study ID in scripts).
