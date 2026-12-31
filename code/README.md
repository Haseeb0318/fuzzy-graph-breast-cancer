# Fuzzy graph pipeline: from an Excel sheet to fuzzy topological indices

## Quick start (one Excel sheet in, everything out)

```
python run_pipeline.py                # a window opens: choose the Excel sheet
python run_pipeline.py data.xlsx      # or give the file (.xlsx, .csv, .tsv or .txt); results go to data_results/ next to it
```

Missing Python packages are installed at the first start (internet needed).

Open `FINAL_RESULTS.xlsx`. Its first sheet, **Conclusion**, says in words:

* which columns were chosen and why
* the groups
* σ, the strongest μ edge and the hub vertex of each fuzzy graph
* which indices give the same sequence as the death rate

The other sheets hold every step's numbers and the figures. The same conclusion is saved as `CONCLUSION.txt`. You do not need to name any columns: the subtype column and the death-status column are found by name. You can still give them with `--group` and `--event`.

## Design: linked steps, one run command

The program is split into eleven small scripts. Each script reads the Excel files that the earlier steps wrote, and then writes an Excel file of its own. `run_pipeline.py` runs them all in order with one command. Steps 1 to 6 share the formulas in `fuzzy_core.py`, steps 7 to 10 those in `fuzzy_tcga.py`, and `check_consistency.py` confirms on every run that both give the same numbers.

Most reproducible-research guides and workflow tools recommend this layout:

* Sandve et al. 2013, *Ten simple rules for reproducible computational research* (PLoS Comput Biol 9:e1003285), says to keep intermediate results in standard formats and to keep the raw data behind every figure.
* Wilson et al. 2017, *Good enough practices in scientific computing* (PLoS Comput Biol 13:e1005510), says to split a program into small functions, avoid duplicated code, and give one command that runs everything.
* Workflow managers such as Snakemake (Mölder et al. 2021, F1000Research 10:33) chain steps through the files each step writes.

What this gives you:

* Each step's Excel file can be checked by hand, for example the worked example of h in step 2, or the check that μ ≤ min σ in step 3.
* You can re-run one step alone. For example, after a new index is added to `fuzzy_core.py`, only step 6 needs to run again.

A single long script would hide the intermediate results. Separate programs with copied formulas could drift apart over time. This design avoids both problems.

## Steps

| Step | Script | What it does | Output |
|---|---|---|---|
| 1 | `step1_select_columns.py` | Reads any .xlsx or .csv file and checks every column. It sorts the columns and picks the vertex columns automatically (rules below). | `step1_columns.xlsx` |
| 2 | `step2_vertex_labels.py` | Vertex labels. h = (L + (E+1)/2)/N is the mid-rank percentile, and σ(v) is the mean of h within each group. | `step2_vertex_labels.xlsx` |
| 3 | `step3_edge_labels.py` | Edge labels. ρ is the Spearman correlation within each group, and μ(u,v) = min(σ(u), σ(v))·\|ρ\|. | `step3_edge_labels.xlsx` |
| 4 | `step4_fuzzy_graph.py` | Builds and draws the labelled fuzzy graph of each group, with CONN and the edge type (α-strong, β-strong or δ). | `step4_fuzzy_graphs.xlsx`, `.png` |
| 5 | `step5_degrees.py` | Degrees. d(v) = Σ μ(u,v), checked against Σ d = 2S. | `step5_degrees.xlsx` |
| 6 | `step6_indices.py` | Computes the four fuzzy indices (Randić, harmonic, product-connectivity Gourava, modified second Zagreb) Σ σ(u)σ(v)μ(uv)F(d(u),d(v)), plus Order and Size. If an event column is given, it also runs the sequence check (below). | `step6_indices.xlsx`, `step6_sequence_check.png` |
| 7 | `step7_survival.py` | Death rates, Kaplan-Meier, log-rank test, rank agreement, Cox regression, held-out C-index, comparison with other methods. | `statistics/` |
| 8 | `step8_bootstrap.py` | 500 bootstrap resamples: stability of the indices and of the edges. | `statistics/` |
| 9 | `step9_regression.py` | Linear regression of the mortality on the indices, paired comparisons of the methods. | `statistics/` |
| 10 | `step10_figures.py` | Figures of steps 7 to 9, labels and degrees. | `figures/` (PNG and EPS) |
| 11 | `step11_report.py` | Collects every step into one workbook and writes the conclusion. | `FINAL_RESULTS.xlsx`, `CONCLUSION.txt` |

Steps 7 to 10 run when step 1 finds the TCGA breast cancer columns of cBioPortal and chooses the seven usual variables. For any other sheet they are left out.

**Sequence check.** The groups are ranked by event rate and by each index. The sheet reports Spearman r_s with an exact permutation p. The four indices were selected from a wider screening on the TCGA data, and p is not adjusted for this selection. An index marked "Same sequence" (shown in bold green) orders the groups exactly as the event rate does.

### How step 1 picks the columns

The first rule that applies decides each column:

1. Columns you name yourself are handled first.
2. ID and administrative columns are dropped.
3. Outcome, follow-up and date columns are set aside. They are never used to build a graph. ER, PR and HER2 status are not treated as outcomes.
4. Treatment columns are dropped.
5. Columns with more than 30% missing are dropped.
6. Text that cannot be read as numbers is dropped. Stage codes are kept and converted: T1 and T2a become 1 and 2, N0 to N3 become 0 to 3, and TX or NX count as missing.
7. Columns with too little spread are dropped. That means one value for everyone, one value in at least 90% of patients, or a coefficient of variation below 0.2.
8. Gene-expression signature scores (for example the hypoxia scores) are dropped. When one measurement appears under two names, only the preferred one is kept: Aneuploidy Score over Fraction Genome Altered, TMB over Mutation Count, and MSIsensor over MSI MANTIS.
9. The remaining candidates are sorted by missing %, least missing first. A candidate is dropped as a duplicate if |ρ| ≥ 0.9 with a column already kept.
10. The first `--n-vars` candidates become the vertices (7 by default).

Text files (.csv, .tsv, .txt) are read with the separator (tab, comma or semicolon) that splits the header line into the most columns.

The sheet "All columns" gives the decision and the reason for every column. To override the automatic choice, use `--columns`, `--keep` or `--drop`.

## How to run

```
python run_pipeline.py INPUT.xlsx OUTFOLDER --group Subtype --event "Disease-specific Survival status"
python step6_indices.py OUTFOLDER          # re-run one step alone
```

Options:

* `--id`: patient ID column.
* `--group`: column that splits patients into one graph per group.
* `--groups "LumA|LumB|..."`: which groups to use.
* `--event`: outcome column, used only for the sequence check.
* `--event-positive "Died of Disease"`: which values count as an event.
* `--n-vars 7`: number of vertex columns.
* `--columns "A|B|C"`: choose the vertex columns yourself.
* `--names "a|b|c"`: short names for the vertices.
* `--keep`, `--drop`: always keep or always drop these columns.
* `--max-missing 30`: missing % above which a column is dropped.
* `--dup-rho 0.9`: |ρ| at or above which a column counts as a duplicate.
* `--sheet`: which sheet of the Excel file to read.
