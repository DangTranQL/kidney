# RCC causal ML — analysis pipeline

New here? Start with **[WALKTHROUGH.md](WALKTHROUGH.md)** — what every notebook does and why.
Findings and interpretation: **[REPORT.md](REPORT.md)**.

## Run

Notebooks in `src/`, run in order on the existing **`kidney`** conda environment
(Python 3.11: econml, lifelines, scikit-survival, pydeseq2, gseapy, pyxlsb). Select that
kernel in VS Code / Jupyter, then run each notebook top to bottom:

| notebook | what it does | runtime |
|---|---|---|
| `00_build_tcga.ipynb` | TCGA tables from both pipelines, cross-platform concordance | ~4 min |
| `01_build_javelin.ipynb` | JAVELIN patient table + expression + mutations | ~2 min |
| `02_signatures.ipynb` | harmonised signature layer for both cohorts | ~1 min |
| `03_q1_cross_cohort.ipynb` | Q1 portability + model transfer | ~2 min |
| `04_q2_hte.ipynb` | Q2 treatment-effect heterogeneity | ~12 min |
| `05_q3_progression.ipynb` | Q3 DE, Cox screen, GSEA, mediation | ~18 min |
| `06_causal_dag.ipynb` | DAG figure + edge list (needs Graphviz on PATH) | seconds |

Each notebook starts with a bootstrap cell that puts `src/` on `sys.path` and makes it the
working directory, so they run whether the kernel starts in `src/` or in the project root.

Two plain modules stay as `.py` because they are imported, not executed:

- `src/common.py` — paths, signature definitions, small helpers (imported by every notebook)
- `src/xlsb2csv.py` — one-off CLI converter for the `.xlsb` supplement

Figures are written to `results/figures/` rather than shown inline (`matplotlib.use("Agg")`);
to see them in the notebook, drop that line from the imports cell.

## Layout

```
data/
  tcga/xena/          HiSeqV2.gz, probemap            (RSEM log2, hg19)
  tcga/biolinks/      TPM, counts, sample clinical    (STAR, GENCODE v36)
  javelin101/         javelin101.xlsb + csv/          (21 supplementary sheets)
  derived/            analysis-ready tables (built by 00-02)
results/tables/       all result CSVs
results/figures/      all figures
```

## Derived files worth knowing about

| file | contents |
|---|---|
| `data/derived/tcga_features.csv` | 533 patients × clinical + 52 signature scores (both pipelines) |
| `data/derived/javelin_features.csv` | 885 patients × arm, PFS, trial biomarkers + the same 52 signatures |
| `data/derived/javelin_cate.csv` | per-patient cross-fitted CATE (months of RMST gained) |
| `data/derived/javelin_mutations.pkl` | 18,241 genes × 738 patients, 0/1 — **not yet used** |
| `data/derived/harmonised_features.csv` | the feature list that is comparable across cohorts |

## Conversion note

`javelin101.xlsb` is a binary workbook; `src/xlsb2csv.py`-style conversion is baked into the
pipeline via `pyxlsb`. Sheets S13 (expression) and S21 (mutations) are ~240 MB and ~190 MB
uncompressed and take a few minutes to convert; the CSVs under `data/javelin101/csv/` are kept
so this only happens once.
