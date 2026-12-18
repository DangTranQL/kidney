# RCC causal ML — analysis pipeline

New here? Start with **[WALKTHROUGH.md](WALKTHROUGH.md)** — what every notebook does and why.
Findings and interpretation: **[REPORT.md](REPORT.md)**.
Candidate cohorts to add: **[DATASETS.md](DATASETS.md)**.

## Run

Notebooks in `src/`, run in order on the existing **`kidney`** conda environment
(Python 3.11: econml, lifelines, scikit-survival, pydeseq2, gseapy, pyxlsb). Select that
kernel in VS Code / Jupyter, then run each notebook top to bottom:

| notebook | what it does | runtime |
|---|---|---|
| `00_build_tcga.ipynb` | TCGA clinical + expression tables (GDC/STAR) | ~2 min |
| `01_build_javelin.ipynb` | JAVELIN patient table + expression + mutations | ~2 min |
| `01b_build_checkmate.ipynb` | CheckMate 009/010/025 patient table + expression | ~2 min |
| `02_signatures.ipynb` | harmonised signature layer for all three cohorts | ~2 min |
| `03_q1_cross_cohort.ipynb` | Q1 three-cohort portability + model transfer | ~3 min |
| `04_q2_hte.ipynb` | Q2 heterogeneity in JAVELIN (ave+axi vs sunitinib) | ~12 min |
| `04b_q2_checkmate.ipynb` | Q2 replication in CheckMate 025 (nivo vs everolimus) + transfer test | ~8 min |
| `05_q3_progression.ipynb` | Q3 DE, Cox screen, GSEA, mediation, external checks | ~18 min |
| `06_causal_dag.ipynb` | DAG figure + edge list (needs Graphviz on PATH) | seconds |

Each notebook starts with a bootstrap cell that puts `src/` on `sys.path` and makes it the
working directory, so they run whether the kernel starts in `src/` or in the project root.

Two plain modules stay as `.py` because they are imported, not executed:

- `src/common.py` — paths, signature definitions, RMST helpers (imported by every notebook)
- `src/xlsb2csv.py` — one-off CLI converter for JAVELIN's `.xlsb` supplement
- `src/xlsx2csv.py` — one-off CLI converter for CheckMate's `.xlsx` supplements

Figures are written to `results/figures/` rather than shown inline (`matplotlib.use("Agg")`);
to see them in the notebook, drop that line from the imports cell.

## Layout

```
data/
  tcga/biolinks/      TPM, counts, sample clinical    (STAR, GENCODE v36)
  javelin101/         javelin101.xlsb + csv/          (21 supplementary sheets)
  checkmate/          Braun 2020 Tables S1-S4 + csv/   (CheckMate 009/010/025)
  derived/            analysis-ready tables (built by 00-02)
results/tables/       all result CSVs
results/figures/      all figures
results/_legacy_xena/ archived outputs of the retired Xena layer
```

## Derived files worth knowing about

| file | contents |
|---|---|
| `data/derived/tcga_features.csv` | 533 patients × clinical + 53 signature scores |
| `data/derived/javelin_features.csv` | 885 patients × arm, PFS, trial biomarkers + the same 53 signatures |
| `data/derived/checkmate_features.csv` | 311 patients × arm, PFS **and OS**, IMDC risk, mutations + the same 53 signatures |
| `data/derived/checkmate_cate.csv` | per-patient CATE in CheckMate, incl. the JAVELIN-transferred prediction |
| `data/derived/javelin_cate.csv` | per-patient cross-fitted CATE (months of RMST gained) |
| `data/derived/javelin_mutations.pkl` | 18,241 genes × 738 patients, 0/1 — **not yet used** |
| `data/derived/harmonised_features.csv` | the feature list that is comparable across cohorts |

## Conversion note

`javelin101.xlsb` is a binary workbook; `src/xlsb2csv.py`-style conversion is baked into the
pipeline via `pyxlsb`. Sheets S13 (expression) and S21 (mutations) are ~240 MB and ~190 MB
uncompressed and take a few minutes to convert; the CSVs under `data/javelin101/csv/` are kept
so this only happens once.
