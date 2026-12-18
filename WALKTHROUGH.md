# How this pipeline works — and why it works this way

A guide to the code in [src/](src/). Every step is written as:

> **What it does** → **Why it's there** → **What breaks without it**

*Findings are in [REPORT.md](REPORT.md). How to run things is in [README.md](README.md).
This file is about the reasoning.*

---

# Part I — Why the pipeline is shaped like this

## 1. The one-minute version

Seven notebooks, run in order.

```
   RAW DOWNLOADS                BUILD                 ANALYSE             SYNTHESISE
 ┌─────────────────┐        ┌──────────────┐
 │ TCGA biolinks   │───────▶│ 00_build_    │──┐
 │ (STAR, v36)     │        │    tcga      │  │
 ├─────────────────┤        └──────────────┘  │   ┌──────────────┐   ┌───────────────┐
 │ JAVELIN 101     │        ┌──────────────┐  ├──▶│ 02_          │──▶│ 03_q1_cross_  │ Q1
 │ (.xlsb, 21 tabs)│───────▶│ 01_build_    │──┤   │  signatures  │   │   cohort      │
 ├─────────────────┤        │    javelin   │  │   └──────────────┘   ├───────────────┤
 │ CheckMate       │        └──────────────┘  │          │          │ 04_q2_hte     │ Q2a
 │ (.xlsx, S1-S4)  │        ┌──────────────┐  │          │          ├───────────────┤
 └─────────────────┘───────▶│ 01b_build_   │──┘          │          │ 04b_q2_       │ Q2b
                            │   checkmate  │             │          │   checkmate   │
                            └──────────────┘             │          ├───────────────┤
                                                         └─────────▶│ 05_q3_        │ Q3
                                                                    │  progression  │
                                                                    └───────┬───────┘
                                                                            ▼
                                                                    ┌───────────────┐
                                                                    │ 06_causal_dag │
                                                                    └───────────────┘
      data/derived/*.pkl,*.csv  ──────────────▶  results/tables/*.csv + results/figures/*.png
```

**`00`–`02` are the build.** They turn three messy downloads into three clean tables that
describe the same 53 biological features in every cohort. Nothing is answered here; this
stage exists purely to make the cohorts comparable.

**`03`–`05` are your three questions.** Q2 has two notebooks because there are two randomised
trials: `04` runs it on JAVELIN, `04b` replicates it on CheckMate and tests whether the JAVELIN
model transfers. That replication turns out to be the most informative result in the project.

**`06` is the summary**: the causal graph that the three answers jointly support.

Everything is file-to-file. Each notebook reads files, writes files, prints a log. Nothing
passes through memory between notebooks, so any notebook can be re-run alone once the ones
before it have run once.

---

## 2. What you actually have, and what it forces

| | TCGA-KIRC | JAVELIN Renal 101 | CheckMate 009/010/025 |
|---|---|---|---|
| n | 533 tumours + 72 normals | 885 randomised (726 RNA-seq) | 1006 (311 RNA-seq, 250 randomised) |
| Design | observational | **randomised** phase III | **randomised** phase III (CM-025) |
| Patients | mostly stage I–III, resected | 1st-line metastatic | **2nd+ line, refractory** |
| Endpoint | overall survival (175 deaths) | PFS (422 events) | **PFS *and* OS** |
| Treatment | **not recorded at all** | avelumab+axitinib vs sunitinib | **nivolumab vs everolimus** |
| Normal tissue | yes, 72 matched pairs | none | none |
| Risk score | no | no | **IMDC and MSKCC** |

These rows are not trivia — each one closes off or opens up an entire class of analysis.

**TCGA has no treatment column.** Not "has it but messy" — it isn't there. So *no* question
about therapy can be asked of TCGA, however clever the method. Any claim about treatment must
come from JAVELIN.

**JAVELIN is randomised.** This is the single most valuable property in the whole project.
Randomisation means the two arms are comparable *by construction*, so a difference between them
is caused by the treatment. You need no assumptions about confounding — you simply have the
answer. Nowhere else in this project is that true.

**Neither trial has normal tissue or a stage range.** Everyone is already metastatic. So you
cannot watch disease advance in them. "What changes as cancer progresses" can only be asked
where there is healthy tissue to compare against and a spread of stages — i.e. TCGA.

**The two trials differ on every axis, which is the point.** JAVELIN is 1st-line with a
VEGFR-TKI on both arms; CheckMate is refractory with PD-1 monotherapy against an mTOR inhibitor.
Having two randomised trials that are *not* replicates lets you ask something a single trial
cannot: is a benefit model capturing biology, or capturing the particular drug pair it was
fitted on? (Answer, from `04b`: the latter.)

> **A removed cohort.** This project also held the legacy UCSC Xena TCGA matrix (RSEM/hg19,
> pre-GDC). It was never a source of expression values — only a *measurement replicate*, the
> same 533 tumours processed by different software, used to score how much of a signal is really
> just the aligner. It was dropped on 2026-12-18 as outdated. That filter turned out to be
> non-binding, and dropping it fixed a bug: the legacy annotation's deprecated symbol `IL8` was
> keeping `CXCL8` out of the whole analysis. Details in [REPORT.md](REPORT.md#what-dropping-xena-changed);
> archived outputs in [results/_legacy_xena/](results/_legacy_xena/).

So the three questions map onto the data with no choice involved:

| Your question | Where it can be answered | Why |
|---|---|---|
| Q1 — which features predict across cohorts? | both | it *is* the cross-cohort question |
| Q2 — who benefits from which therapy? | **the two trials only** | they are the only cohorts with treatment, and both are randomised |
| Q3 — what drives progression? | **TCGA only** (checked in both trials) | it's the only cohort with normal tissue and a stage range |

And one hard rule falls out: **these cohorts can never be pooled.** TCGA patients are mostly
early-stage and untreated; JAVELIN patients are all 1st-line metastatic; CheckMate patients have
already failed prior therapy. Any absolute number (a risk, a survival time) means something
different in each. So every cross-cohort claim in this project is about **direction and rank**,
never magnitude.

---

## 3. The six mistakes this pipeline is built to avoid

Most of the code that looks like overhead is a defence against one of these. If you understand
these, the design stops looking fussy.

1. **Mistaking a software artefact for biology.** → gene-symbol collapsing and the
   protein-coding/expression filters (`00`); previously also a cross-pipeline reliability check,
   now retired with Xena.
2. **Mistaking "correlates with survival" for "causes".** → the mediation split and the
   evidence ladder (`05`), and the DAG (`06`).
3. **Mistaking prognosis for prediction.** A marker telling you a patient does badly is *not* a
   marker telling you which drug to give them. → JAVELIN arms are always analysed separately
   (`03`), and treatment effects are only ever `arm × feature` interactions (`04`).
4. **Mistaking an overfit model for discovered heterogeneity.** A flexible model will *always*
   output a spread of predictions. → cross-fitting everywhere, plus the five-test validation
   battery in `04`.
5. **Mistaking batch effects for a shared signal.** → the z-score-within-cohort recipe (`02`),
   which is the thing that makes the cohorts comparable at all.
6. **Mistaking a result from one trial for a general law.** → `04b`, which re-runs the entire
   Q2 analysis on a second randomised trial and reports the failure rather than burying it.

---

## 4. Five terms, once

| Term | Plain meaning |
|---|---|
| **Cox model / hazard ratio (HR)** | Regression for "time until something happens", which handles patients who haven't had the event yet. HR 0.65 = "one standard deviation more of this feature ⇒ 35% lower risk at any moment". Above 1 = worse. |
| **z-score of an effect** | log(HR) ÷ its standard error — a signed measure of *evidence strength*. Used instead of HR whenever comparing **across** cohorts, because HR magnitude depends on follow-up and endpoint but the z-score's sign and rank do not. |
| **RMST** | Restricted Mean Survival Time: "average progression-free months over the first 18 months, capped at 18". Unlike median PFS, it gives a number for every patient and reads in months, so a treatment effect becomes "+2.1 months" instead of "HR 0.69". |
| **CATE** | Conditional Average Treatment Effect — the predicted benefit **for one specific patient** given their features, rather than one average for everyone. This is the whole output of Q2. |
| **Cross-fitting** | Every patient's prediction comes from a model trained without that patient. It is the difference between "my model found subgroups" and "my model memorised noise". |

---

# Part II — The build (`00`–`02`)

Goal of this whole stage: end up with three tables, one per cohort, with the **same 53 feature
columns**, where column *k* means the same biological thing in all of them. Nothing is concluded
here.

---

## `00_build_tcga.ipynb` — one clean patient table

*~4 min* · in: `TCGA_KIRC_TPM.csv`, `TCGA_KIRC_samples_clinical.csv`, `HiSeqV2.gz` + probemap
· out: `tcga_expr_log2tpm_tumor.pkl`, `_normal.pkl`, `tcga_clinical.csv`

### Step 1 — Construct the survival endpoint

**What.** Build two columns from three: if the patient died, `OS_months = days_to_death` and
`OS_event = 1`; if not, `OS_months = days_to_last_follow_up` and `OS_event = 0`. Then map
stage/grade/T/N/M from text to integers.

**Why.** TCGA has no "survival" column. Survival analysis needs exactly two numbers per
patient — how long we watched them, and whether the event happened before we stopped watching.
Patients still alive are *censored*: they carry real information ("alive at 60 months") and the
Cox model is specifically designed to use it.

**Without it.** The usual shortcut is to analyse only patients with a recorded death. That
deletes two-thirds of the cohort and biases every estimate, because the people you keep are
exactly the ones who did badly.

### Step 2 — Clean the expression matrix

**What.** Four operations in sequence: keep protein-coding genes → collapse duplicate gene
symbols by keeping the copy with the highest mean → `log2(TPM + 1)` → drop genes expressed in
fewer than 10% of tumours.

**Why, one at a time:**

- *Protein-coding only.* Your 52 features are defined as protein-coding gene symbols. The other
  ~40,000 rows (lncRNAs, pseudogenes, antisense transcripts) cannot contribute to any of them,
  but they do inflate every multiple-testing correction in `05`, making real hits harder to find.
- *Collapse duplicates.* The file is indexed by Ensembl ID, and several Ensembl IDs map to the
  same gene symbol. Highest-mean picks the dominant transcript.
- *log2(TPM+1).* Expression is extremely right-skewed — a handful of genes are thousands of
  times more abundant than the rest. Correlations and linear models on raw TPM are dominated by
  those few genes. The `+1` keeps `log(0)` from appearing.
- *10% expression filter.* A gene that is zero in 90% of samples has a correlation driven
  entirely by *which* samples happen to be non-zero. These produce spectacular-looking,
  completely spurious hits.

**Without it.** `expr.loc["KDR"]` silently returns a DataFrame instead of a Series (duplicate
symbols), and downstream code either crashes or — worse — quietly averages the wrong things.

That is the whole notebook: a clean patient table and a clean expression matrix. It used to
have two further steps — loading the legacy Xena pipeline and measuring per-gene agreement
between the two — which are now retired (see the note in Part I §2).

---

## `01_build_javelin.ipynb` — the trial supplement, assembled and verified

*~2 min* · in: `javelin101.xlsb` (21 sheets) · out: `javelin_patients.csv`,
`javelin_expr_log2tpm.pkl`, `javelin_mutations.pkl`, `javelin_km_sanity_check.csv`

### Step 1 — Convert the workbook

**What.** `.xlsb` is a *binary* Excel format that `pandas` cannot open. `src/xlsb2csv.py` streams
each sheet to CSV with `pyxlsb`, and the CSVs are kept under `data/javelin101/csv/`.

**Why cache them.** Two sheets (expression, mutations) are ~240 MB and ~190 MB uncompressed and
take minutes to decode. Doing it once and caching means re-running `01` is a two-minute job
rather than a ten-minute one.

### Step 2 — Join the sheets

**What.** `read_sup()` reads each supplementary sheet and joins them on patient ID.

**Why.** The sheets are separate assays on overlapping patient sets — clinical outcomes here,
pathway scores there, PD-L1 IHC somewhere else. One patient-level table is what every later
notebook expects.

### Step 3 — Encode treatment and the event flag

```python
clin["arm"]       = (clin["TRT01P"] == "Avelumab+Axitinib").astype(int)  # 1 = ave+axi
clin["PFS_event"] = (clin["PFS_P_CNSR"] == 0).astype(int)   # CDISC: CNSR 1 = CENSORED
```

**Why this deserves its own step.** The second line inverts a column. Clinical trial data follows
the CDISC standard, where `CNSR = 1` means **censored** — the opposite of the `event = 1`
convention that `lifelines` and every survival library expect.

**Without it.** Nothing errors. The analysis runs perfectly and reports that the experimental
arm is *worse*. A sign error here silently inverts every single result downstream.

### Step 4 — Prove the wiring is correct

**What.** Before anything else runs, re-derive the trial's published primary result from scratch.

| arm | n | events | median PFS | log-rank p |
|---|---|---|---|---|
| Avelumab+Axitinib | 441 | 188 | **12.45 mo** | 5.4×10⁻⁶ |
| Sunitinib | 444 | 234 | **8.38 mo** | |

Published in *Nature Medicine*: 13.8 vs 8.4 months. The small gap is the biomarker
subpopulation and the data cut.

**Why this is the most important cell in the build.** It is the only point in the entire project
where you have an **externally known correct answer**. If the ID join were wrong, or the arm
labels swapped, or the censoring inverted (step 3), this table would come out wrong — and you'd
find out in two minutes rather than after a week of modelling. It is a smoke test for the whole
pipeline, not a result.

### Step 5 — The sheet that is deliberately thrown away

Sheet S20 (FCGR genotypes) contains 739 patient IDs in exactly the same 33-character format as
the clinical table — and **zero** of them match. It was anonymised in a different namespace and
cannot be linked to anything. It is excluded, with the reason written in-code so it doesn't look
like an oversight.

---

## `01b_build_checkmate.ipynb` — the second trial

*~2 min* · in: Braun 2020 Tables S1–S4 (converted to CSV by `src/xlsx2csv.py`)
· out: `checkmate_patients.csv`, `checkmate_expr.pkl`, `checkmate_ssgsea.pkl`,
`checkmate_km_sanity_check.csv`

### Why this cohort and not another

Almost every RCC trial transcriptome is controlled-access (see [DATASETS.md](DATASETS.md)).
Braun et al. published theirs as open supplementary files, and — more importantly — it is **not
a replicate of JAVELIN**. Different experimental drug, different control drug, different line of
therapy, different primary endpoint. That is what makes it a test rather than a repetition.

### Step 1 — Convert the workbook once

Table S4 is a 111 MB `.xlsx` with four sheets (expression, ssGSEA, CIBERSORTx, ERV).
`src/xlsx2csv.py` converts it once to `data/checkmate/csv/`; re-reading the workbook on every
run would cost minutes. Same pattern as JAVELIN's `.xlsb`.

### Step 2 — Encode the arm and the event flag

**The trap.** JAVELIN follows CDISC, where `CNSR == 0` is the event. **CheckMate's table is
inverted — here `CNSR == 1` is the event.**

**Why it matters.** Read it the JAVELIN way and CheckMate reports 123 OS events instead of 283;
median OS becomes 57 months in both arms and the trial's result disappears. Nothing errors.

**How it was caught — not by inspection, by the sanity check.** Which is the whole argument for
having one.

### Step 3 — Prove the wiring, again

Reproduce the published CM-025 result before trusting anything:

| endpoint | reproduced here | published |
|---|---|---|
| OS | nivolumab **25.99** vs everolimus **19.68** mo, p = 4×10⁻⁴ | 25.0 vs 19.6, HR 0.73 |
| PFS | 3.94 vs 4.60 mo | 4.6 vs 4.4, not significant |

The cell `assert`s the OS medians land in the published range, so the notebook fails loudly if
the convention is ever changed back.

**Read the PFS row carefully — it determines the design of `04b`.** Nivolumab did **not** improve
PFS in this trial; the benefit is in OS. So Q2 on CheckMate must use OS. Running it on PFS would
be measuring a contrast the trial itself says isn't there.

### Step 4 — What's actually in Table S1

More than the caption suggests: 1006 patients × 121 fields, including **IMDC and MSKCC risk
scores, sarcomatoid status and prior-therapy count** — the exact covariates whose absence was a
named limitation of the JAVELIN analysis — plus TMB, tumour purity, ploidy, CD8
immunofluorescence, driver mutation status for 454 patients, GISTIC peaks for 417, and the
authors' own signature scores (used as a check in `02`).

> **A linkage detail worth knowing.** `RNA_ID` holds **four different ID conventions**
> (`G138701_RCCBMS-…`, `EA595454`, `RCC_93_T_SCR`, `P66425-…`) because the three trials were
> sequenced in different batches. All four S4 sheets key on exactly those strings, so the join
> is exact: 311/311 on every sheet. (Compare JAVELIN's sheet S20, which looked joinable and
> wasn't — the check is the same, the answer differs.)

### Step 5 — The expression scale

Values run 0.3–68 with per-sample mean ≈26 and sd ≈5.1 — quantile-normalised log-scale, not
log2 TPM. **This does not matter**, because `02` z-scores every gene within its own cohort, so
only the within-cohort ranking survives. That is exactly the property the z-score recipe was
chosen for, and CheckMate is where it earns its keep.

---

## `02_signatures.ipynb` — making all three cohorts speak the same language

*~1 min* · in: the three expression matrices · out: `tcga_features.csv`,
`javelin_features.csv`, three QC tables

**This notebook is the hinge of the whole project.** Everything after it works off its three
output tables.

### The problem it solves

You cannot compare raw expression across cohorts. Different sequencing platform, different
normalisation, different library prep, different patient mix — gene *X* might read 40 in one
cohort and 400 in the other for reasons that have nothing to do with biology.

### The solution, in two lines

```python
def zscore(df, axis=0):          # per gene, across samples, WITHIN one cohort
    return (df - df.mean(axis)) / df.std(axis).replace(0, np.nan)

def sig_score(expr_z, genes, min_genes=3):
    present = [g for g in genes if g in expr_z.index]
    return expr_z.loc[present].mean(axis=0), present   # mean z of the members
```

**Why z-score within cohort.** Centring each gene on *its own cohort's* mean deletes the batch
effect by construction. It is also what lets a cohort on a completely different scale (CheckMate's
quantile-normalised values) sit in the same table as two log2-TPM cohorts. A patient's score stops being "40 units of KDR" and becomes "1.2 SD above
the KDR level typical in my cohort" — and *that* is comparable, because it's measured against a
local yardstick.

> Concretely: suppose KDR averages 40 in TCGA and 400 in JAVELIN, purely because of platform.
> Raw values say every JAVELIN patient is angiogenesis-high. After z-scoring, every cohort
> centres on 0, and what survives is the *within-cohort ranking* — which is the real biology.

**Why average over a gene set instead of using single genes.** Four reasons, all of which matter
later:

1. **Noise.** Any one gene's measurement is noisy; averaging 26 of them cancels much of it.
2. **Multiple testing.** 52 features instead of 20,000 genes is a vastly less punishing
   correction.
3. **Transfer.** Pathways survive the trip between cohorts far better than genes do (ρ = 0.72 vs
   0.69), which `05` demonstrates explicitly.
4. **Causal interpretability.** A node in a causal graph should be a biological process you could
   intervene on — "angiogenesis" — not a specific microarray probe.

**Why `min_genes=3`.** If a signature has fewer than three of its members present in a cohort,
the score isn't measuring that signature any more; better to return nothing than something
mislabelled.

**The feature list.** 14 signatures + 39 single genes (prefixed `g_`) = **53 features**. The two
JAVELIN signatures are copied verbatim from the trial's own supplementary tables; the rest are
the canonical RCC/immuno-oncology sets (IMmotion, T-cell-inflamed GEP, hypoxia, FAO/OXPHOS…).
All of it is defined in `src/common.py` → [harmonised_features.csv](data/derived/harmonised_features.csv).

> **To add a feature:** add it to `SIGNATURES` or `SINGLE_GENES` in `common.py` and re-run `02`
> onwards. It will then appear automatically in every scorecard, screen and model downstream.

### The three quality checks, and what each is for

**1. Gene coverage** — how many members of each signature actually exist in each cohort.
*Why:* if only 2 of a 26-gene signature survived the filters, the score has the right name and
the wrong meaning. You need to be able to see that.

**2. Construct validity** — the subtle one.

For feature *X*: compute its correlation with all 51 other features in TCGA; do the same in
each other cohort; then correlate those **profiles**, pairwise.

*Why this works.* A feature's correlations with everything else are its fingerprint. If
"hypoxia" really means hypoxia in every cohort, it should keep roughly the same neighbours in
each. If its fingerprint changes, the label is stable but the underlying thing is not.

*What it found.* Immune features score 0.93–0.96 — unambiguously the same construct everywhere.
Hypoxia scores 0.35 and HIF1A 0.30 — measuring different things in early-stage resected tumours
than in treated metastatic disease, whatever the column header says. **38 of 53 features are
construct-stable across all three cohorts.**

With a third cohort the pairwise agreements become interesting in themselves:

| pair | mean ρ | median ρ |
|---|---|---|
| TCGA ↔ JAVELIN | 0.746 | 0.796 |
| TCGA ↔ CheckMate | 0.698 | 0.758 |
| **JAVELIN ↔ CheckMate** | **0.814** | **0.843** |

The two metastatic cohorts resemble each other more than either resembles primary resected
disease — despite differing in line of therapy, platform and fixation. **Primary-vs-metastatic is
a bigger divide than trial-vs-trial**, which is a structural fact worth carrying into the model.

**3. Does the recipe reproduce someone else's implementation?** — new, and the strongest check
in the build.

Braun et al. publish their own per-patient scores for five signatures I compute independently
from the expression matrix (`Angio`, `Teff`, `Myeloid`, `Javelin`, `Merck18`). Same patients,
same gene lists, different code.

| their score | my feature | ρ |
|---|---|---|
| Angio | IMmotion_angio | **0.995** |
| Teff | IMmotion_Teff | **0.990** |
| Javelin | JAVELIN_immune26 | **0.994** |
| Merck18 | Tcell_inflamed_GEP | **0.981** |
| Myeloid | IMmotion_myeloid | **0.970** |

*Why this matters.* Everything downstream depends on the scoring recipe being right. This is an
external check of it, on a cohort it was never tuned on, against an implementation I had no
part in. Median ρ = 0.990.

![signature correlation structure](results/figures/signature_correlation_structure.png)

**Out:** `tcga_features.csv` (533 × clinical + 53 scores), `javelin_features.csv`
(885 × arm + PFS + trial biomarkers + the same 53) and `checkmate_features.csv`
(311 × arm + PFS + **OS** + IMDC risk + mutations + the same 53).

---

# Part III — The three questions (`03`–`05`)

---

## `03_q1_cross_cohort.ipynb` — Q1: which features predict across cohorts?

*~2 min* · out: `q1_univariate_cox_*.csv`, `q1_portability_scorecard.csv`,
`q1_model_transfer*.csv`

### The design idea

"Does this feature predict across cohorts?" sounds like one question. It is three, and they fail
for completely different reasons — which means they need completely different fixes.

| Criterion | Test used | What failing it means | What you'd do about it |
|---|---|---|---|
| **Construct** transfer | correlation-profile agreement ≥ 0.6, weakest of the three cohort pairs | the feature means something different in metastatic disease | redefine the feature |
| **Effect direction** | sign agrees in TCGA, JAVELIN-sunitinib and CheckMate-everolimus | the biology genuinely differs by context | this is a *finding*, not a bug |
| **Effect significance** | p < 0.05 in each cohort | it was probably never real | drop it |

**Which arm from each trial, and why.** Prognosis is read from the **control** arm — sunitinib
in JAVELIN, everolimus in CheckMate — because that is the closest thing to natural history under
standard care. Using an experimental arm would confound prognosis with response to the new drug.
CheckMate contributes **OS**, so TCGA-OS ↔ CheckMate-OS is the first endpoint-matched
cross-cohort comparison in the project; the JAVELIN comparison is OS against PFS.

**Why bother separating them.** If you only test "does it replicate", a failure tells you
nothing actionable. Separating them tells you *which* of the three things went wrong, and
therefore whether the feature is salvageable. Collapsing them into one yes/no is, in
practice, how irreproducible biomarkers get published.

```python
# two-cohort version, kept so the earlier result stays comparable
sc["portable"] = (sc.same_direction & sc.both_nominal
                  & (sc.construct_agreement >= 0.6))

# three-cohort version: direction x2 + significance x3 + construct stability
sc["portable_3cohort"] = (sc.dir_tcga_jav & sc.dir_tcga_cm & sc.all3_nominal
                          & (sc.construct_min3 >= 0.6))
sc["portability_score_3"] = (...)   # 0-6
```

Both are computed and both are reported. Silently redefining the old criterion would have made
the new numbers look like a regression rather than a stricter test.

### Step 1 — Univariate Cox, one feature at a time

**What.** Each feature on its own against survival. In TCGA: crude, **and** adjusted for
stage/grade/age/sex. In JAVELIN: **each arm separately**.

**Why one at a time.** You want a property of the *feature*, comparable across cohorts. In a
multivariable model, a coefficient depends on which other variables are in the model — and the
cohorts don't have the same covariates available, so the numbers would not be comparable.

**Why also adjusted.** Crude vs adjusted answers "is this feature just a proxy for stage?" A
feature whose effect vanishes once you control for stage is telling you about tumour burden, not
about independent biology.

**Why each arm separately — this is the important one.** A feature can look prognostic when you
pool the arms simply because it's prognostic in one of them. Worse, a feature that *predicts
benefit* will show a weak pooled effect even when it's strong, because the two arms partly cancel.
Keeping the arms apart is what lets `04` exist at all: **the sunitinib arm gives you prognosis
under standard care; the difference between arms gives you prediction of benefit.**

### Step 2 — The scorecard

**Why z-scores rather than HRs for the cross-cohort comparison.** TCGA measures overall survival
over 47 months in mostly early-stage patients; JAVELIN measures progression-free survival over
~18 months in metastatic patients. An HR of 1.5 does not mean the same thing in the two settings.
The *sign* and the *rank*, however, do transfer — so that's all the comparison uses.

![effect transfer and portability](results/figures/q1_effect_transfer.png)

![portability scatter](results/figures/q1_portability.png)

**How to read the figures.** `q1_effect_transfer.png` is now three panels, one per cohort pair.
Compare their y-axis ranges: TCGA and JAVELIN both span roughly ±6, while the CheckMate axis
only spans ±2. That visual compression *is* the main Q1 result — see below. In
`q1_portability.png` the x-axis is construct transfer (weakest of the three cohort pairs) and
the y-axis is the weaker of TCGA's and JAVELIN's effect evidence, so a feature must clear both
dashed bars to qualify; red points also clear all three cohorts, orange only two. Top-right =
qualifies; bottom-left = stop using these (HIF1A, hypoxia, TGFB1, PBRM1, *BAP1*, several of them
popular RCC biomarkers). Watch *CDH1* at top-left: a strong effect in TCGA and JAVELIN, but its
correlation profile does not transfer, so it is measuring something different in metastatic
disease.

### The result this notebook exists to produce

Twelve features are portable across TCGA + JAVELIN. **Only one survives when CheckMate is added.**
That looks like a disaster until you look at why:

| cohort | setting | median \|prognostic z\| |
|---|---|---|
| TCGA | untreated, mostly stage I–III | 2.49 |
| JAVELIN sunitinib | 1st-line metastatic | 1.45 |
| CheckMate everolimus | 2nd+ line, refractory | 0.86 |

**And it is not low power.** The notebook checks this explicitly: that arm has 108 OS events in
130 patients, enough to detect HR 0.64 easily, and 7 of 8 key features have CheckMate confidence
intervals that *exclude* the TCGA hazard ratio (heterogeneity p = 0.0006–0.03). The effects are
genuinely smaller, not merely less certain.

**Why.** CheckMate patients have already progressed on a VEGF-targeted agent, so the
angiogenesis axis has been spent as a selection filter — everyone left is angio-refractory — and
everolimus does not target VEGF anyway.

> **Portability is conditional on disease context and prior therapy, not a property of a
> feature.** This is the single most important thing the third cohort added, and it reframes Q1
> from "which features are portable" to "portable *into what setting*".

### Step 3 — Model transfer

**What.** An elastic-net Cox model (`scikit-survival`, penalty strength chosen by 5-fold CV)
trained on one cohort, scored on the other, measured by C-index.

**Why elastic net.** You have ~20,000 candidate predictors and ~500 patients. Unregularised
regression is undefined here. Elastic net both shrinks and, unlike pure lasso, keeps *groups* of
correlated genes together instead of arbitrarily picking one — and correlated gene groups are
exactly what signatures are made of.

**Why C-index.** It measures ranking ability ("of two patients, did the model correctly say which
one fails first"), which is scale-free. Since the cohorts have different endpoints and
follow-up, a scale-free metric is the only honest option.

| trained on | applied to | C-index |
|---|---|---|
| TCGA OS | TCGA OS (5-fold CV) | 0.705 |
| TCGA OS | JAVELIN **sunitinib** PFS | **0.628** |
| TCGA OS | JAVELIN **ave+axi** PFS | **0.560** |

**Why these three rows together are the real result.** Row 1 says the model works. Row 2 says it
still works in a different cohort, different endpoint, different stage, under a VEGF-TKI — that's
genuine transfer. Row 3 says it stops working under immunotherapy. Since rows 2 and 3 are the
*same patients from the same trial*, measured the same way, the only difference is the drug. So
the drop isn't noise or batch effect: **immunotherapy changes which biology matters.** That is
Q2's answer arriving early, from a completely different direction.

---

## `04_q2_hte.ipynb` — Q2: which patients benefit from which therapy?

*~12 min — the heaviest notebook* · out: `q2_interaction_screen.csv`, `q2_subgroup_effects.csv`,
`q2_cate_*.csv`, `q2_policy_value.csv`, `q2_heterogeneity_tests.csv`, `javelin_cate.csv`

**Why JAVELIN only, and why this notebook is different from the others.** Randomisation means
treatment is independent of everything about the patient. No adjustment, no assumption about
unmeasured confounders, no DAG required. This is the one place in the entire project where a
causal claim is simply *given* to you by the study design. So the question here isn't "is there
an effect" — the trial answered that. It's **does the size of the effect vary by patient**.

### Step 1 — Convert survival into one number per patient

**The problem.** Every CATE learner (causal forest, X-learner, anything) needs a single outcome
value *Y* per patient. Survival data gives you two things — a time and a censoring flag — and
many patients haven't had the event yet.

**The first attempt, which failed.** Use a 12-month landmark: *Y* = "progressed by 12 months?",
with IPCW to handle censoring. It failed its own validation badly (calibration r = **−0.42**,
permutation p = 0.39). The cause was structural: a 12-month landmark **discards the 259 of 726
patients censored before 12 months** — and those aren't a random 36%, so what's left is biased.

**The fix: jackknife pseudo-observations of RMST.**

```python
def pseudo_rmst(t, e, tau):
    """n*theta - (n-1)*theta_(-i): each patient's leverage on the group's RMST."""
    full = km_rmst(t, e, tau)
    return np.array([n*full - (n-1)*km_rmst(t[idx != i], e[idx != i], tau)
                     for i in range(n)])
```

**Why this works, in words.** Compute the group's average progression-free months (RMST) with
everyone in. Then remove patient *i* and compute it again. How much the average moved tells you
how much patient *i* was contributing. That contribution — scaled — becomes patient *i*'s outcome
value.

Three things come for free:

- **Censored patients keep a value.** Their information enters through the KM curve, so nobody is
  deleted. All 726 patients stay in.
- **The outcome is in months.** A CATE of +3.8 reads as "3.8 extra months of progression-free
  time", not "HR 0.69" — much easier to act on and to sanity-check.
- **It becomes an ordinary regression problem.** Any standard ML regressor can now be used,
  because the censoring has already been handled.

**Why computed within arm.** A pseudo-observation is defined relative to a survival curve. Using
one pooled curve would bake the average treatment effect into every patient's outcome, which is
precisely the thing you're trying to estimate.

**Why τ = 18 months.** Far enough out to capture the separation between the curves, early enough
that both arms still have substantial numbers at risk. Change it with `TAU` at the top.

### Step 2 — Three passes at heterogeneity, crude to flexible

**Why three rather than one.** Each has a different failure mode, so agreement between them is
evidence and disagreement is a warning.

1. **Interaction screen** — Cox `arm + feature + arm:feature`, one feature at a time. Fully
   interpretable, pre-registrable, but underpowered: interaction tests need roughly four times
   the sample size of main-effect tests.
2. **Predefined subgroups** — median splits on the trial's own biomarkers, reported as both HR
   and RMST difference. *Why both:* HR is the familiar scale, RMST is the one a patient can
   understand ("4.6 more months").
3. **Multivariable CATE** — flexible models that use all features at once. Powerful, and the one
   most likely to fool you, hence step 3.

```python
model_t = DummyClassifier(strategy="prior")   # randomised 1:1 — the propensity IS 0.5
```

**Why a dummy propensity model.** Causal forests normally estimate the probability of treatment
from the features. But this is a randomised trial — that probability is **known** to be 0.5.
Estimating it from data can only add variance and let noise leak into the effect estimate.

**Why two learners.** A causal forest and an X-learner make different modelling assumptions.
Running both is a cheap internal replication: they agree at ρ = 0.90, so the signal isn't an
artefact of one algorithm.

**Why cross-fitting (5-fold).** Without it, you'd be scoring patients with a model that already
saw them, and a flexible model *always* reports lovely heterogeneity on its own training data.
Cross-fitting is what makes the next step mean anything.

### Step 3 — Prove the heterogeneity is real

**Why this is a whole section rather than a footnote.** A CATE model cannot fail to produce a
spread of predictions. The spread is the model's output, not evidence. So the burden is entirely
on you to show it's not noise — and that needs more than one test, because each can be passed by
accident.

| Test | What it asks | Result |
|---|---|---|
| **GATES** | Sort patients by predicted benefit into quartiles, measure the *actual* benefit in each. Does it increase? | Q1 +1.04 → Q4 **+3.76** months, monotone |
| **BLP calibration** | Regress outcome on `(T−0.5)·(CATE−mean)`. A coefficient of 1.0 means predicted months = actual months. | **1.20, p = 0.045** |
| **Qini** | Area between the uplift curve and random targeting — the gain from using the model to prioritise. | **+0.233** |
| **Permutation null** | Shuffle the arm labels 40×, refit each time. How much "heterogeneity" appears when there is definitionally none? | observed SD 0.91 vs null 0.42 ± 0.11, **p = 0.024** |
| **Learner agreement** | Do two different algorithms rank patients the same way? | ρ = 0.90 |

The permutation null is the strictest of these and the one worth trusting most: it rebuilds the
entire analysis on data where the answer is known to be nothing, 40 times, and asks how often
you'd see a result this strong by chance.

![Q2 summary](results/figures/q2_cate_summary.png)

**How to read it.** Top-left: angiogenesis features (FLT1, KDR, ESM1) point one way, proliferation
and checkpoint features the other — the two biological axes pull in opposite directions, which is
what makes a benefit model possible at all. Bottom-left is the calibration check: the causal
forest tracks the diagonal; the X-learner is flatter — it gets the *ordering* right but compresses
the magnitude, which is exactly why its BLP p is 0.199 while the forest's is 0.045.

### Step 4 — Turn it into a decision, and accept the answer

**What.** `q2_policy_value.csv` compares actual treatment rules: treat everyone, treat only the
top half by predicted benefit, treat only the top quartile, and so on.

**Why this step exists.** Heterogeneity is academically interesting; a treatment rule is the thing
anyone would actually use. The step converts a model into a decision.

**And the answer is negative, on purpose.** The heterogeneity here is in *magnitude*, not *sign* —
even the lowest-benefit quartile still benefits from avelumab+axitinib. So **no targeted rule
beats "treat everyone"**, and the table says so plainly. That is the correct conclusion, not a
failed analysis, and it is written out explicitly rather than quietly dropped. It also shapes
what your causal model should aim at: not *whether* to treat, but ranking, sequencing, and
expected benefit size.

---

## `04b_q2_checkmate.ipynb` — Q2 again, on a trial that shares nothing with the first

*~8 min* · out: `q2cm_*.csv`, `checkmate_cate.csv`, `q2cm_summary.png`

### Why this notebook exists

`04` produced a benefit model that passed every validation test. The obvious next question is
whether it means anything outside the trial it was fitted on. With a second randomised trial you
can actually find out — and because CheckMate differs from JAVELIN on *every* axis, a failure
here is interpretable rather than just disappointing.

It reuses `04`'s machinery exactly: `km_rmst` and `pseudo_rmst` now live in `common.py` so both
notebooks share one implementation, and the CATE learners, GATES, BLP, Qini and permutation null
are the same code with the same seeds.

### Two design choices that come from the trial, not from convenience

**1. The outcome is OS, not PFS.** Nivolumab did not improve PFS in CM-025 — 3.94 vs 4.60 months
as reproduced in `01b`, matching the published 4.6 vs 4.4. The benefit is entirely in OS. Running
Q2 on PFS here would be modelling a contrast the trial says does not exist. (τ = 24 months, where
58 and 53 patients per arm are still at risk.)

**2. Only CM-025.** CheckMate 009 and 010 are single-arm nivolumab studies, so they contribute
prognosis but no treatment contrast. n = 250 with RNA-seq.

### Step 1 — Run the identical analysis

ATE = **+1.97 months** of restricted mean OS. Then the same five-test battery as `04`.

### Step 2 — Read the validation honestly

| test | JAVELIN (`04`) | CheckMate (`04b`) |
|---|---|---|
| GATES calibration r, causal forest | **+0.87** | **−0.72** |
| GATES calibration r, X-learner | +0.98 | **−0.99** |
| BLP coefficient (1.0 = calibrated) | **+1.20** (p=0.045) | **−6.51** (p=0.031) |
| learner agreement ρ | **0.90** | 0.55 |
| permutation null | **p = 0.024** | **p = 0.951** |

**The permutation test is the one to trust here.** The observed CATE spread (sd 0.164) is
*below* the null from shuffling the arm label (0.336 ± 0.135). The forest is finding no splits
worth making. Negative out-of-sample calibration on top of that is the classic signature of
fitting noise.

**Conclusion: no usable benefit heterogeneity is detectable in CheckMate 025 from this feature
set.** The notebook writes that out rather than quietly reporting the in-sample spread, which
would have looked like a result.

### Step 3 — The transfer test

Train the benefit model on JAVELIN, score CheckMate patients with it, and evaluate with the
same GATES/BLP machinery:

| metric | value | reading |
|---|---|---|
| transfer GATES calibration r | **+0.06** | no relationship |
| transfer BLP coefficient | **−0.82** (p = 0.64) | no signal |
| ρ with CheckMate's own CATE | **−0.12** | the two disagree |

**This was predicted before it was run.** Q1 established that the angiogenesis and proliferation
axes go flat in refractory disease; the JAVELIN CATE is driven by exactly those axes; therefore
it should not transfer. It doesn't. A prediction that could have failed and didn't is worth more
than the original positive result.

### Step 4 — Why it fails, which is the useful part

The effect-modification screens point in *opposite directions* in the two trials:

| feature group | JAVELIN | CheckMate |
|---|---|---|
| angiogenesis (FLT1, angio24, VEGFA) | high ⇒ **less** benefit from adding IO | high ⇒ **more** benefit from IO |
| proliferation (Cell cycle, MKI67) | high ⇒ more benefit | high ⇒ less benefit |

There is a clean mechanistic reading. JAVELIN's comparator is a VEGFR-TKI, so angio-high patients
already do well on the control arm and adding immunotherapy buys little. CheckMate's comparator
is everolimus, which does not target VEGF, so angio-high patients have no good control option and
the immunotherapy arm looks relatively better.

> **The effect modifier is not "angiogenesis". It is "angiogenesis × whether the control arm
> targets angiogenesis".** The interaction is with the *comparator*. A CATE model that does not
> represent the comparator explicitly will encode it silently and fail to transfer — which is
> exactly what happened.

**Caveats the notebook states.** None of the CheckMate interactions survive FDR (best 0.21), so
the direction flip is a coherent pattern, not an established fact. And n=250 is much smaller than
JAVELIN's 726, so "no detectable heterogeneity" is not "no heterogeneity" — though the
permutation result argues for absence of signal rather than mere lack of power.

![Q2 CheckMate summary](results/figures/q2cm_summary.png)

**How to read it.** Top-right: the OS curves separate cleanly — the trial's effect is real.
Bottom-left: all three calibration lines slope *downward* where they should slope up along the
dashed diagonal. Bottom-right: splitting by predicted benefit produces no meaningful separation
in who benefits. This is what an honest negative looks like.

---

## `05_q3_progression.ipynb` — Q3: which genes and pathways drive progression?

*~18 min* · out: seven `q3_*.csv` tables

### Why this notebook is built as a ladder

"Drive" is a causal word. TCGA is observational expression data. You cannot establish causation
from it — full stop. Pretending otherwise is mistake #2 from Part I.

So rather than one test with an overclaimed conclusion, the notebook runs **seven different kinds
of evidence** and reports how many each gene survives. The logic is triangulation: each rung has
a different failure mode, so a gene that passes all of them is unlikely to be an artefact of any
single one. It never becomes proof — it becomes a *ranked candidate list*, which is the honest
deliverable.

| Rung | Contrast | Why this rung is here |
|---|---|---|
| **A** | tumour vs matched adjacent normal (DESeq2) | is it cancer-related at all? |
| **B** | stage IV vs I, grade 4 vs 1–2, M1 vs M0 | does it track *advancement*, not just tumour-ness? |
| **C** | genome-wide Cox on OS, crude + stage-stratified | does it predict the outcome that matters? |
| **D** | GSEA over 58 gene sets | does it aggregate into coherent biology? |
| **E** | mediation by stage | does it act *through* stage, or around it? |
| **F** | external check in JAVELIN | is it TCGA-specific? |
| **G** | eligible causal role | what may it legitimately be used as? |

A gene that is up in tumour (A) but doesn't change with stage (B) is a cancer marker, not a
progression driver. A gene that tracks stage (B) but doesn't predict survival (C) is a passenger.
Only genes clearing A, B and C with **consistent direction** are called
`progression_consistent` — 3,600 of them.

### Rung A — tumour vs normal, with DESeq2

**What.** Restrict to the 72 patients who have both a tumour and a matched adjacent-normal
sample, and run DESeq2 on raw counts with `design="~condition"`.

**Why DESeq2 and raw counts, when everything else uses log2 TPM.** RNA-seq counts are
over-dispersed — their variance grows faster than their mean. DESeq2 models that explicitly
(negative binomial) and shrinks the estimates for low-count genes. A t-test on TPM assumes
constant variance and will produce a long list of false positives dominated by lowly-expressed
genes.

**Why restrict to matched patients.** Comparing tumours from one set of people to normals from
another set confounds the tumour/normal difference with person-to-person variation. Restricting
to patients contributing both removes that. (Note: `design="~condition"` doesn't add a per-patient
blocking term — the matching restricts *who* is compared, not how.)

**Why it's also a validity check.** The result is biologically unmistakable: the top
down-regulated genes are nephron markers (UMOD, AQP2, SLC12A1, CLDN8, KCNJ1) and the top
up-regulated are the known ccRCC set. Normal kidney looks like normal kidney. If it didn't, you'd
know something was wrong upstream.

### Rung B — progression contrasts within tumours

**What.** Welch t-tests on log2 expression for stage IV vs I, grade 4 vs 1–2, M1 vs M0, with
Benjamini–Hochberg FDR.

**Why a t-test here but DESeq2 above.** Different data, different question. Here you're already on
log2 TPM (variance-stabilised), comparing groups of *patients* rather than tissue types, and you
need all three contrasts across 20,000 genes quickly. Welch handles unequal group variances and
is adequate on this scale.

**Why three contrasts instead of one.** Stage, grade and metastasis are related but not identical
measures of advancement. Requiring the same direction in all three is a cheap and effective
filter against contrast-specific artefacts.

### Rung C — genome-wide Cox, fast

**The problem.** Fitting 20,000 separate Cox models in `lifelines` takes hours.

**The fix.** A *score test* evaluates the gradient of the likelihood at β = 0 — no iterative
fitting required, and it vectorises completely:

```python
S1 = np.cumsum(X[:, ::-1], axis=1)[:, ::-1]        # risk-set sums, all genes at once
S2 = np.cumsum((X**2)[:, ::-1], axis=1)[:, ::-1]
mu, var = S1/nr, S2/nr - (S1/nr)**2
U += (X[:, ev] - mu[:, ev]).sum(1)                 # score
I += var[:, ev].sum(1)                             # information
z = U / sqrt(I)
```

**Why it's valid.** The score test is asking "is β different from 0?", which is exactly the
screening question. It does not give you an accurate HR for a strongly-predictive gene — it
doesn't need to, because this is a screen.

**Verified, not assumed.** Checked against exact `lifelines` fits on the top five genes — agrees
to about 3% (COL7A1 9.43 vs 9.07, CDCA3 9.19 vs 9.14).

**Why also stratified by stage.** The stratified version fits a separate baseline hazard per
stage, so it answers "does this gene predict survival *among patients at the same stage*?" Genes
that survive crude but not stratified are telling you about stage, not about anything new.

### Rung D — GSEA

**What.** `gseapy.prerank` over the 58 gene sets from the JAVELIN supplement, run against five
different rankings (OS risk, stage-stratified OS risk, stage contrast, grade contrast,
tumour/normal).

**Why pathways after you already have genes.** Three reasons: individual genes are noisy and
pathways average that out; a pathway is interpretable as a biological process in a way a gene list
isn't; and — demonstrated in rung F — pathways transfer between cohorts better than genes do.

**Why five rankings.** Each ranking carries a different definition of "progression". A pathway
that comes out on all five is robust; one that only shows up in the grade contrast is probably
tracking something specific to grading.

**Why JAVELIN's own gene sets.** Using the trial's collection rather than MSigDB means any pathway
you find is already defined in the vocabulary of the cohort you'll check it against in rung F.

### Rung E — mediation by stage (the conceptually important one)

```python
base = Cox(feature + age + sex)                  # without stage
full = Cox(feature + age + sex + stage + grade)  # with stage
pct_attenuated = 100 * (1 - full_coef / base_coef)
```

**What this distinguishes.** Two completely different causal stories produce the same correlation
with survival:

```
   (mediator)   gene ──▶ stage ──▶ death
   (direct)     gene ─────────────▶ death    with stage a separate cause
```

If adjusting for stage kills the effect (high % attenuated), the gene acts **through** stage.
If the effect survives (low %), it's a **direct** node and stage is a confounder to control for.

**Why you must know which.** This is the single most consequential distinction for your causal
model:

> **Adjusting for a mediator blocks the very causal path you are trying to measure.**
> Including stage as a covariate is *correct* for a direct-effect gene and *destroys the answer*
> for a mediator. There is no setting of the model that is right for both.

**What it found.** MKI67 74% attenuated, TOP2A 69%, FOXP3 108% — all mediators, all acting
through tumour advancement. Myeloid inflammation 11% — direct, operating independently of stage.
These two groups must be handled differently, and this cell is what tells them apart.

### Rung F — the external check

**What.** Score the same pathways in TCGA and in **both** trials' control arms, then correlate
the three sets of Cox z-scores. 60 gene sets are measurable in all three cohorts.

**Why the control arms specifically.** Sunitinib in JAVELIN, everolimus in CheckMate — these are
standard-of-care, the closest thing to "natural history under treatment" available. Comparing
against an experimental arm would confound progression biology with response to the new drug.

**Why it matters.** TCGA is one cohort processed one way; anything found only there could be a
cohort artefact.

| comparison | ρ | direction agreement |
|---|---|---|
| TCGA OS ↔ JAVELIN sunitinib PFS | **0.725** | 67% |
| TCGA OS ↔ CheckMate everolimus OS | **0.354** (p = 0.006) | **70%** |
| JAVELIN sunitinib ↔ CheckMate everolimus | 0.396 | — |

**Read the two CheckMate rows together.** The correlation drops to 0.354 but direction agreement
*rises* to 70% — the sign of the effect replicates better than its magnitude. That is precisely
the attenuation pattern from Q1: in refractory disease the same pathways still point the right
way, they just push much more weakly. The two-cohort analysis alone would have shown ρ = 0.72 and
concluded the progression signal transfers cleanly.

Pathway-level agreement still beats the ρ = 0.69 gene-level figure from Q1, which remains the
concrete argument for building your model on signature scores rather than raw genes.

![Q3 summary](results/figures/q3_progression_summary.png)

**How to read it.** Bottom-left is the mediation plot: above the dashed line = mediator, below =
direct. Bottom-right is rung F, now overlaying both trials against TCGA — the JAVELIN points
(blue) spread along a steep line, the CheckMate points (orange) sit in a flatter, tighter cloud
at the same signs. Cell cycle is at one extreme, angiogenesis/metabolism at the other.

### Rung G — turn it all into a specification

**What.** Combine everything — crude effect, attenuation, portability score,
treatment-interaction p — into one row per feature with an assigned eligible role.
[q3_causal_node_roles.csv](results/tables/q3_causal_node_roles.csv):

| feature | role | eligible as |
|---|---|---|
| `g_SAA1` | independent of stage/grade | direct prognostic node (Q1/Q3) |
| `g_TOP2A` | acts largely through stage/grade | mediator via stage (Q3) |
| `g_FLT1` | independent of stage/grade | **treatment effect modifier (Q2)** |
| `Cell_cycle` | weak/none | **treatment effect modifier (Q2)** |

**Why end here.** This table is the handover. It's not a finding — it's a set of instructions for
the causal model: for each feature, what it is allowed to be, backed by which evidence.

---

# Part IV — `06_causal_dag.ipynb`

*seconds · needs Graphviz on PATH* · out: `causal_dag.png`, `causal_dag_edges.csv`

**Why draw a DAG at all.** Because "adjust for everything you have" is wrong, and a DAG is how
you work out what to adjust for. Three ways it goes wrong without one: conditioning on a
**mediator** blocks the effect you want (rung E); conditioning on a **collider** creates
associations that don't exist; and omitting a **confounder** leaves bias. Which variable is which
depends entirely on the graph, not on the data.

**Why hand-curated rather than learned.** With 533 patients, structure-learning on 52 variables
would mostly recover noise. The graph instead states what the five previous notebooks actually
established, and what is assumed — explicitly, so both can be argued with.

**Why edges are typed.** Not all arrows deserve equal confidence, and a single arrow style hides
that:

| Type | Style | Meaning |
|---|---|---|
| **experimental** | thick red | earned by randomisation — the only causally-identified arrows here |
| **observational** | thin blue | association; direction assumed from biology |
| **prior** | grey dashed | domain knowledge, untested in this project |
| **unmeasured** | purple dashed | a variable you know matters and do **not** have |

26 edges: 13 observational, 5 experimental, 4 prior, 4 unmeasured.

> Until 2026-12-18 there was a fifth edge type, `measurement` (assay/pipeline → *measured*
> value), carrying four edges backed by the Xena-vs-GDC comparison. With that cohort dropped the
> evidence went with it, so the one surviving edge is now typed `prior` — asserted, not measured.

![causal DAG](results/figures/causal_dag.png)

**The two things to look at.**

*The purple dashed nodes* — IMDC/MSKCC risk, performance status, nephrectomy, subsequent lines of
therapy. These are confounders you know exist and do not have. They are drawn deliberately: they
define the boundary of what any model built on this data can claim. Anything whose
interpretation depends on them is an assumption, not a result.

*"Measured expression" as a node separate from the biology.* What you model is never the
biological quantity, only a pipeline's estimate of it. That node is where measurement error
enters. It used to be backed by data; it is now an assumption, which is exactly the kind of
thing a DAG exists to make visible.

**Why also written as a CSV.** [causal_dag_edges.csv](results/tables/causal_dag_edges.csv) has
`from, to, evidence, evidence_type`, so a causal model can consume the structure directly instead
of someone re-typing it and quietly changing it.

---

# Part V — Reference

## Where everything lands

### `data/derived/` — inputs to the next stage

| file | what it is |
|---|---|
| `tcga_features.csv` | 533 patients × clinical + 53 signature scores |
| `javelin_features.csv` | 885 patients × arm, PFS, trial biomarkers + the same 53 scores |
| `checkmate_features.csv` | 311 patients × arm, PFS, **OS**, IMDC risk, mutations + the same 53 |
| `javelin_cate.csv` | **per-patient predicted benefit**, in months of RMST |
| `checkmate_cate.csv` | the same for CM-025 — kept, but **does not pass validation** (see `04b`) |
| `harmonised_features.csv` | the 53 feature names comparable across cohorts |
| `*_expr_*.pkl` | full expression matrices (pickled for speed) |
| `javelin_mutations.pkl` | 18,241 genes × 738 patients, 0/1 — **parsed but not yet used** |

### `results/tables/` — the answers

| prefix | contents |
|---|---|
| `tcga_*`, `javelin_*`, `checkmate_*`, `signature_*` | cohort descriptions + the QC layers, incl. the published-score cross-check |
| `q1_*` | univariate Cox per cohort and arm, portability scorecard (2- and 3-cohort), model transfer |
| `q2_*` | JAVELIN: interaction screen, subgroups, GATES, CATE drivers, policy value, validation |
| `q2cm_*` | CheckMate: the same battery, plus the JAVELIN→CheckMate transfer test |
| `q3_*` | DE, progression contrasts, Cox screen, GSEA, mediation, external check, node roles |
| `causal_dag_edges.csv` | the graph, machine-readable |

**If you read only three:** [q1_portability_scorecard.csv](results/tables/q1_portability_scorecard.csv)
(which features to trust) → [q2_cate_gates.csv](results/tables/q2_cate_gates.csv)
(whether the benefit model is real) → [q3_causal_node_roles.csv](results/tables/q3_causal_node_roles.csv)
(what each feature is allowed to be).

## What this all constrains in your causal model

The real deliverable isn't the p-values — it's a set of rules about what you may build:

1. **Model the 53-feature signature layer, not raw genes.** Pathways transfer across cohorts
   better than genes (0.72 vs 0.69), with ~400× fewer multiple-testing penalties.
2. **Put line of therapy and comparator class in the model as explicit nodes.** This is what the
   third cohort forced. Feature effects attenuate monotonically with line (median |z| 2.49 → 1.45
   → 0.86), and the Q2 effect modifier turned out to be the *comparator*, not the patient. A model
   without these nodes encodes them implicitly and will not transfer.
3. **Filter by portability before modelling — and say into which setting.** `portability_score == 4`
   is the candidate set for 1st-line disease (12 features). For refractory disease the honest
   candidate set is nearly empty (1 feature clears all three cohorts). Everything in the
   bottom-left of `q1_portability.png` is excluded by rule, not by eye.
4. **Keep mediators and direct effects apart.** `q3_causal_node_roles.csv` says which is which;
   adjusting for stage is required for one group and fatal for the other.
5. **Estimate treatment effects only within a trial**, only on pseudo-RMST, always cross-fitted,
   and always with the five-test validation attached — that battery is reusable as-is, and `04b`
   is the proof that it catches a negative.
6. **Expect benefit models not to transfer between drug pairs, and test it rather than assume it.**
   The JAVELIN→CheckMate transfer gave calibration r = +0.06. Budget for a transfer test on any new
   trial before trusting a CATE model on it.
7. **Treat the DAG's unmeasured nodes as the edge of the claim.** CheckMate supplies IMDC risk and
   prior-therapy count for its own patients, but no method recovers them for TCGA or JAVELIN.

## Knobs

| want to | change |
|---|---|
| add a feature | `SIGNATURES` / `SINGLE_GENES` in `common.py`, re-run `02` → `05` |
| see plots inline | drop `matplotlib.use("Agg")` from each notebook's imports cell |
| change the RMST horizon | `TAU` in `04` (18 months, PFS) or `04b` (24 months, OS) |
| tighten/loosen portability | the thresholds in `sc["portable"]` / `sc["portable_3cohort"]` in `03` |
| make `04`/`04b` faster | lower `n_estimators` in `make_cf`, and the `range(40)` permutation loop |
| add a fourth cohort | build a `01c` that emits `<cohort>_features.csv`, then add it to `mats` and `PAIRS` in `02` |
| use the mutation layer | `data/derived/javelin_mutations.pkl` — parsed, indexed, unused |

Reproducibility: `00`, `01`, `01b`, `02`, `05` and `06` are fully deterministic; the notebooks
with randomness seed it explicitly (`rng` in `03`, `SEED = 11` in `04` and `04b`). Every notebook
is file-to-file, so re-running one from a clean kernel gives the same output.

Run order: `00` → `01` → `01b` → `02` → `03` → `04` → `04b` → `05` → `06`. `01`, `01b` and `00`
are independent of each other; everything from `02` on depends on all three.
