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
   RAW DOWNLOADS                BUILD                  ANALYSE              SYNTHESISE
 ┌─────────────────┐
 │ TCGA Xena       │──┐
 │ (RSEM, hg19)    │  │      ┌──────────────┐
 ├─────────────────┤  ├─────▶│ 00_build_    │──┐
 │ TCGA biolinks   │──┘      │    tcga      │  │
 │ (STAR, v36)     │         └──────────────┘  │     ┌──────────────┐   ┌───────────────┐
 ├─────────────────┤                           ├────▶│ 02_          │──▶│ 03_q1_cross_  │
 │ JAVELIN 101     │         ┌──────────────┐  │     │  signatures  │   │   cohort      │  Q1
 │ (.xlsb, 21 tabs)│────────▶│ 01_build_    │──┘     └──────────────┘   ├───────────────┤
 └─────────────────┘         │    javelin   │               │          │ 04_q2_hte     │  Q2
                             └──────────────┘               │          ├───────────────┤
                                                            └─────────▶│ 05_q3_        │  Q3
                                                                       │  progression  │
                                                                       └───────┬───────┘
                                                                               ▼
                                                                       ┌───────────────┐
                                                                       │ 06_causal_dag │
                                                                       └───────────────┘
      data/derived/*.pkl,*.csv  ──────────────▶  results/tables/*.csv + results/figures/*.png
```

**`00`–`02` are the build.** They turn three messy downloads into two clean tables that
describe the same 52 biological features in both cohorts. Nothing is answered here; this
stage exists purely to make the two cohorts comparable.

**`03`–`05` are your three questions**, one notebook each.

**`06` is the summary**: the causal graph that the three answers jointly support.

Everything is file-to-file. Each notebook reads files, writes files, prints a log. Nothing
passes through memory between notebooks, so any notebook can be re-run alone once the ones
before it have run once.

---

## 2. What you actually have, and what it forces

| | TCGA-KIRC | JAVELIN Renal 101 |
|---|---|---|
| n | 533 tumours + 72 matched normals | 885 randomised (726 with RNA-seq) |
| Design | observational | **randomised** phase III trial |
| Patients | mostly stage I–III, surgically removed | all 1st-line metastatic |
| Endpoint | overall survival (175 deaths) | progression-free survival (422 events) |
| Treatment | **not recorded at all** | avelumab+axitinib vs sunitinib |
| Normal tissue | yes, 72 matched pairs | none |
| Assay | processed **twice**, two pipelines | one pipeline |

These rows are not trivia — each one closes off or opens up an entire class of analysis.

**TCGA has no treatment column.** Not "has it but messy" — it isn't there. So *no* question
about therapy can be asked of TCGA, however clever the method. Any claim about treatment must
come from JAVELIN.

**JAVELIN is randomised.** This is the single most valuable property in the whole project.
Randomisation means the two arms are comparable *by construction*, so a difference between them
is caused by the treatment. You need no assumptions about confounding — you simply have the
answer. Nowhere else in this project is that true.

**JAVELIN has no normal tissue and no stage range.** Everyone is already metastatic. So you
cannot watch disease advance in JAVELIN. "What changes as cancer progresses" can only be asked
where there is healthy tissue to compare against and a spread of stages — i.e. TCGA.

**TCGA was processed twice.** The same 533 tumours went through two independent pipelines
(UCSC Xena RSEM/hg19, and GDC STAR/GENCODE v36). This is an accident of how you downloaded the
data, and it's a gift: it lets you measure how much of any "signal" is really just the software.
Normally you cannot separate biology from processing. Here you can.

So the three questions map onto the data with no choice involved:

| Your question | Where it can be answered | Why |
|---|---|---|
| Q1 — which features predict across cohorts? | both | it *is* the cross-cohort question |
| Q2 — who benefits from which therapy? | **JAVELIN only** | it's the only cohort with treatment, and it's randomised |
| Q3 — what drives progression? | **TCGA only** (checked in JAVELIN) | it's the only cohort with normal tissue and a stage range |

And one hard rule falls out: **the two cohorts can never be pooled.** TCGA patients are mostly
early-stage and untreated; JAVELIN patients are all metastatic and treated. Any absolute number
(a risk, a survival time) means something different in each. So every cross-cohort claim in this
project is about **direction and rank**, never magnitude.

---

## 3. The five mistakes this pipeline is built to avoid

Most of the code that looks like overhead is a defence against one of these. If you understand
these five, the design stops looking fussy.

1. **Mistaking a software artefact for biology.** → the cross-pipeline reliability check (`00`),
   used as a filter in `03` and `05`.
2. **Mistaking "correlates with survival" for "causes".** → the mediation split and the
   evidence ladder (`05`), and the DAG (`06`).
3. **Mistaking prognosis for prediction.** A marker telling you a patient does badly is *not* a
   marker telling you which drug to give them. → JAVELIN arms are always analysed separately
   (`03`), and treatment effects are only ever `arm × feature` interactions (`04`).
4. **Mistaking an overfit model for discovered heterogeneity.** A flexible model will *always*
   output a spread of predictions. → cross-fitting everywhere, plus the five-test validation
   battery in `04`.
5. **Mistaking batch effects for a shared signal.** → the z-score-within-cohort recipe (`02`),
   which is the thing that makes the two cohorts comparable at all.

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

Goal of this whole stage: end up with two tables, one per cohort, with the **same 52 columns**,
where column *k* means the same biological thing in both. Nothing is concluded here.

---

## `00_build_tcga.ipynb` — two pipelines, one patient table

*~4 min* · in: `TCGA_KIRC_TPM.csv`, `TCGA_KIRC_samples_clinical.csv`, `HiSeqV2.gz` + probemap
· out: `tcga_expr_log2tpm_tumor.pkl`, `_normal.pkl`, `tcga_expr_xena_tumor.pkl`,
`tcga_clinical.csv`, `tcga_platform_concordance.csv`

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

### Step 3 — Load the second pipeline

**What.** Load Xena's HiSeqV2 matrix and map its probes to gene symbols using the probemap file.

**Why.** This is the entire reason both TCGA folders are in the project. The same 533 tumours,
processed by different software, gives you a direct measurement of pipeline-induced noise.

### Step 4 — Measure agreement between the pipelines

**What.** For each gene, the Spearman correlation between its Xena values and its GDC values
**across the same 533 tumours**. Vectorised by ranking once and correlating row-wise.

**Why Spearman, not Pearson.** The two pipelines report different units (RSEM log2 vs TPM), so
the absolute numbers are not expected to match. What *should* match is the ordering of patients.
Spearman tests exactly that and nothing else.

**Why vectorise.** 20,000 separate `scipy.stats.spearmanr` calls take minutes; ranking once and
correlating as a matrix takes seconds.

![cross-pipeline concordance](results/figures/qc_platform_concordance.png)

**What this bought you.** Left panel: median agreement is ρ = 0.83, but **42% of genes fall
below 0.80**. Right panel tells you *which* genes — the low-variance ones. From here on,
`reliability_xplatform` is a column you can filter on. The principle it encodes:

> **A feature whose value changes when you swap aligners cannot be a stable causal node.**
> It doesn't matter how significant it looks.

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

## `02_signatures.ipynb` — making the two cohorts speak the same language

*~1 min* · in: the three expression matrices · out: `tcga_features.csv`,
`javelin_features.csv`, three QC tables

**This notebook is the hinge of the whole project.** Everything after it works off its two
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
effect by construction. A patient's score stops being "40 units of KDR" and becomes "1.2 SD above
the KDR level typical in my cohort" — and *that* is comparable, because it's measured against a
local yardstick.

> Concretely: suppose KDR averages 40 in TCGA and 400 in JAVELIN, purely because of platform.
> Raw values say every JAVELIN patient is angiogenesis-high. After z-scoring, both cohorts
> centre on 0, and what survives is the *within-cohort ranking* — which is the real biology.

**Why average over a gene set instead of using single genes.** Four reasons, all of which matter
later:

1. **Noise.** Any one gene's measurement is noisy; averaging 26 of them cancels much of it. You
   can see this directly in the numbers — median reliability is 0.83 per gene but **0.93 per
   signature**.
2. **Multiple testing.** 52 features instead of 20,000 genes is a vastly less punishing
   correction.
3. **Transfer.** Pathways survive the trip between cohorts far better than genes do (ρ = 0.72 vs
   0.69), which `05` demonstrates explicitly.
4. **Causal interpretability.** A node in a causal graph should be a biological process you could
   intervene on — "angiogenesis" — not a specific microarray probe.

**Why `min_genes=3`.** If a signature has fewer than three of its members present in a cohort,
the score isn't measuring that signature any more; better to return nothing than something
mislabelled.

**The feature list.** 14 signatures + 39 single genes (prefixed `g_`) = **52 features**. The two
JAVELIN signatures are copied verbatim from the trial's own supplementary tables; the rest are
the canonical RCC/immuno-oncology sets (IMmotion, T-cell-inflamed GEP, hypoxia, FAO/OXPHOS…).
All of it is defined in `src/common.py` → [harmonised_features.csv](data/derived/harmonised_features.csv).

> **To add a feature:** add it to `SIGNATURES` or `SINGLE_GENES` in `common.py` and re-run `02`
> onwards. It will then appear automatically in every scorecard, screen and model downstream.

### The three quality checks, and what each is for

**1. Gene coverage** — how many members of each signature actually exist in each cohort.
*Why:* if only 2 of a 26-gene signature survived the filters, the score has the right name and
the wrong meaning. You need to be able to see that.

**2. Cross-platform reliability** — correlation of each *score* between the two TCGA pipelines.
*Why:* this is the `00` check promoted from genes to features. Averaging rescues most genes
(median 0.93), but hypoxia (0.72) and FAO/OXPHOS (0.58) stay fragile, and so do the chromatin
drivers *BAP1* (0.57) and *KDM5C* (0.80). Those are warnings you want attached to the feature
permanently.

**3. Construct validity** — the subtle one.

For feature *X*: compute its correlation with all 51 other features in TCGA; do the same in
JAVELIN; then correlate those two **profiles**.

*Why this works.* A feature's correlations with everything else are its fingerprint. If
"hypoxia" really means hypoxia in both cohorts, it should keep roughly the same neighbours in
both. If its fingerprint changes, the label is stable but the underlying thing is not.

*What it found.* Immune features score 0.92–0.96 — they are unambiguously the same construct in
both settings. Hypoxia scores 0.36 and HIF1A 0.27 — these are measuring different things in
early-stage resected tumours than in treated metastatic disease, whatever the column header says.

![signature correlation structure](results/figures/signature_correlation_structure.png)

**Out:** `tcga_features.csv` (533 patients × clinical + 52 scores × both pipelines) and
`javelin_features.csv` (885 patients × arm + PFS + trial biomarkers + the same 52).

---

# Part III — The three questions (`03`–`05`)

---

## `03_q1_cross_cohort.ipynb` — Q1: which features predict across cohorts?

*~2 min* · out: `q1_univariate_cox_*.csv`, `q1_portability_scorecard.csv`,
`q1_model_transfer*.csv`

### The design idea

"Does this feature predict across cohorts?" sounds like one question. It is four, and they fail
for completely different reasons — which means they need completely different fixes.

| Criterion | Test used | What failing it means | What you'd do about it |
|---|---|---|---|
| **Measurement** transfer | Xena vs GDC ρ ≥ 0.85 on the same tumours | the aligner changes the value | fix/standardise the assay |
| **Construct** transfer | correlation-profile agreement ≥ 0.6 | the feature means something different in metastatic disease | redefine the feature |
| **Effect direction** | sign(TCGA z) == sign(JAVELIN z) | the biology genuinely differs by context | this is a *finding*, not a bug |
| **Effect significance** | p < 0.05 in both cohorts | it was probably never real | drop it |

**Why bother separating them.** If you only test "does it replicate", a failure tells you
nothing actionable. Separating them tells you *which* of the four things went wrong, and
therefore whether the feature is salvageable. Collapsing all four into one yes/no is, in
practice, how irreproducible biomarkers get published.

```python
sc["portable"] = (sc.same_direction & sc.both_nominal
                  & (sc.reliability_xplatform >= 0.85)
                  & (sc.construct_agreement >= 0.6))
sc["portability_score"] = (...)   # 0-5: the four above, with each cohort's p counted separately
```

### Step 1 — Univariate Cox, one feature at a time

**What.** Each feature on its own against survival. In TCGA: crude, **and** adjusted for
stage/grade/age/sex. In JAVELIN: **each arm separately**.

**Why one at a time.** You want a property of the *feature*, comparable across cohorts. In a
multivariable model, a coefficient depends on which other variables are in the model — and the
two cohorts don't have the same covariates available, so the numbers would not be comparable.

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

**How to read the second figure** (the one worth keeping): the x-axis is measurement transfer,
the y-axis is construct transfer. Top-right = survives both = eligible to be a causal node.
Bottom-left = stop using these. *BAP1*, hypoxia, HIF1A, TGFB1 and PBRM1 all land bottom-left —
and note that several of them are popular RCC biomarkers.

### Step 3 — Model transfer

**What.** An elastic-net Cox model (`scikit-survival`, penalty strength chosen by 5-fold CV)
trained on one cohort, scored on the other, measured by C-index.

**Why elastic net.** You have ~20,000 candidate predictors and ~500 patients. Unregularised
regression is undefined here. Elastic net both shrinks and, unlike pure lasso, keeps *groups* of
correlated genes together instead of arbitrarily picking one — and correlated gene groups are
exactly what signatures are made of.

**Why C-index.** It measures ranking ability ("of two patients, did the model correctly say which
one fails first"), which is scale-free. Since the two cohorts have different endpoints and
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

**What.** Score the same pathways in TCGA and in JAVELIN's sunitinib arm, then correlate the two
sets of Cox z-scores.

**Why the sunitinib arm specifically.** It's the control arm — standard-of-care — so it's the
closest thing to "natural history under treatment" available. Comparing against the ave+axi arm
would confound progression biology with response to immunotherapy.

**Why it matters.** TCGA is one cohort processed one way; anything found only there could be a
cohort artefact. Pathway-level agreement is **ρ = 0.72** — considerably better than the ρ = 0.69
gene-level figure from Q1, which is the concrete argument for building your model on signature
scores rather than raw genes.

![Q3 summary](results/figures/q3_progression_summary.png)

**How to read it.** Bottom-left is the mediation plot: above the dashed line = mediator, below =
direct. Bottom-right is rung F — TCGA progression scores vs JAVELIN PFS, with cell cycle at one
extreme and angiogenesis/metabolism at the other.

### Rung G — turn it all into a specification

**What.** Combine everything — crude effect, attenuation, reliability, portability score,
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
| **measurement** | green dotted | assay/pipeline → *measured* value, not a biological arrow |
| **prior** | grey dashed | domain knowledge, untested in this project |
| **unmeasured** | purple dashed | a variable you know matters and do **not** have |

29 edges: 13 observational, 5 experimental, 4 measurement, 4 unmeasured, 3 prior.

![causal DAG](results/figures/causal_dag.png)

**The two things to look at.**

*The purple dashed nodes* — IMDC/MSKCC risk, performance status, nephrectomy, subsequent lines of
therapy. These are confounders you know exist and do not have. They are drawn deliberately: they
define the boundary of what any model built on this data can claim. Anything whose
interpretation depends on them is an assumption, not a result.

*"Measured expression" as a node separate from the biology.* That's the `00`/`02` measurement
finding drawn into the graph: what you model is not the biological quantity, it's a pipeline's
estimate of it — and the green dotted arrows are where measurement error enters.

**Why also written as a CSV.** [causal_dag_edges.csv](results/tables/causal_dag_edges.csv) has
`from, to, evidence, evidence_type`, so a causal model can consume the structure directly instead
of someone re-typing it and quietly changing it.

---

# Part V — Reference

## Where everything lands

### `data/derived/` — inputs to the next stage

| file | what it is |
|---|---|
| `tcga_features.csv` | 533 patients × clinical + 52 scores (both pipelines) |
| `javelin_features.csv` | 885 patients × arm, PFS, trial biomarkers + the same 52 scores |
| `javelin_cate.csv` | **per-patient predicted benefit**, in months of RMST |
| `harmonised_features.csv` | the 52 feature names comparable across cohorts |
| `*_expr_*.pkl` | full expression matrices (pickled for speed) |
| `javelin_mutations.pkl` | 18,241 genes × 738 patients, 0/1 — **parsed but not yet used** |

### `results/tables/` — the answers

| prefix | contents |
|---|---|
| `tcga_*`, `javelin_*`, `signature_*` | cohort descriptions + the three QC layers |
| `q1_*` | univariate Cox per cohort, portability scorecard, model transfer |
| `q2_*` | interaction screen, subgroups, GATES, CATE drivers, policy value, validation |
| `q3_*` | DE, progression contrasts, Cox screen, GSEA, mediation, external check, node roles |
| `causal_dag_edges.csv` | the graph, machine-readable |

**If you read only three:** [q1_portability_scorecard.csv](results/tables/q1_portability_scorecard.csv)
(which features to trust) → [q2_cate_gates.csv](results/tables/q2_cate_gates.csv)
(whether the benefit model is real) → [q3_causal_node_roles.csv](results/tables/q3_causal_node_roles.csv)
(what each feature is allowed to be).

## What this all constrains in your causal model

The real deliverable isn't the p-values — it's a set of rules about what you may build:

1. **Model the 52-feature signature layer, not raw genes.** 42% of genes fail measurement
   transfer; pathways transfer better (0.72 vs 0.69) with 400× fewer multiple-testing penalties.
2. **Filter by portability before modelling.** `portability_score == 5` is your candidate node
   set. Everything in the bottom-left of `q1_portability.png` is excluded by rule, not by eye.
3. **Keep mediators and direct effects apart.** `q3_causal_node_roles.csv` says which is which;
   adjusting for stage is required for one group and fatal for the other.
4. **Estimate treatment effects only on JAVELIN**, only on pseudo-RMST, always cross-fitted, and
   always with the five-test validation attached — that battery is reusable as-is.
5. **Treat the DAG's unmeasured nodes as the edge of the claim.** No method recovers IMDC risk or
   later lines of therapy from data that doesn't contain them.

## Knobs

| want to | change |
|---|---|
| add a feature | `SIGNATURES` / `SINGLE_GENES` in `common.py`, re-run `02` → `05` |
| see plots inline | drop `matplotlib.use("Agg")` from each notebook's imports cell |
| change the RMST horizon | `TAU` in `04_q2_hte.ipynb` (currently 18 months) |
| tighten/loosen portability | the four thresholds in the `sc["portable"]` expression in `03` |
| make `04` faster | lower `n_estimators` in `make_cf`, and the `range(40)` permutation loop |
| use the mutation layer | `data/derived/javelin_mutations.pkl` — parsed, indexed, unused |

Reproducibility: `00`, `01`, `02`, `05` and `06` are fully deterministic; the only two notebooks
with randomness seed it explicitly (`rng` in `03`, `SEED = 11` in `04`). Every notebook is
file-to-file, so re-running one from a clean kernel gives the same output.
