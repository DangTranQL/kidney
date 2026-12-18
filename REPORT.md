# Renal cell carcinoma: evidence base for a causal ML framework

Analysis of TCGA-KIRC, JAVELIN Renal 101 and CheckMate 009/010/025,
organised around three questions. For how the code itself works, see
**[WALKTHROUGH.md](WALKTHROUGH.md)**. Every number below is reproduced by the notebooks in
[src/](src/); tables are in [results/tables/](results/tables/) and figures in
[results/figures/](results/figures/).

## What the data actually supports

| Cohort | n | Design | Endpoint | Treatment |
|---|---|---|---|---|
| TCGA-KIRC (GDC/STAR, TPM) | 533 primary tumours + 72 matched normals | observational, mostly localised, resected | OS (175 deaths, median follow-up 47 months) | **not recorded** |
| JAVELIN Renal 101 | 886 randomised (726 with RNA-seq) | **randomised phase III**, 1L metastatic | PFS (422 events) | avelumab+axitinib vs sunitinib |
| CheckMate 009/010/025 | 1006 (311 with RNA-seq; 250 of them randomised) | **randomised phase III** (CM-025), 2L+ refractory | **PFS *and* OS** (191 OS events in the RNA subset) | nivolumab vs everolimus |

The structural facts that shape every design choice:

1. **Treatment effects are identifiable only in the two trials** (randomisation).
   TCGA has no treatment column at all.
2. **Progression biology is observable only in TCGA** — it is the only cohort with normal
   tissue, a stage range and untreated natural history.
3. **The two trials are not replicates of each other.** Every axis differs:

| | JAVELIN 101 | CheckMate 025 |
|---|---|---|
| experimental arm | avelumab + axitinib (PD-L1 + VEGFR-TKI) | **nivolumab** (PD-1 monotherapy) |
| control arm | sunitinib (VEGFR-TKI) | **everolimus** (mTOR inhibitor) |
| line | 1st | 2nd+, refractory |
| endpoint with the benefit | PFS | **OS** (nivolumab did *not* improve PFS) |

That contrast is the point: it turns "does the benefit structure replicate?" into a real
test rather than a repetition. No cross-cohort claim is ever about absolute risk — only
about *direction and rank*.

**Both pipelines are checked against their own published primary results before use:**

| Cohort | Reproduced here | Published |
|---|---|---|
| JAVELIN 101 (PFS) | 12.45 vs 8.38 mo, p = 5×10⁻⁶ | 13.8 vs 8.4 mo |
| CheckMate 025 (OS) | **25.99 vs 19.68 mo**, p = 4×10⁻⁴ | 25.0 vs 19.6 mo (HR 0.73) |
| CheckMate 025 (PFS) | 3.94 vs 4.60 mo | 4.6 vs 4.4 mo (not significant) |

These are smoke tests, not results. Each one caught something: the JAVELIN check pins the
`CNSR == 0` event convention, and the CheckMate check revealed that **its convention is
inverted** — there `CNSR == 1` is the event. Under the JAVELIN reading, CheckMate would have
reported 123 OS events instead of 283 and the trial's result would have vanished.
See [javelin_km_sanity_check.csv](results/tables/javelin_km_sanity_check.csv) and
[checkmate_km_sanity_check.csv](results/tables/checkmate_km_sanity_check.csv).

A third check, new with CheckMate: Braun et al. publish their own per-patient scores for five
signatures I compute independently from the expression matrix. **My recipe reproduces theirs at
ρ = 0.970–0.995 (median 0.990)** on the same 311 patients
([checkmate_score_recipe_check.csv](results/tables/checkmate_score_recipe_check.csv)) — an
external validation of the whole signature layer on a cohort it was never tuned on.

---

## Q1 — Which features predict across cohorts?

Portability was decomposed into things that fail independently, because treating them
as one question is how non-reproducible biomarkers get built.

> **Note (2026-12-18).** The legacy UCSC Xena matrix (RSEM/hg19) was dropped from the pipeline:
> it predates GDC harmonisation, and its only role here was as a measurement replicate. See
> *What dropping Xena changed*, below — it cost nothing and fixed a silent bug.

**1. Construct transfer.** Does a feature keep the same relationships to other features in a
different cohort? Across all three cohorts the feature–feature correlation structure transfers at:

| pair | mean ρ | median ρ |
|---|---|---|
| TCGA ↔ JAVELIN | 0.746 | 0.796 |
| TCGA ↔ CheckMate | 0.698 | 0.758 |
| **JAVELIN ↔ CheckMate** | **0.814** | **0.843** |

The ordering is itself a finding: **the two metastatic cohorts resemble each other more than
either resembles primary resected disease**, even though they differ in line of therapy,
platform and fixation. Primary-vs-metastatic is the bigger divide than trial-vs-trial.

Immune features transfer almost perfectly (LAG3 0.96, Treg 0.95, IFNG 0.94, CD8A 0.93,
CTLA4 0.93); HIF1A (0.30), hypoxia (0.35), TGFB1 (0.36) and PBRM1 (0.39) do not.
**38 of 53 features are construct-stable across all three cohorts.**

**2. Effect transfer.** Comparing prognostic z-scores between the control arms of each cohort
([q1_effect_transfer.png](results/figures/q1_effect_transfer.png)):

| pair | ρ | p |
|---|---|---|
| TCGA OS ↔ JAVELIN sunitinib PFS | **0.694** | 8.1×10⁻⁹ |
| TCGA OS ↔ CheckMate everolimus OS | **0.414** | 0.002 |
| JAVELIN sunitinib PFS ↔ CheckMate everolimus OS | 0.224 | 0.11 |

**12 features pass all three criteria** on TCGA + JAVELIN (same direction, significant in both,
construct-stable) — but only **one (SAA1) survives when CheckMate is added as a third test**.
That is not a technicality, and the next section explains why it is the most important result
in Q1.

| portable, risk-increasing | portable, protective |
|---|---|
| Cell cycle (HR 1.59 / 1.57), TOP2A, MKI67, SAA1, IL6, **CXCL8** (1.30 / 1.19) | KDR (0.64 / 0.66), FLT1, EPAS1, ESM1, JAVELIN-angio24 (0.59 / 0.62), IMmotion-angio |

The informative failure in the two-cohort comparison: **the T-cell/checkpoint axis is prognostic
in TCGA but flat in metastatic disease.** FOXP3 (HR 1.31, p<0.001 in TCGA) and CTLA4 (1.31) have
HR ≈ 1.01 and 1.08 in the JAVELIN sunitinib arm. These features measure beautifully and transfer
as constructs — their *effect* is what is context-dependent.

### The main Q1 result: prognosis decays with line of therapy

Adding CheckMate turned a two-point comparison into a gradient, and the gradient is the finding.
Median |prognostic z| across the 53 features:

| cohort | setting | median \|z\| |
|---|---|---|
| TCGA | untreated, mostly stage I–III | **2.49** |
| JAVELIN sunitinib arm | 1st-line metastatic | **1.45** |
| CheckMate everolimus arm | 2nd+ line, refractory | **0.86** |

In the CheckMate everolimus arm the strong TCGA/JAVELIN features are essentially inert:
KDR HR 0.95, EPAS1 0.94, FLT1 0.90, JAVELIN-angio24 0.87, Cell cycle 1.00, MKI67 0.94,
TOP2A 1.03 — all hugging 1.0.

**This is not low power.** That arm has 108 OS events in 130 patients, which comfortably detects
an HR of 0.64. Formally testing whether each CheckMate log-HR differs from its TCGA value,
**7 of 8 key features have CheckMate confidence intervals that exclude the TCGA hazard ratio**:

| feature | TCGA HR | CheckMate HR (95% CI) | p for difference |
|---|---|---|---|
| KDR | 0.644 | 0.952 [0.80, 1.14] | **0.0006** |
| EPAS1 | 0.666 | 0.944 [0.78, 1.14] | **0.003** |
| Cell cycle | 1.592 | 1.004 [0.77, 1.32] | **0.004** |
| MKI67 | 1.319 | 0.944 [0.78, 1.14] | **0.007** |
| JAVELIN-angio24 | 0.586 | 0.868 [0.66, 1.15] | **0.021** |
| TOP2A | 1.361 | 1.027 [0.85, 1.24] | **0.026** |
| FLT1 | 0.700 | 0.901 [0.74, 1.09] | **0.032** |
| IMmotion-angio | 0.703 | 0.866 [0.68, 1.10] | 0.151 |

**Interpretation.** CheckMate patients have already progressed on a VEGF-targeted agent, so the
angiogenesis axis has been consumed as a selection filter — everyone still in the trial is
angio-refractory — and everolimus does not target VEGF anyway. Proliferation flattens too, which
is consistent with a compressed prognostic range in heavily pre-treated disease.

So the honest statement of Q1 is not "these 12 features are portable". It is:

> **Portability is conditional on disease context and prior therapy, not an intrinsic property of
> a feature.** A biomarker validated in untreated or 1st-line disease should be assumed *not* to
> hold in the refractory setting until shown otherwise.

**Angiogenesis and proliferation remain the portable prognostic axes for untreated and 1st-line
disease** — which is where they are used — but they are the wrong axes for refractory disease.

**3. Model transfer** ([q1_model_transfer.csv](results/tables/q1_model_transfer.csv)):

| trained on | applied to | C-index |
|---|---|---|
| TCGA OS | TCGA OS (5-fold CV) | 0.705 |
| TCGA OS | JAVELIN **sunitinib** PFS | **0.628** |
| TCGA OS | JAVELIN **ave+axi** PFS | **0.560** |
| JAVELIN sunitinib PFS | JAVELIN sunitinib (CV) | 0.667 |
| JAVELIN sunitinib PFS | TCGA OS | 0.602 |

A model trained on untreated, mostly localised disease retains most of its discrimination in
treated metastatic disease **on the VEGF-TKI arm** (0.628 of an internal ceiling of 0.667) but
loses it on the immunotherapy combination (0.560). That drop is not noise — it is the signature
of effect modification, and it is the bridge into Q2.

---

## Q2 — Which patients benefit most from which therapy?

This is the identified causal question in the project: both trials are randomised, so
exchangeability holds by design and only censoring and overfitting need handling.
**With two independent randomised trials, Q2 now has a replication arm.**

### Q2a — JAVELIN 101 (avelumab+axitinib vs sunitinib, PFS)

**Design.** Outcome = jackknife pseudo-observations of restricted mean PFS to 18 months,
computed within arm. (A 12-month landmark with IPCW was tried first and discarded: it throws
away the 36% censored before 12 months, and the resulting CATE failed honest validation —
calibration r = −0.42, negative Qini. The pseudo-RMST version keeps all 726 patients and reads
directly as *months of PFS gained*.) CATEs are 5-fold cross-fitted, so every patient's predicted
benefit comes from a model that never saw them.

**Effect modification screen** ([q2_interaction_screen.csv](results/tables/q2_interaction_screen.csv)):
6 features at FDR < 0.10, 12 at nominal p < 0.05. Angiogenesis features have interaction HR > 1
(high angiogenesis → *less* benefit from adding immunotherapy; sunitinib already works well there);
proliferation and PD-L1/T-effector features have interaction HR < 1.

**Subgroups** ([q2_subgroup_effects.csv](results/tables/q2_subgroup_effects.csv)) reproduce the
published biomarker result and sharpen it by crossing the two signatures:

| subgroup | n | HR (ave+axi vs sunitinib) | RMST gain |
|---|---|---|---|
| ITT (RNA-seq) | 726 | 0.66 | +2.1 mo |
| **immune-high / angio-low** | 180 | **0.41** (p<0.001) | **+4.6 mo** |
| immune-low / angio-low | 183 | 0.58 | +2.9 mo |
| immune-high / angio-high | 183 | 0.82 (p=0.38) | +0.7 mo |
| **immune-low / angio-high** | 180 | **0.99** (p=0.98) | **+0.2 mo** |
| PD-L1+ / PD-L1− | 516 / 210 | 0.58 / 0.91 | +2.8 / +0.5 mo |

A 2×2 of two expression signatures separates an 11-fold difference in RMST gain — and does so
far better than PD-L1 IHC, the approved companion marker.

**Multivariable CATE, honestly evaluated** ([q2_cate_summary.png](results/figures/q2_cate_summary.png)):

- Causal forest and X-learner agree at ρ = 0.90
- GATES are monotone: Q1 +1.04 → Q4 +3.76 months; HR 0.82 → 0.48
- Best-linear-projection calibration coefficient **1.21 (p = 0.045)** — ≈1.0 is perfect calibration
- Qini **+0.23**; permutation null for *any* heterogeneity: **p = 0.024**
- Top CATE drivers: PD-L1 mRNA (+), angiogenesis (−), age (−), KDR (−), cell cycle (+)

**The policy conclusion is the honest one:** predicted CATE ranges from −0.13 to +4.19 months,
i.e. **essentially no one is predicted to do better on sunitinib.** "Treat all with ave+axi"
(11.54 months RMST) and "treat if CATE>0" (11.59) are indistinguishable, and all biomarker-
restricted policies are *worse* than treating everyone
([q2_policy_value.csv](results/tables/q2_policy_value.csv)). Heterogeneity here is real and
well-calibrated, but it is heterogeneity **of magnitude, not of sign**. For a causal ML framework
this is the key design lesson: with a uniformly superior arm, optimising a treatment-assignment
policy has no room to beat "treat everyone" — the value of a CATE model lies in prioritisation,
de-escalation and trial enrichment, not in choosing between arms.

---

### Q2b — CheckMate 025 (nivolumab vs everolimus, OS): the replication fails

Same machinery, re-run on the second trial: jackknife pseudo-RMST, cross-fitted causal forest
and X-learner, and the same five-test validation battery
([q2cm_summary.png](results/figures/q2cm_summary.png)).

Two design choices come from the trial, not from convenience. **The outcome is OS, not PFS** —
nivolumab did not improve PFS in CM-025 (3.94 vs 4.60 months reproduced here), so running this on
PFS would measure the wrong thing. And **only CM-025 is used** (n=250 with RNA-seq): CM-009 and
CM-010 are single-arm, so they carry no contrast. ATE = **+1.97 months** of restricted mean OS.

**The CATE model does not survive its own validation:**

| test | JAVELIN (Q2a) | CheckMate (Q2b) |
|---|---|---|
| GATES calibration r, causal forest | **+0.87** | **−0.72** |
| GATES calibration r, X-learner | +0.98 | **−0.99** |
| BLP coefficient (1.0 = calibrated) | **+1.20** (p=0.045) | **−6.51** (p=0.031) |
| learner agreement ρ | **0.90** | 0.55 |
| permutation null for *any* heterogeneity | **p = 0.024** | **p = 0.951** |

The permutation test is the decisive one. The observed CATE spread (sd 0.164) is *below* the
null obtained by shuffling the arm label (0.336 ± 0.135) — the forest finds no splits worth
making. Combined with negative out-of-sample calibration, the signature of fitting noise, the
conclusion is: **no usable benefit heterogeneity is detectable in CheckMate 025 from this
feature set.**

**And the JAVELIN model does not transfer** ([q2cm_javelin_transfer.csv](results/tables/q2cm_javelin_transfer.csv)).
Training the benefit model on JAVELIN and scoring CheckMate patients with it:

| metric | value | reading |
|---|---|---|
| transfer GATES calibration r | **+0.06** | no relationship |
| transfer BLP coefficient | **−0.82** (p = 0.64) | no signal (1.0 would be perfect) |
| ρ with CheckMate's own CATE | **−0.12** | the two disagree |

**This was a prediction, not a post-hoc observation.** Q1 showed that the angiogenesis and
proliferation axes go flat in refractory disease. The JAVELIN CATE is driven by exactly those
axes. So the JAVELIN benefit model *should* fail here — and it does.

### Why it fails: the effect modifier is the comparator, not the patient

The effect-modification screen points the *opposite way* in the two trials
([q2cm_interaction_screen.csv](results/tables/q2cm_interaction_screen.csv)):

| feature | JAVELIN interaction | CheckMate interaction |
|---|---|---|
| angiogenesis (FLT1, angio24, VEGFA) | HR > 1 — high angio ⇒ **less** benefit from adding IO | HR < 1 — high angio ⇒ **more** benefit from IO |
| proliferation (Cell cycle, MKI67) | HR < 1 — high proliferation ⇒ more benefit | HR > 1 — high proliferation ⇒ less benefit |

There is a clean mechanistic reading. In JAVELIN the comparator is a VEGFR-TKI, so angio-high
patients already do well on the control arm and the incremental benefit of adding immunotherapy
is small. In CheckMate the comparator is everolimus, which does not target VEGF, so angio-high
patients have no effective control option and the immunotherapy arm looks relatively better.

> **The modifier is not "angiogenesis". It is "angiogenesis × whether the control arm targets
> angiogenesis".** The interaction is with the comparator, and a CATE model that does not
> represent the comparator explicitly will silently encode it and fail to transfer.

Honest caveats: none of the CheckMate interactions survive FDR correction (best FDR 0.21), so
the *direction flip* is a mechanistically coherent pattern rather than an established fact. And
n=250 with 191 OS events is much smaller than JAVELIN's 726 — "no detectable heterogeneity" is
not "no heterogeneity". But the permutation result argues this is absence of signal rather than
mere lack of power.

---

## Q3 — Which genes and pathways drive progression?

Built as a ladder so the causal strength of each rung is explicit.

**A. Transformation axis** (DESeq2, 72 tumour/normal pairs): 2,394 up and 1,728 down at
padj<0.01, |LFC|>1. Down-regulated genes are the nephron programme (*UMOD, AQP2, SLC12A1,
CLDN8, KCNJ1*), up-regulated are the ccRCC set (*FDCSP, PAEP, FABP7, NPTX2*) — a correct-looking
tumour-vs-normal contrast, but note this is transformation, **not** progression.

**B+C. Progression and survival.** Stage IV vs I: 4,650 genes at FDR<0.05; grade 4 vs 1–2: 8,370;
M1 vs M0: 1,997. Genome-wide Cox on OS (vectorised Breslow score test, validated against exact
Cox fits to 3 decimal places): 8,073 genes at FDR<0.05 crude, **6,053 surviving stage
stratification**. **3,600 genes are directionally consistent across stage, grade and survival** —
the defensible "progression-associated" set:

- risk: *COL7A1, CDCA3, ZIC2, TROAP, UBE2C, AURKB, HJURP, PLK1, NUF2, EME1* (mitosis/cell cycle)
- protective: *SOWAHB, SLC16A12, CRB3, SORBS2, METTL7A, SELENOP, EMX2, EMCN, PTPRB, TEK* (differentiated tubule and endothelium)

**D. Pathways** (GSEA against the trial's own 58 gene sets, so TCGA enrichment and JAVELIN
pathway scores are literally the same objects): ranked by survival risk, Cell cycle NES +4.26,
EMT +4.08, Immune response +2.97, organic-acid metabolism −2.95. 18 sets stay significant after
stage stratification, i.e. they carry information **beyond stage**.

**E. Mediator vs direct — the distinction that matters for model specification**
([q3_mediation_by_stage.csv](results/tables/q3_mediation_by_stage.csv)):

| behaviour | features | implication |
|---|---|---|
| **Direct** (<40% attenuated by stage+grade, still p<0.05) | myeloid inflammation (11% attenuated), IL6, KDR, FLT1, FAO/OXPHOS, CDH1, IMmotion-angio | legitimate covariates / upstream nodes |
| **Mediated by stage/grade** (>60% attenuated) | MKI67 (74%), TOP2A (69%), PLOD2 (64%), Treg (84%), FOXP3 (108%), IFNG (103%), LAG3 (107%) | **must not be adjusted for** when estimating upstream effects — conditioning on stage blocks their path |

Proliferation and immune infiltration act on survival largely *through* stage and grade;
angiogenesis and myeloid inflammation act largely *independently of* them. This is exactly the
mediator/confounder decision that determines whether a causal estimate is biased.

**F. External check, now against both treated cohorts**
([q3_tcga_to_treated_pathways.csv](results/tables/q3_tcga_to_treated_pathways.csv)). 60 gene sets
scored in all three cohorts:

| comparison | ρ | p | direction agrees |
|---|---|---|---|
| TCGA OS z ↔ JAVELIN sunitinib PFS z | **0.725** | 6×10⁻¹¹ | 67% |
| TCGA OS z ↔ **CheckMate everolimus OS z** | **0.354** | 0.006 | **70%** |
| JAVELIN sunitinib PFS z ↔ CheckMate everolimus OS z | 0.396 | 0.002 | — |
| TCGA stage-IV-vs-I t ↔ JAVELIN PFS z | 0.676 | 3×10⁻⁹ | — |

The CheckMate column is the stricter test, because it is **endpoint-matched** — TCGA OS against
CheckMate OS, rather than OS against PFS. Transfer is weaker there (0.354 vs 0.725), exactly the
attenuation Q1 documented, but it is still significant and the *direction* agrees for 70% of
pathways — slightly more often than for JAVELIN. So progression biology survives into refractory
disease as a **ranking**, while its effect *magnitudes* shrink toward zero.

Cell cycle, angiogenesis and organic-acid metabolism agree across all three cohorts and in both
the progression and the survival framing.

**The ccRCC immune paradox, quantified.** Immune infiltration is *higher* in stage IV and grade 4
(NES +3.5 / +3.7), associates with worse OS crudely (logHR +0.19), but that association vanishes
entirely on stage adjustment (≈100% attenuated) — and in metastatic disease it flips role
completely, becoming the best predictor of *benefit from immunotherapy* (HR 0.56 vs 0.75). One
variable, three different roles depending on the causal question. Any framework that treats
"immune score" as a single fixed covariate will get at least two of the three wrong.

---

## The resulting causal structure

[results/figures/causal_dag.png](results/figures/causal_dag.png), edge list with per-edge
evidence in [causal_dag_edges.csv](results/tables/causal_dag_edges.csv) — 5 experimental edges,
13 observational, 4 measurement, 4 unmeasured-confounder, 3 from prior biology.
[q3_causal_node_roles.csv](results/tables/q3_causal_node_roles.csv) assigns each candidate node
the role it is actually eligible to play:

- **Treatment effect modifiers** (Q2, experimentally supported): JAVELIN-angio24, KDR, FLT1,
  IMmotion-angio, ESM1, cell cycle, MKI67
- **Direct prognostic nodes** (Q1/Q3): SAA1, IL6, myeloid inflammation, EPAS1
- **Mediators via stage/grade** (Q3): TOP2A, Treg, FOXP3, LAG3, IFNG, PLOD2, VIM, CTLA4
- **Not supported**: EMT-stroma composite, hypoxia (fails measurement transfer first)

## What this means for building the model

1. **Don't pool the cohorts into one training set.** Use TCGA to learn structure and the
   progression/mediation layer; use the two trials to identify treatment effects. Transfer
   *constraints* (which edges exist, which features are stable), not parameters.

2. **Put line of therapy and comparator class in the model as explicit nodes.** This is the
   single biggest change the CheckMate data forces. Prognostic strength decays with line
   (median |z| 2.49 → 1.45 → 0.86), and the sign of effect modification depends on what the
   control arm targets. A model fitted on one trial silently absorbs both into its coefficients
   and then fails to transfer — demonstrated directly in Q2b.

3. **Model the feature layer, not raw genes**, and filter by construct transfer. 38 of 53
   features are construct-stable across all three cohorts; those are the candidate nodes.

4. **Specify stage as a mediator, not a covariate, for proliferation and immune features.**
   The attenuation percentages in Q3-E give the empirical basis.

5. **Treat "immune score" as question-dependent**, with separate nodes for prognosis and for
   treatment-effect modification.

6. **Validate every CATE model with the full battery, and be willing to publish the negative.**
   GATES + BLP + Qini + a permutation null. In JAVELIN that battery passed; in CheckMate it
   failed decisively, and the failure is more informative than the JAVELIN success because it
   bounds where benefit models can be trusted. ATE recovery is not a validation — every model
   passes it.

7. **Expect heterogeneity of magnitude, not of sign.** In JAVELIN no targeted policy beat
   "treat everyone"; in CheckMate there was no usable heterogeneity at all. The value of a CATE
   model in RCC is prioritisation, trial enrichment and de-escalation — not arm selection.

## What dropping Xena changed

The UCSC Xena matrix (RSEM/hg19) was the pre-GDC legacy pipeline, kept here only as a
*measurement replicate* — the same 533 tumours processed by different software — which gave a
cross-pipeline reliability score used as a fourth portability filter. It has now been removed.
The archived outputs are in [results/_legacy_xena/](results/_legacy_xena/).

**Cost: none.** The reliability filter was **non-binding** — every feature it rejected was
already rejected by construct transfer. The portable set did not lose a single member.

**Benefit: it fixed a silent bug.** Features had to be scorable in *all* matrices to enter the
analysis. The legacy Xena annotation calls interleukin-8 by its deprecated symbol **`IL8`**,
whereas GDC and JAVELIN both use the current **`CXCL8`** — so `CXCL8` matched in two of three
matrices and was dropped **from the entire analysis**: every table, every model, all 52 features.

Removing Xena restores it. The feature set is now 53, and `CXCL8` lands straight in the portable
set (TCGA OS HR **1.30**, p=2×10⁻⁴; JAVELIN sunitinib PFS HR **1.19**, p=0.01; construct
transfer 0.90) — a well-known marker of immunotherapy resistance in RCC that this pipeline had
been discarding on an annotation technicality.

Net effect: **11 portable features → 12**, and one fewer criterion to satisfy.

What was genuinely lost is the *empirical* basis for the DAG's measurement edges. Those four
edges are now one edge typed `prior` rather than `measurement`, and the DAG has 26 edges rather
than 29. The descriptive finding itself still stands as a recorded result: median per-gene
Spearman between the two pipelines was 0.83, with 42% of genes below 0.80.

## Honest limitations

- **TCGA has no treatment and no progression endpoint in this download.** OS in a mostly
  localised, resected cohort is a weak proxy for progression, and the absence of treatment means
  no observational treatment-effect estimate is possible — correctly so, given unmeasured IMDC
  risk, performance status and subsequent lines of therapy.
- **JAVELIN has PFS only, no OS, no IMDC risk, no sarcomatoid status, no prior nephrectomy** in
  the supplement, so CATE models on that cohort cannot adjust for or discover effects involving
  them. CheckMate *does* supply IMDC/MSKCC risk, sarcomatoid status and prior-therapy count,
  which is why the JAVELIN limitation is now visible as a limitation rather than a blind spot.
- **CheckMate is small for heterogeneity work**: 250 randomised patients with RNA-seq against
  JAVELIN's 726. Its negative CATE result is supported by the permutation null, but a modest
  true effect would not be detectable.
- **CheckMate is 95% FFPE and 2nd+ line.** Fixation and heavy pre-treatment are confounded with
  the refractory setting, so "prognosis decays with line of therapy" is the most natural reading
  of the Q1 attenuation but not the only one — an FFPE/platform contribution cannot be excluded
  from these data alone.
- Stage is missing for 17% and grade for 19% of TCGA patients (the mediation analysis runs on
  n=426), because those samples carry a non-KIRC diagnosis record in the GDC colData.
- Supplementary table S20 (FCGR genotypes) was excluded: its IDs are in a different anonymisation
  namespace and have zero overlap with the clinical IDs.
- The CATE is estimated on 18-month restricted mean PFS; JAVELIN follow-up in this cut tops out
  at 23.6 months, so nothing can be said about long-term or OS benefit.
- **Measurement error is now assumed, not measured.** With the second TCGA pipeline gone there
  is no longer any empirical handle on how much of a feature is assay artefact. The one partial
  replacement is the recipe check against Braun's published scores (median ρ = 0.990), which
  validates the *scoring* step but not the upstream sequencing and normalisation.

## Highest-value next additions

1. **TCGA-CDR (Liu et al., Cell 2018)** — supplies PFI, DSS and curated stage for all KIRC
   patients. This would replace the weak OS proxy with a real progression endpoint and recover
   the ~100 patients currently lost to missing stage. Single public file; biggest return per effort.
2. **TCGA somatic mutations / CNV** (VHL, PBRM1, BAP1, SETD2, 9p21, 14q loss) — currently the
   driver layer of the DAG rests on prior biology only, while JAVELIN *has* mutation data (18,241
   genes × 738 patients, already parsed to `data/derived/javelin_mutations.pkl` and unused so far).
3. ~~A third cohort with IO treatment and OS.~~ **Done** — CheckMate 009/010/025 is in the
   pipeline as of 2026-12-18. The next cohort that would add something genuinely new is
   **IMmotion151** (atezolizumab+bevacizumab vs sunitinib, 823 patients, randomised): it is a
   1st-line trial with a VEGF-targeting comparator, so it would separate "line of therapy" from
   "comparator class" — the two explanations currently entangled in the Q1 and Q2b results.
   It needs an EGA/Roche data-use agreement; see [DATASETS.md](DATASETS.md).
4. **Mutations and CNV are now available and still unused.** CheckMate ships driver status
   (VHL, PBRM1, BAP1, SETD2, KDM5C, TP53…) for 454 patients and GISTIC peaks for 417, and
   JAVELIN has an 18,241-gene mutation matrix. This is the quickest way to put real evidence
   under the DAG's driver layer, which currently rests on prior biology alone.
