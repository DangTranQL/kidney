# Renal cell carcinoma: evidence base for a causal ML framework

Analysis of TCGA-KIRC (two independent processing pipelines) and JAVELIN Renal 101,
organised around three questions. For how the code itself works, see
**[WALKTHROUGH.md](WALKTHROUGH.md)**. Every number below is reproduced by the notebooks in
[src/](src/); tables are in [results/tables/](results/tables/) and figures in
[results/figures/](results/figures/).

## What the data actually supports

| Cohort | n | Design | Endpoint | Treatment |
|---|---|---|---|---|
| TCGA-KIRC (GDC/STAR, TPM) | 533 primary tumours + 72 matched normals | observational, mostly localised, resected | OS (175 deaths, median follow-up 47 months) | **not recorded** |
| TCGA-KIRC (Xena/RSEM, hg19) | same 533 tumours | same patients, different pipeline | — | — |
| JAVELIN Renal 101 | 886 randomised (726 with RNA-seq) | **randomised phase III**, 1L metastatic | PFS (422 events) | avelumab+axitinib vs sunitinib |

The single most important structural fact: **treatment effects are identifiable only in
JAVELIN** (randomisation), and **progression biology is observable only in TCGA**
(normal tissue, stage range, long follow-up). The two cohorts are complementary, not
interchangeable — TCGA patients are mostly stage I–III and untreated, JAVELIN patients
are all metastatic and treated. Any cross-cohort claim must be about *direction and rank*,
never about absolute risk.

Sanity check that the whole pipeline is wired correctly: re-deriving JAVELIN's primary
result from the supplement gives median PFS **12.45 months (ave+axi) vs 8.38 (sunitinib),
log-rank p = 5×10⁻⁶** — matching the published 13.8 vs 8.4 (the small gap is the biomarker
subpopulation and data cut). See [javelin_km_sanity_check.csv](results/tables/javelin_km_sanity_check.csv).

---

## Q1 — Which features predict across cohorts?

Portability was decomposed into three things that fail independently, because treating them
as one question is how non-reproducible biomarkers get built.

**1. Measurement transfer.** The same 533 tumours were processed by two pipelines (UCSC Xena
RSEM/hg19 vs GDC STAR/GENCODE v36). Median per-gene Spearman is 0.83, but **42% of genes fall
below ρ = 0.80** — and the unreliable ones are systematically the low-variance genes
([qc_platform_concordance.png](results/figures/qc_platform_concordance.png)). At the signature
level, median reliability is 0.93, but hypoxia (0.72), FAO/OXPHOS (0.58) and the chromatin
drivers *BAP1* (0.57), *KDM5C* (0.80), *SETD2* (0.84), *VHL* (0.85) are fragile. **A feature
that changes under a change of aligner cannot be a stable causal node.**

**2. Construct transfer.** Does a feature keep the same relationships to other features in a
different cohort? The full feature–feature correlation structure transfers at ρ = 0.76. Immune
features transfer almost perfectly (LAG3 0.96, Treg 0.96, IFNG 0.95, CD8A 0.94, JAVELIN-26 0.92);
hypoxia (0.36), HIF1A (0.27), TGFB1 (0.35) and PBRM1 (0.39) do not.

**3. Effect transfer.** Prognostic z-scores in TCGA (OS) vs the JAVELIN sunitinib arm (PFS)
correlate at **ρ = 0.69 (p = 1.6×10⁻⁸)**, with 75% sign agreement. **11 features pass all four
criteria** (same direction, significant in both, reliable across pipelines, construct-stable):

| portable, risk-increasing | portable, protective |
|---|---|
| Cell cycle (HR 1.59 / 1.57), TOP2A, MKI67, SAA1, IL6 | KDR (0.64 / 0.66), FLT1, EPAS1, ESM1, JAVELIN-angio24 (0.59 / 0.62), IMmotion-angio |

The informative failure: **the T-cell/checkpoint axis is prognostic in TCGA but flat in
metastatic disease.** FOXP3 (HR 1.31, p<0.001 in TCGA) and CTLA4 (1.31) have HR ≈ 1.01 and 1.08
in the JAVELIN sunitinib arm. These features measure beautifully and transfer as constructs —
their *effect* is what is context-dependent. So **angiogenesis and proliferation are the
portable prognostic axes; immune infiltration is not** (it becomes a *treatment* variable instead — see Q2).

**4. Model transfer** ([q1_model_transfer.csv](results/tables/q1_model_transfer.csv)):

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

This is the one identified causal question in the project: JAVELIN is randomised 1:1, so
exchangeability holds by design and only censoring and overfitting need handling.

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

**F. External check.** Pathway-level effects transfer: TCGA OS z vs JAVELIN sunitinib PFS z
**ρ = 0.725 (p = 6×10⁻¹¹)**, and TCGA stage-IV-vs-I t vs JAVELIN PFS z ρ = 0.676. Cell cycle,
angiogenesis and organic-acid metabolism agree in both cohorts and in both the progression and
the survival framing.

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
   progression/mediation layer; use JAVELIN to identify treatment effects. Transfer *constraints*
   (which edges exist, which features are reliable), not parameters.
2. **Filter the feature space by measurement transfer before anything else.** 7,990 of 13,897
   genes pass ρ≥0.80 + adequate variance; building on the rest is building on pipeline artefacts.
3. **Specify stage as a mediator, not a covariate, for proliferation and immune features.**
   The attenuation percentages in Q3-E give the empirical basis.
4. **Treat "immune score" as question-dependent**, with separate nodes for prognosis and for
   treatment-effect modification.
5. **Expect heterogeneity of magnitude, not of sign**, for ave+axi vs sunitinib. Evaluate CATE
   models with calibration/GATES/Qini and a permutation null — not with ATE recovery, which any
   model passes.

## Honest limitations

- **TCGA has no treatment and no progression endpoint in this download.** OS in a mostly
  localised, resected cohort is a weak proxy for progression, and the absence of treatment means
  no observational treatment-effect estimate is possible — correctly so, given unmeasured IMDC
  risk, performance status and subsequent lines of therapy.
- **JAVELIN has PFS only, no OS, no IMDC risk, no sarcomatoid status, no prior nephrectomy** in
  the supplement, so CATE models cannot adjust for or discover effects involving them.
- Stage is missing for 17% and grade for 19% of TCGA patients (the mediation analysis runs on
  n=426), because those samples carry a non-KIRC diagnosis record in the GDC colData.
- Supplementary table S20 (FCGR genotypes) was excluded: its IDs are in a different anonymisation
  namespace and have zero overlap with the clinical IDs.
- The CATE is estimated on 18-month restricted mean PFS; JAVELIN follow-up in this cut tops out
  at 23.6 months, so nothing can be said about long-term or OS benefit.

## Highest-value next additions

1. **TCGA-CDR (Liu et al., Cell 2018)** — supplies PFI, DSS and curated stage for all KIRC
   patients. This would replace the weak OS proxy with a real progression endpoint and recover
   the ~100 patients currently lost to missing stage. Single public file; biggest return per effort.
2. **TCGA somatic mutations / CNV** (VHL, PBRM1, BAP1, SETD2, 9p21, 14q loss) — currently the
   driver layer of the DAG rests on prior biology only, while JAVELIN *has* mutation data (18,241
   genes × 738 patients, already parsed to `data/derived/javelin_mutations.pkl` and unused so far).
3. **A third cohort with IO treatment and OS** (IMmotion151, CheckMate 009/010/025) to test
   whether the effect-modification structure found in JAVELIN replicates.
