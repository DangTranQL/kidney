# Candidate cohorts: what exists, what it would add, how to get it

Survey done 2026-12-18, looking for cohorts like JAVELIN 101 — RCC, transcriptome, **treatment
recorded**, outcome recorded — to widen the evidence base beyond one trial.

**The headline:** almost every RCC trial transcriptome is controlled-access (EGA / dbGaP / Roche
data-use agreements). There is **one excellent open exception** — Braun 2020 / CheckMate — and
one small open extra. Everything else is a weeks-long application.

> ### Status, 2026-12-18: CheckMate is **in the pipeline**
> Tables S1–S4 downloaded to `data/checkmate/` and converted to CSV. Built by
> `src/01b_build_checkmate.ipynb`; analysed in `src/04b_q2_checkmate.ipynb` and folded into
> Q1 and Q3. The published CM-025 OS result reproduces (26.0 vs 19.7 months vs published
> 25.0 vs 19.6). See [REPORT.md](REPORT.md).

---

## Ranked shortlist

| # | Cohort | Treatments | n (RNA) | Randomised? | Access | Effort |
|---|---|---|---|---|---|---|
| **1** | **Braun 2020 — CheckMate 009 + 010 + 025** | **nivolumab vs everolimus** | 311 | CM-025 yes | **Open supplement** | ✅ **done** |
| 2 | Beuselinck — E-MTAB-3267 | sunitinib only | 53 | no | **fully open, I can fetch it** | medium (microarray, needs RMA) |
| 3 | IMmotion151 | atezolizumab+bev vs sunitinib | 823 | yes | EGA controlled + Roche DUA / Vivli | weeks |
| 4 | IMmotion150 | atezo ± bev vs sunitinib | 263 | yes | EGA controlled, Roche proprietary | weeks |
| 5 | Miao 2018 (Science) | mixed ICB | ~35 RCC | no | dbGaP phs001493 controlled | weeks, small |
| 6 | BIONIKK | nivo / nivo+ipi / TKI | ~154 | partly | no public deposit found | unavailable |

---

## 1. Braun et al. 2020 — CheckMate 009/010/025 ← **the one to take**

*Nat Med* 26, 909–918. "Interplay of somatic alterations and immune infiltration modulates
response to PD-1 blockade in advanced clear cell renal cell carcinoma."

**Why this is the right second cohort — it is not a repeat of JAVELIN.**

| | JAVELIN 101 (have) | CheckMate (proposed) |
|---|---|---|
| Experimental arm | avelumab + axitinib (PD-L1 + VEGFR-TKI) | **nivolumab** (PD-1 monotherapy) |
| Control arm | sunitinib (VEGFR-TKI) | **everolimus** (mTOR inhibitor) |
| Line | 1st line | 2nd+ line (refractory) |
| Endpoint | PFS | **PFS *and* OS** |

Every axis differs. That makes it a genuine test rather than a replication: JAVELIN asks
"IO+TKI vs TKI", CheckMate asks "IO alone vs a non-VEGF control". If the angiogenesis-vs-immune
split I found in Q2 is real biology rather than a quirk of the VEGF-TKI comparator, **it should
change shape here in a predictable way** — angiogenesis should matter much less when neither arm
targets VEGF. That is a falsifiable prediction my current results make, and this cohort tests it.

It also fixes the biggest structural hole in the project: **JAVELIN gave me PFS only.**
CheckMate reports OS too, so overall survival stops being TCGA-only.

**What's in the supplement** (the data-availability statement says all relevant data are
included with the manuscript; only the WES went to EGA):

| Table | Contents | Size |
|---|---|---|
| S1 | Clinical + immune phenotype for the CheckMate cohorts | 540 KB |
| S2 | Somatic mutations (MAF) | 12 MB |
| S3 | Copy-number alterations (GISTIC2, n=417) | 1.1 MB |
| **S4** | **Normalized RNA expression matrix + ssGSEA scores + CIBERSORTx deconvolution + ERV expression** | **106 MB** |

S4 is the same shape as the JAVELIN supplement I already parse — a normalized matrix plus
precomputed pathway scores — so it drops into the existing `02_signatures` recipe directly.

### Acquired, and what was actually in it

Downloaded manually (PMC and nature.com both refuse non-browser clients, so this step needed a
browser). All four tables are now in `data/checkmate/`, converted to CSV by `src/xlsx2csv.py`.

S1 turned out to be far richer than its caption suggests — 1006 patients × 121 fields:

- `Cohort` / `Arm`, **`PFS`, `PFS_CNSR`, `OS`, `OS_CNSR`** (both endpoints)
- **`IMDC` and `MSKCC` risk**, sarcomatoid status, prior-therapy count — the exact confounders
  JAVELIN lacked, which were a named limitation of the earlier report
- `TMB_Counts`, tumour purity, ploidy, WGII, ITH, CD8 immunofluorescence, `ImmunoPhenotype`
- **Driver mutation status** (VHL, PBRM1, BAP1, SETD2, KDM5C, TP53, MTOR, PTEN, TSC1…) for 454
- GISTIC amplification/deletion peaks incl. 9p21.3 and 14q32.33, for 417
- **Author-computed signature scores** (`Angio`, `Teff`, `Myeloid`, `Javelin`, `Merck18`) — used
  in `02` to validate my own scoring recipe (median ρ = **0.990**)

Two traps found and handled:

1. **The censoring flag is inverted relative to JAVELIN**: here `CNSR == 1` is the *event*.
   Caught by the sanity check, which only reproduces the published OS under that reading.
2. `RNA_ID` uses **four different ID conventions** across sequencing batches
   (`G138701_RCCBMS-…`, `EA595454`, `RCC_93_T_SCR`, `P66425-…`). All four S4 sheets key on
   exactly those strings, so the join is exact — 311/311 on every sheet.

---

## 2. Beuselinck — ArrayExpress E-MTAB-3267

Verified open, no application needed. I confirmed via the EBI BioStudies API:

- 59 Affymetrix HuGene 1.0ST CEL files (53 tumours + 6 normals), ~26 MB each, ~1.5 GB total
- The sample annotation (SDRF) **does** carry outcome:
  `clinical treatment` (all "sunitinib given"), `sunitinib response` (PD/SD/PR/clinical benefit),
  `progression`, `progression free survival`

**What it would add:** a third independent cohort for Q1 effect transfer, specifically under
sunitinib — directly comparable to the JAVELIN sunitinib arm. It is the origin of the ccrcc1–4
subtypes that the BIONIKK trial was built on.

**What it would cost:** it is **microarray, not RNA-seq**, so it needs RMA normalisation
(R/`oligo`) and brings a third platform into the comparison. Single-arm, so it is useless for Q2.
n=53 is small.

**My read:** worth doing *after* CheckMate, not instead of it. Say the word and I'll pull it.

---

## 3–4. IMmotion151 / IMmotion150

The best long-term additions — IMmotion151 is 823 patients, randomised, atezolizumab+bevacizumab
vs sunitinib, and it is the source of the IMmotion angiogenesis/Teff signatures I'm already
scoring. But: EGA controlled access (accessions reported inconsistently across papers —
EGAS00001004353 is the most commonly cited for 151), Roche holds the data as proprietary, a
data-use agreement is required for non-commercial academic use, and clinical trial data routes
through <https://vivli.org/>.

**If you want these, start the application now and work with CheckMate meanwhile** — the approval
is the long pole, not the analysis.

---

## 5–6. Miao 2018, BIONIKK

- **Miao 2018** (*Science*): dbGaP phs001493, controlled. Only ~35 RCC patients with RNA — too
  small to carry its own analysis.
- **BIONIKK**: biomarker-driven, molecularly assigned (nivo / nivo+ipi / TKI by ccrcc group),
  which would be a fascinating external test of a treatment-assignment policy. **But I could not
  find any public deposit of its transcriptome data**, and its arms are small. Not actionable.

---

## What I'd do with CheckMate once the two files land

**Rebuild** — a new `01b_build_checkmate.ipynb` parsing S1 + S4 into the same patient-table shape
as JAVELIN, with the same sanity check as `01`: re-derive the published CM-025 nivolumab-vs-
everolimus OS result before trusting anything.

**Q1 gets a third cohort.** Effect transfer stops being a two-point comparison. A feature that
holds in TCGA, the JAVELIN sunitinib arm *and* the CheckMate everolimus arm is portable in a far
stronger sense than anything I can currently claim.

**Q2 gets an independent replication with different drugs.** Re-run the whole pseudo-RMST CATE
machinery on CM-025, and — the real test — check whether the JAVELIN-derived benefit model
*transfers*. The specific prediction to test: angiogenesis features should lose most of their
effect-modifying power when the comparator is everolimus rather than sunitinib.

**Q3 gets an OS endpoint outside TCGA**, so the progression ladder's external rung (F) can use
overall survival instead of PFS-under-sunitinib.

**The DAG gets its treatment node generalised** from one drug pair to a drug *class* contrast.

---

## Honest limits of this survey

- I verified access status for Braun (open supplement, blocked to automated clients) and
  Beuselinck (open, files listed) **directly**. IMmotion, Miao and BIONIKK access status comes
  from papers' data-availability statements via search, not from the repositories themselves.
- EGA accession numbers for IMmotion are reported inconsistently across secondary papers; confirm
  against the primary paper before applying.
- I did not open the Braun .xlsx files, so the exact column names in S1 and S4 are unconfirmed.
  The first thing `01b` will do is print them.
