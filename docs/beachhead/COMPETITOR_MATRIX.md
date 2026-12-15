# Competitor matrix — LI-RADS indeterminate liver nodule triage

**Status:** research use only. Nothing in this document is a DeepCatch
performance claim. Every DeepCatch number referenced here is measured
and artifact-backed; every competitor number is a **published or
vendor-stated** figure and is labelled as such.

**Why this document exists.** DeepCatch's beachhead is not "another HCC
classifier". It is the *triage of indeterminate liver nodules* — LI-RADS
LR-3 (and selected LR-4) in a patient with cirrhosis — using a
longitudinal cfDNA fragmentomics trajectory plus imaging and protein
markers, to decide between immediate workup, a 3-month repeat, and
6-month surveillance. This document establishes (a) what the competitive
field actually achieves on that task, (b) whether anyone is doing it, and
(c) what the primary-control design has to look like for the comparison
to be meaningful.

**Search date.** 2026-12-13. All competitor figures are as published on
that date; vendor pages are quoted as vendor claims.

---

## 1. The task, and what makes it different from HCC screening

Most blood-based HCC tests answer a **screening** question: in a
population at risk (cirrhosis, chronic hepatitis B), does this person
have HCC? The prevalence there is low, so the operating point is pushed
toward specificity, and a positive call is an expensive event.

The beachhead task is different. The population is **already enriched**:
every patient in it has an indeterminate nodule. The published base rate
for that population is far higher, and the decision is a **triage**
decision among three options, not a diagnosis.

| population | published HCC prevalence | consequence |
|---|---|---|
| cirrhosis surveillance (CLiMB, n=1,268) | 46/1,268 = **3.6%** | positive call is rare and costly; specificity dominates |
| LR-3 indeterminate observations (n=54) | 13/54 = **24.1%** | positive call is common and cheap; sensitivity and *net benefit* dominate |

The consequence for DeepCatch is not cosmetic. At 24% prevalence, a test
at 90% sensitivity and 75% specificity has a **PPV of 0.53** — roughly
half of its positive calls would be false. The same test at 4%
prevalence has a PPV of 0.12. **The same operating point means
completely different things in the two populations**, so the beachhead
must be evaluated in an LR-3-enriched cohort, and the primary controls
must be *other patients with an indeterminate nodule*, never healthy
volunteers.

### The prevalence arithmetic, stated once

NPV = spec·(1−prev) / (spec·(1−prev) + (1−sens)·prev)
PPV = sens·prev / (sens·prev + (1−spec)·(1−prev))

At the LR-3 prevalence of 24.1% (the one published LR-3 observation
cohort):

| operating point | NPV | PPV |
|---|---|---|
| sens 0.90, spec 0.75 | 0.959 | 0.53 |
| sens 0.90, spec 0.95 | 0.9677 | 0.8509 |
| sens 0.9231, spec 0.9512 (the PSMA PET/MRI LR-3 result) | 0.9743 | 0.8571 |

**The project's success criteria as written — sensitivity ≥90%,
specificity ≥75%, NPV ≥97.5% — cannot all hold at 24% prevalence.** At
24.1% prevalence and 90% sensitivity, NPV ≥97.5% would require a
specificity of **1.24**, which is impossible; the achievable NPV at
spec 0.95 is 0.9677. Reaching NPV 0.975 at that prevalence requires
**sensitivity ≥92.3% at specificity 95%**, or **≥93.9% at specificity
75%**. At 20% prevalence the requirement relaxes to specificity ≥97.5%
at 90% sensitivity. See §4, decision D1.

*Arithmetic check.* The formula reproduces the one published operating
point that carries both a sensitivity, a specificity and a prevalence:
the CLiMB trial's PPV of 12.6% at 47.8% sensitivity, 87.6% specificity
and 3.6% prevalence gives 0.127.

---

## 2. The competitor matrix

### 2.1 Blood-based HCC tests (the screening question)

| test / programme | analyte | cohort | headline result | note |
|---|---|---|---|---|
| **HelioLiver** (Helio Genomics) — ENCORE, *Hepatol Commun* 2022 | cfDNA methylation + protein markers + clinical variables | 247 subjects, 122 HCC / **125 chronic liver disease** | AUROC **0.944**; sens 85% all-stage, **76% early**; spec 91% | vs AFP 0.851 (sens 62%), GALAD 0.899 (sens 75%) |
| **HelioLiver Dx** — CLiMB, *J Hepatol* 2026 | same panel | 1,268 evaluable, 42 US sites, **46 HCC (3.6%)**, 46% ≤2 cm | sens **47.8%** all / **28.6%** ≤2 cm; spec 87.6%; **PPV 12.6%** | ultrasound sens 28.3% / **0%** ≤2 cm, spec 93.9%, PPV 15.3% |
| **Oncoguard Liver** (Exact Sciences) | methylated DNA + protein | lab validation; ALTUS prospective trial NCT05064553, n=2,990, 76 sites | sens **88%** overall, **82% early-stage**; spec **87%** | ALTUS primary endpoint: early-stage sens non-inferior to ultrasound within 5%; spec >82% |
| **HepaAiQ** (Singlera) | 20 DMRs, qMSP | training 293 HCC (224 BCLC 0/A) + 266 controls (CHB, cirrhosis, **benign liver lesions**, healthy); validation n=523 | training: sens 86.0%, spec 92.1%, **AUC 0.944**; validation **AUC 0.940**, sens 84.4% (205 HCC) | already uses **benign liver lesion** controls |
| **GALAD** (Roche) | sex, age, AFP, AFP-L3, DCP | — | AUROC **0.899** (ENCORE comparison) | sens 75% overall / 65% early |
| **AFP ≥20 ng/mL** | protein | — | AUROC **0.851** (ENCORE) | sens 62% overall / 57% early |
| **DELFI** (Freenome/Roche) | cfDNA fragmentomics | 232 plasma (literature) | ≈**0.94** HCC vs healthy | tumour-naive, single-timepoint |
| **PanSeer** (Singlera) | multi-cancer methylation | 123,115 enrolled (literature) | multi-cancer early detection | not liver-nodule triage |
| **epiLiver** (Epitherapeutics) | methylation + AFP | multicentre | published 2023 | not LR-3 triage |

### 2.2 The imaging/radiomics competitors for the *actual* beachhead task

| approach | cohort | result | note |
|---|---|---|---|
| **LI-RADS** itself (meta-analysis, *Cureus* 2023) | pooled | pooled sens **0.80**, spec **0.89**; v2018 sens 0.83 | this is the incumbent the blood test must beat |
| **[⁶⁸Ga]Ga-PSMA-11 PET/MRI** (*J Nucl Med* 2026) | 19 cirrhosis patients, **54 LR-3 observations**, 13 HCC (**24.1%**) | sens **92%** (12/13), spec **95%** (39/41), **PPV 86%, NPV 97%** | the published benchmark **for the exact task**; beats MRI alone (McNemar p<0.001) |
| **CEUS LI-RADS LR-3/LR-4** | 167 HCC patients | LR-3/LR-4 HCC has no better survival than LR-5 | argues LR-3/LR-4 HCC are not indolent |
| **Gd-EOB-DTPA MRI** indeterminate <20 mm | multiple cohorts | long-term outcome cohorts exist | the current standard for re-imaging |
| **Radiomics for HCC** | systematic review (*Aliment Pharmacol Ther* 2021) | reviewed | no validated LR-3 blood competitor found |

### 2.3 The gap this beachhead occupies

**No blood-based test was found that triages LI-RADS LR-3 indeterminate
liver nodules.** The competitors fall into two disjoint groups:

1. **Blood-based HCC detection** (HelioLiver, Oncoguard, HepaAiQ,
   DELFI, PanSeer) — all answer "does this at-risk person have HCC?",
   in a population where HCC is rare, with single-timepoint sampling.
   None reports LI-RADS category, nodule size, or a longitudinal
   trajectory.
2. **LR-3 characterisation** (LI-RADS, PSMA PET/MRI, CEUS, radiomics) —
   all answer "is this nodule malignant?" at a *single* timepoint, and
   all are imaging-based.

The overlap — a **longitudinal blood-based** triage of an
**already-imaged** indeterminate nodule — is empty. That is the
differentiation, and it is a gap in the *design* of existing tests rather
than a performance gap.

---

## 3. What the competitor evidence implies for DeepCatch's design

1. **The controls must be nodule-bearing, not healthy.** HepaAiQ already
   uses benign liver lesions among its controls and reports **spec 92.1%**
   against that harder control set, versus 87% for Oncoguard Liver
   against a surveillance control set. A DeepCatch number quoted against
   healthy controls would be weaker than HepaAiQ's on a harder task and
   would not be comparable to the PSMA PET/MRI LR-3 benchmark (which is
   nodule-vs-nodule by construction).
2. **Specificity cannot be the framing.** At 24% prevalence, spec 75%
   gives PPV 0.53. The honest primary metric is **decision-curve net
   benefit** against the three-way decision (immediate workup / 3-month
   repeat / 6-month surveillance), with sensitivity at a fixed NPV, not
   AUC and not PPV at a fixed threshold. This is also the only framing
   in which the project's ≥30% reduction in unnecessary short-interval
   MRI/biopsy is measurable.
3. **The bar to beat on the task itself is the imaging incumbent**, not
   the blood-test incumbents: sens 92% / spec 95% / PPV 86% / NPV 97%
   for PSMA PET/MRI on 54 LR-3 observations — and PSMA PET/MRI is
   expensive and radioactive, which is the entire economic opening for a
   blood test.
4. **Single-timepoint is not enough.** Every competitor in §2.1 is
   single-timepoint. A longitudinal delta is the axis on which DeepCatch
   could plausibly differ — but it requires serial draws *in a liver
   cohort with nodule-bearing controls at a 6–12 week interval*, and
   that is exactly what the repository does not have. Serial draws do
   exist in three places (15 LUAD patients / 59 samples with day
   suffixes from −38 to +328 days, whose day anchor is undocumented; a
   head-and-neck immunotherapy cohort of 68 patients / 184 samples over
   3 visits at a 1-week interval; one colorectal patient with 3 draws),
   so the *method* can be prototyped on real data — but none of it is
   liver, none is at the right interval, and none has the required
   controls. See `docs/beachhead/DATA_AVAILABILITY_AUDIT.md`.
5. **The sobering number.** CLiMB — a real prospective trial of a
   marketed test in 1,268 cirrhotic patients — found sens 47.8% and
   **PPV 12.6%**. Any DeepCatch target should be read against that, not
   against the 0.921 in-silico spike-in number the repository currently
   quotes for its own panel detector.

---

## 4. Decisions this matrix forces

**D1 — Rewrite the success criteria so they are jointly satisfiable.**
The criteria "sens ≥90%, spec ≥75%, NPV ≥97.5%" cannot all hold at
24% LR-3 prevalence: at 90% sensitivity, NPV ≥97.5% would need a
specificity of 1.24. Three coherent alternatives:
  - (a) **Prevalence-anchored**: state the target at a *named* prevalence
    (the protocol's own expected LR-3 HCC rate) and state NPV at that
    prevalence. Recommended — it is the only version that cannot be
    made true by choosing a favourable cohort. At 24% prevalence the
    binding constraint becomes sensitivity (≥92.3% at spec 95%), not
    specificity.
  - (b) **Triage-anchored**: primary endpoint is decision-curve net
    benefit vs LI-RADS+AFP, with a non-inferiority bound on missed HCC
    and the ≥30% workup-reduction as the co-primary. This is the only
    framing in which "reduce unnecessary MRI/biopsy" is well defined,
    because a false positive that shortens a surveillance interval is not
    the same harm as a false positive in a screening test.
  - (c) **Drop the spec floor** to a minimum (e.g. ≥70%) and make NPV
    the binding criterion. This is the cheapest change but it makes the
    test unusable as a rule-out at 24% prevalence (NPV 0.96).

**D2 — Name the primary-control definition before writing the
protocol.** The protocol must specify: nodule-bearing, non-HCC, matched
on cirrhosis aetiology and on LR-3 vs LR-4, with a stated definition
of "HCC within 12 months" (histopathology or the imaging standard used
in the PSMA study: histopathology *or* follow-up MRI within 12 months).

**D3 — Decide whether the first protocol is retrospective on public
data, or prospective.** The audit (`docs/beachhead/DATA_AVAILABILITY_AUDIT.md`)
found **zero** LI-RADS categories, AFP values, GALAD inputs, nodule
sizes, Child-Pugh scores and 12-month outcome labels anywhere in the
repository, and no public dataset named in the repo's own access
templates supplies them. Benign-liver-nodule controls do not exist in
the repo or in the public caches it holds. A retrospective protocol on
*existing* data therefore cannot answer the beachhead question, and the
honest first deliverable is a **two-tier** one: a retrospective tier
that quantifies the healthy-control bias using the 103 hepatitis-B and
cirrhosis plasma samples FinaleDB publication 6 already carries (public,
S3-verified, and the fetch path and label map already exist), plus a
prospective tier that is the only thing that can answer the question.

**D4 — Benchmark the imaging incumbent, not the blood-test incumbents.**
The comparator in the SAP should be LI-RADS (+AFP/GALAD) on the same
patients, with the PSMA PET/MRI LR-3 result (sens 92% / spec 95% / PPV
86% / NPV 97% at 24% prevalence) as the external reference point.

---

## 5. Sources

| claim | source |
|---|---|
| HelioLiver ENCORE, n=247, AUROC 0.944, sens 85/76, spec 91 | Lin N et al., *Hepatol Commun* 2022;6(7):1753. doi:10.1002/hep4.1918 (PMC9234637) |
| HelioLiver Dx CLiMB, n=1,268, 46 HCC, sens 47.8/28.6, spec 87.6, PPV 12.6; ultrasound 28.3/0, spec 93.9 | Taggart DJ et al., *J Hepatol* 2026. doi:10.1016/j.jhep.2026.04.012 |
| CLiMB enrolment 1,556 across 42 US sites; 9% surveillance adherence | *GI and Hepatology News*, June 2026 |
| Oncoguard Liver 88% overall / 82% early / 87% spec; ALTUS n=2,990, 76 sites | oncoguardliver.com clinical-performance; Chalasani NP et al., *Clin Gastroenterol Hepatol* 2022;20:173-182.e7; NCT05064553 |
| HepaAiQ training 293 HCC + 266 controls (incl. benign liver lesions), sens 86.0 / spec 92.1 / AUC 0.944; validation n=523, AUC 0.940, sens 84.4 | Guo DZ et al., *Clin Transl Med* 2024; singlera.com.cn |
| GALAD AUROC 0.899, AFP AUROC 0.851 | ENCORE comparison arms |
| LI-RADS pooled sens 0.80 / spec 0.89; v2018 sens 0.83 | Arian A et al., *Cureus* 2023;15(3):e36082 |
| PSMA PET/MRI in LR-3: 54 observations, 13 HCC (24.1%), sens 92%, spec 95%, PPV 86%, NPV 97% | Catalano O et al., *J Nucl Med* 2026;67(4):521-527. doi:10.2967/jnumed.125.271228 |
| LR-3 management context; ILNs in 25–30% of surveillance patients; LR-3/LR-4 HCC no better survival than LR-5 | *Clin Gastroenterol Hepatol* review PMC10653571; *Cancers* 2022, 14(21):4060 |
| DELFI HCC ≈0.94 on 232 plasma (literature, as cited in this repository's own manuscript) | Cristiano S et al., *Nature* 2019 |
| PanSeer 123,115 enrolled | Liu MC et al., *Lancet Oncol* 2023;24:733-43 |
