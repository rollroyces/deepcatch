# The PLOS-variant abstract (candidate)

> **This is a candidate, not the manuscript's abstract.** It is a strict
> compression of `paper/METHODS_PAPER.md`'s abstract to fit PLOS
> Computational Biology's cap — "The Abstract should be succinct; it must not
> exceed 300 words" (https://journals.plos.org/ploscompbiol/s/submission-guidelines,
> checked 2026-11-26). It adds **no claim** the manuscript's abstract does not
> already make, and drops no number it quotes; the check in
> `scripts/count_manuscript_abstract.py` holds it to both.
>
> The manuscript's own abstract measures **494 words**, so it is **194 over**
> the cap. This candidate measures **291 words**, which is 9 under it
> (`python3 scripts/count_manuscript_abstract.py` measures both). Which
> words to cut is the author's — this is one answer, prepared so the
> decision is a review rather than a drafting job.
>
> **Not applied.** The manuscript still carries the 494-word abstract; this
> file is what the PLOS-variant work would use.

## Abstract

**Background.** Cell-free DNA (cfDNA) fragmentomics — the joint analysis of fragment length, end-motif, copy-number and coverage profiles in plasma sequencing — is a promising substrate for non-invasive multi-cancer detection. Published methods report compelling discrimination on proprietary cohorts; independent replication on open data is scarce.

**Methods.** DeepCatch turns public cfDNA resources (FinaleDB, TCGA/GDC, FLARE) into reproducible fragmentomics experiments: a six-modality feature schema (5-channel DELFI, 4-mer end motifs, fragment size, coverage/CNV, serology, tissue-of-origin), a multi-modal fusion encoder, tumor-informed panel detection, and a validation protocol on 5-seed × 5-fold GroupKFold with shuffled-label and true-confound controls. MIT-licensed, it ships with 1161 regression tests and exposes every artifact.

**Results.** On the paired 20-patient TCGA-LUAD synthetic-plasma cohort at 0.1% ctDNA, the foundation encoder reaches AUC ≈ 0.56 (n=20 seeds, per-patient GroupKFold) — below the sklearn LR baseline (0.90) on those channels, as expected on this design. On the cross-study FinaleDB publications 6 + 8 (n=627), a 5-channel DELFI LR with per-study z-score harmonization reaches pooled OOF AUC 0.9770 ± 0.0013 on the per-sample-normalised coverage channel (the default since 2026-12-15; the GC-corrected variant reads 0.9684 ± 0.0027), sens@95/98/99% = 0.912/0.851/0.785; per-cancer OvR (5 seeds) spans OV 0.993 to HCC_J 0.724. A true-confound control (cancer = 100% Jiang, healthy = 100% Cristiano) collapses to AUC 0.496 with harmonization against 0.999 without: the pooled figure is a cancer signal, not a study batch. Three honest nulls are documented; every number above is reproduced bit-for-bit by the committed code.

**Conclusions.** DeepCatch is not a clinical assay but a reproducible fragmentomics engineering substrate: swap in a new cohort, modality or fusion head and get honest numbers in hours. It is most useful for negative results — telling investigators which architectural ideas do not help on open data before they spend plasma budget.

---

## What was dropped, and what was kept

**Kept, because they are the paper's claims and its honesty about them:**

- the synthetic-plasma encoder's AUC (≈ 0.56) *and* the fact that it is below
  the LR baseline (0.90) — the number a reviewer would otherwise find first;
- the pooled cross-study AUC with the GC-corrected variant beside it (0.9770 ±
  0.0013 default, 0.9684 ± 0.0027 variant);
- the three sensitivity operating points (0.912 / 0.851 / 0.785);
- the per-cancer spread, in one clause (OV 0.993 to HCC_J 0.724);
- the true-confound control (0.496 with harmonization against 0.999 without) —
  the sentence that says the pooled figure is a cancer signal and not a study
  batch;
- the three documented nulls, and the bit-for-bit reproducibility claim.

**Dropped, as detail the body carries:**

- the background's list of the three published methods (DELFI, Galleri,
  FinaleMe) and the reason each is proprietary — the body names all three;
- the feature schema's six slots' *names* beyond the first two — the body has
  Table 1;
- the pre-training and fusion internals (masked-modality self-supervised
  pre-training, cross-attention fusion);
- the per-cancer standard deviations (the body has them per row);
- the pointer to `docs/HARMONIZATION.md §3` for the coverage-channel default
  and the transfer argument for the per-sample-normalised channel — the body
  keeps both;
- the seeded-PCA test name (`test/test_benchmark_reproducibility.py`) — the
  body names it.

**One thing this candidate does not do, and it is the author's call:** the
manuscript's abstract carries **no external-validation number**. The paper's
§3.2.2 does — the held-out transfer (0.9444 on one never-trained
publication, 0.708 on a second, 0.7385 pooled) — and the JOSS paper's summary
leads with it. A PLOS abstract that omits the paper's strongest, most
reviewer-facing result is a separate question from the 300-word cap, and
adding it would change what the abstract claims, not just how long it is.
