# Sponsor DeepCatch

> **Independent, reproducible, open-source cancer detection.** Built in Hong Kong. No paywall. No lock-in.

If DeepCatch helps your research or pipeline, please consider sponsoring its continued development.

**Everything in this project is MIT-licensed and free to use, including the
API.** Sponsorship does not buy a licence, a key, or access to anything
that is not already in the public repository.

## Why sponsor

DeepCatch is a solo project. Every line of code, every validation, every
published result is built on my own time without institutional support.
Sponsorship funds:

- **Compute** for the cross-study validation on real FinaleDB WGS plasma
  (627 samples), and for the cohort scoring that comes with it
- **Data licensing** where public access isn't enough
- **Time** to respond to issues, review PRs, and keep every committed
  number reproducible from a clean checkout

100% of sponsor funds go to keeping DeepCatch open, reproducible, and at
the state of the art.

## Tiers

All tiers are recurring monthly. Cancel anytime. GitHub takes 0% for
maintainers; only Stripe processing (~2.9% + 30¢) is deducted.

### 🟢 Open Backer — **$5 / month**

A recurring thank-you. Your name listed in [`SPONSORS.md`](SPONSORS.md#current-backers)
and in the monthly sponsor-update email.

Best for: students, indie researchers, people who find the project useful
but don't need anything hands-on.

### 🔵 Pro Sponsor — **$49 / month**

- **Priority issue response** (target: within a week — not a guaranteed
  service level, because this is one person)
- **Direct line** for questions about the analysis, the protocol, or the
  statistics
- **Early access** to the work in progress, and to the write-ups before
  they are posted
- **A research sync call** (30 min) every couple of months

Best for: researchers running their own cohorts and wanting to talk
through the protocol, and biotech teams prototyping a cfDNA assay.

### 🟣 Lab Sponsor — **$499 / month**

Everything in Pro, plus:

- **Quarterly research sync call** (45 min)
- **Help with the parts that need a wet lab**: cohort intake design,
  specimen handling, and the clinical layer's ingestion contract
  (`docs/beachhead/COHORT_INTAKE_CHECKLIST.md`) — the analysis side is
  built; the specimens and the outcomes are not, and that is what a
  sponsor's institution can supply
- **Priority on the federated evaluation runs** your institution's
  cohort needs

Best for: biotech labs, contract research orgs, and clinical groups who
can contribute specimens and outcomes.

**Activation:** Email `deepcatch+sponsors@rollroyces.dev` after
subscribing.

## What you get (every tier)

- **Monthly sponsor-update email** — what shipped, what's validated,
  what's next. Written for humans, not marketing.
- **Direct line** to the maintainer for questions, bug reports, or design
  feedback
- Your name on this page if you opt in

## What you DON'T get

- **No private features.** Everything in DeepCatch is open-source.
- **No proprietary data access.** The datasets used are all public
  (TCGA GDC, FinaleDB, GEO).
- **No API keys, no rate limits, no tiers of access.** The API in this
  repository is research-use-only, has no authentication and no quota,
  and no commercial service is being sold. It reports its own limitations
  in every response. The tier machinery exists as a module
  (`api/billing.py`, with its own tests), but it is **not wired into the
  served API** — the running service is open and unthrottled, by design.
- **No model checkpoints.** The repository ships **no trained model** —
  there is no checkpoint to hand over, and there is no inference service
  behind one. (The billing module's Lab tier mentions checkpoint
  access; that capability does not exist.)
- **No "guaranteed outcomes" or accuracy claims.** Every result in the
  repo is a 5-seed mean ± std with a bootstrap CI, and every number
  says whether it was measured, simulated, or hypothesised. Sponsors get
  the same honest numbers everyone else does.

## Current backers

<!--SPONSORS-LIST-START-->
_No backers yet — be the first._ 🟢
<!--SPONSORS-LIST-END-->

This list is auto-generated monthly from GitHub Sponsors data. It updates
on the 1st of each month.

## Refund policy

If you sponsor and decide DeepCatch isn't useful, email me within 30 days
for a full refund. No questions, no friction.

## Contact

- **Issues / questions:** https://github.com/rollroyces/deepcatch/issues
- **Email:** `deepcatch+sponsors@rollroyces.dev`

---

## Why I built this

I'm an independent researcher in Hong Kong. I don't have a lab of my own
or a clinical cohort of my own, and DeepCatch runs entirely on open data.
I built it because the problem is important and the open data is good
enough.

The tradeoff: I can publish on arXiv (with ORCID + "Independent
Researcher" affiliation -- arXiv's registration takes "Independent" for an
unaffiliated author), I can build on GitHub, I can use only public
datasets. bioRxiv is the journal-server route, and it wants an
institutional affiliation, so the preprint goes to arXiv first. I can't
access paywalled supplements, run wet-lab validations, or hire postdocs.

Sponsorship closes that gap. It buys time and compute, not infrastructure
I don't have.

If you're a researcher, lab, or just someone who thinks this work
matters — thank you.

— Royce (rollroyces)
