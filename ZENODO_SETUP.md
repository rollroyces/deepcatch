# Zenodo DOI Setup

Zenodo gives every GitHub release a permanent DOI for citation. This
file explains the setup so a reviewer (or future me) can finish it.

**Current release: `v2.6.0` -- tagged and released on 2026-12-03.**
Zenodo archives every release automatically, so this one's DOI is
minted from the release itself; the previous release, `v2.5.0`, is
archived as **10.5281/zenodo.24703803**
(<https://zenodo.org/records/24703803>).
The commands in section 2 below are the recipe that produced it; for
the *next* release, bump the version in them rather than re-running
them as they stand, because `v2.5.0` is taken and `git tag -a v2.5.0`
on it fails. Section 1 also carries the one case that needs doing by
hand: a release published while the integration was off.

## What's already in place

- **`CITATION.cff`** at repo root (citation metadata in CFF format,
  which GitHub natively understands for the "Cite this repository"
  button). Both `deepcatch` and `cfdna-fragmentomics-pipeline` have one.
- **README** has citation blocks.
- **MODEL.md** has a `@software` BibTeX entry ready for the DOI.
- **paper.md** and `paper/PAPER.md` have `@misc` BibTeX entries.
- The release artefact is `paper/biorxiv_submission_v2.6.0.pdf`
  (compiled from the current `paper/paper.tex`).

## The steps, and which of them are done

Step 1 was a one-time setup and **is done** (verified 2026-11-23). Steps
2 to 5 are **per release**: they are repeated, with the version bumped,
each time a release is published.

### 1. Link your GitHub account to Zenodo

- Go to https://zenodo.org/account/settings/github/
- Find `rollroyces` in the list (under "GitHub repositories")
- For each repo (DeepCatch, cfdna-fragmentomics-pipeline), toggle it ON
- Zenodo will automatically archive future releases

**Verified 2026-11-17: the integration is currently OFF, so step 1 has
never been done.** The Zenodo API returns **zero** records for this
repository:

```bash
curl -s "https://zenodo.org/api/records?q=metadata.title:%22DeepCatch%22" \
  | python3 -c "import json,sys; print(json.load(sys.stdin)['hits']['total'])"
# -> 0
```

That covers the whole history, not just the upcoming release: the
**v2.2.0** GitHub release (published 2026-08-11) was never archived
either and therefore carries no Zenodo DOI. `CITATION.cff` had a
placeholder string under `doi:` for exactly that reason, and it has
been removed (a `doi:` key that resolves to nothing renders in
GitHub's "Cite this repository" box as a broken link).

**Updated 2026-11-23:** the integration is enabled and the check above
now returns `1`. The v2.3.0 release is archived and published as
**10.5281/zenodo.24453044** (v2.3.0, MIT;
<https://zenodo.org/records/24453044>), and that DOI was wired into
`CITATION.cff`, `MODEL.md`, the methods paper's availability section and
the preprint's data-availability section — since superseded by the
v2.5.0 DOI in the header above, which is the one those surfaces carry
now. v2.2.0 still carries no DOI — it predates the integration, and
Zenodo did not archive it retroactively. It can still be pointed at that
release by hand from the same settings page, which would give v2.2.0 a
DOI of its own.

Check the toggle **before** tagging, not after. A release published
while the integration is off gets a GitHub release and **no DOI**, and
Zenodo has to be pointed at that release separately afterwards — so the
order is: enable the toggle, confirm `rollroyces` appears in the list
with both repositories switched on, publish the release, then run the
query above again and expect `1`.

### 2. Make a release tag

**`v2.5.0` is already tagged and released** (2026-12-01) and `v2.6.0`
is tagged with it, so the commands
below are the recipe for the *next* release: change the version, and
change it in every place it appears. Tag the tip of `main`, not an older
commit.

```bash
# From the local repo (the checkout's own path, not a placeholder)
cd deepcatch
git checkout main && git pull
git tag -a v2.6.0 -m "DeepCatch v2.6.0: <what changed in this release>"
git push origin v2.6.0
```

The tag message carries the release's headline numbers, so it is the
number the release is described by. The v2.3.0 tag says:

```bash
git tag -a v2.3.0 -m "DeepCatch v2.3.0: held-out external validation (0.9444), leave-one-study-out transfer, regularized late fusion (0.9825), methylation channel measured as a null, reproducible benchmark"
```

Then publish the GitHub release from that tag with the artefact
`paper/biorxiv_submission_v2.6.0.pdf` attached, and confirm the DOI
appeared by re-running the query in section 1.

For `rollroyces/cfdna-fragmentomics-pipeline` (check the tip before
tagging — that repository has its own release history):

```bash
cd /path/to/cfdna-fragmentomics-pipeline
git tag -a v0.2.0 -m "v0.2.0: cross-study AUC 0.9770, AUC gate, HEAD-size guard, 126 unit tests"
git push origin v0.2.0
```

> **Seed that repository's PCA before you tag it.** Its
> `scripts/honest_benchmark.py` fits `PCA(...)` without `random_state`,
> so its headline moves on every run: two runs of the same command on the
> same data gave **0.975618** and **0.973906**, with a reported ±std that
> also changed (0.000923 vs 0.002371). The fix is one line — give the PCA
> the CV seed that is already in scope:
>
> ```python
> pca = PCA(n_components=min(pca_n, max_pca),
>           random_state=sd).fit(Xtr)
> ```
>
> **Measured 2026-11-17, on an isolated worktree at the sibling's HEAD
> (`eb1529e`), so its uncommitted work was never touched:**
>
> | Run | Cross-study headline | Sens@95% | lbfgs warning |
> |---|---|---|---|
> | unseeded (today) | 0.9744 ± 0.0032 | 0.880 | "failed to converge after 2000 iterations" |
> | **seeded (today)** | **0.9770 ± 0.0013** | **0.900** | none |
> | DeepCatch's own legacy pooled number | 0.977018 ± 0.001316 | — | — |
>
> The seeded number is identical to DeepCatch's own legacy pooled number,
> which is the check that the two repositories run the same computation
> once both are seeded. The drift has a mechanism: scikit-learn's PCA
> picks the *randomised* SVD when `n_components < 0.8 *
> min(n_samples, n_features)`, and with PCA(200) on the 627-sample cohort
> that is 200 < 400 — so the subspace was random. The single-study
> sections do not move (their PCA fits the full SVD).
>
> **The change is prepared, not published.** In the sibling repository it
> sits on the local branch `fix/seed-pca` (commits `545073d` and
> `f9b97df`), which also updates the sibling's documents to the measured
> figures (the cross-study headline and its Sens@95%, the single-study
> figure, and the README note that a re-run varies by ±0.001 AUC). It is
> not pushed, and the sibling has uncommitted work in three scripts, so
> applying it is a decision for its author:
>
> ```bash
> # in cfdna-fragmentomics-pipeline, after dealing with the working tree
> git cherry-pick 545073d f9b97df   # or apply the exported .patch
> ```
>
> A DOI minted on a tag whose headline number is known to drift is exactly
> the failure this file warns about.
>
> **The other unseeded PCA calls in that repository were seeded too.**
> Seven call sites in two scripts — `scripts/sens_calibration_sweep.py`
> (six) and `scripts/sens_at_specificity.py` (one) — fitted a random
> subspace, so the sens@spec and calibration figures drifted as well.
> Seeded, the pooled OOF AUC is **0.977018 ± 0.0013** — bit-identical to
> the cross-study headline above and to DeepCatch's own legacy number —
> and the control that fits no PCA (`baseline_no_pca_C1000`) does not
> move at all, which is what a fixed subspace should look like. Two
> findings came out of it: channel reweighting is now *exactly* the
> baseline (Δ +0.0000), so the "-0.0331" the report used to print was
> unseeded noise; and the report script had been carrying hardcoded
> numbers that had already drifted out of step with the table printed
> above them, so it now reads them from the artifact it reports on.
> (`scripts/_speed.py` has one more unseeded call, but it is a timing
> script and publishes no figure.)

### 3. Create the GitHub Release

- Go to https://github.com/rollroyces/deepcatch/releases/new
- Choose the tag you just pushed (`v2.6.0` for the current release, or
  the bumped version for the next one), title it `DeepCatch <version>`,
  description with the headline numbers (paste from MODEL.md), attach
  `paper/biorxiv_submission_<version>.pdf` as the release artifact
- Click "Publish release"

Repeat for the pipeline repo.

### 4. Zenodo archives the release

- Within ~5 minutes of publishing, Zenodo will create a DOI for the
  release. It will appear at:
  https://zenodo.org/record/<id>
- Zenodo will also POST a comment on the GitHub release with the DOI.

### 5. Wire the DOI into the repo

Add the minted DOI to `CITATION.cff` as a `doi:` key, and replace any
other placeholder DOIs with the real ones Zenodo assigned.

`CITATION.cff` carried **no** `doi:` key for as long as no DOI
existed. It used to hold the placeholder string
`10.5281/zenodo.to-be-assigned-on-first-release`, which had two
problems: it was a DOI that resolved to nothing (a broken link in
GitHub's "Cite this repository" box), and "on-first-release" was no
longer true — v2.2.0 was a release and got no DOI. So the key is
*added* with the minted value, not substituted in place. Commit. Done.

**Done 2026-11-23** for v2.3.0: `CITATION.cff` now carries
`doi: "10.5281/zenodo.24453044"`, and the same DOI appears in
`MODEL.md`'s BibTeX entry, in the methods paper's availability section
and in the preprint's data-availability section.
`test/test_release_doi_is_consistent.py` checks that all four agree,
that none of them carries a placeholder, and that no DOI appears in an
availability statement without being declared.

The same rule applies to the preprint's identifier. `CITATION.cff` used
to carry an `identifiers:` entry of `type: doi` whose value was the
string "to be assigned (preprint)" — not a DOI, but in a field that
says `type: doi`, so a citation tool would record it as one. When the
preprint is posted and has its DOI, add it as an `identifiers:` entry
with the real value; until then the file declares no identifier at all.
A test enforces this: a `doi:` key, or an `identifiers:` entry of type
`doi`, must carry a DOI that looks like one.

## What the DOI gives you

- **Permanence**: Zenodo DOIs don't break if GitHub does.
- **Citation tracking**: Zenodo tracks how many times the DOI is
  resolved.
- **Versioning**: each GitHub release tag gets its own DOI, so
  reviewers can cite the exact version they tested.

## What the DOI does NOT give you

- **Peer review.** A Zenodo DOI is not the same as a journal
  acceptance. For peer review, follow up with a journal submission —
  JOSS or PLOS Computational Biology (see `docs/JOURNAL_SUBMISSION.md`).
- **Indexing in PubMed.** Zenodo DOIs are not PubMed-indexed, and
  neither are arXiv's (a DataCite DOI). Only a journal's own DOI ends
  up in PubMed.

## The preprint server's own DOI

arXiv assigns a DOI automatically when the preprint is posted — a
**DataCite** DOI (`10.48550/arXiv.NNNNNN`) — and that is the *paper's*
identifier, not the software's. Both are needed: the Zenodo DOI is what
a reviewer cites for the **code**, the arXiv DOI is what they cite for
the **paper**. They are different objects with different registries
(Crossref for Zenodo, DataCite for arXiv), so the ORCID record wants
both.

## Honest recommendation

- **Submit to arXiv first** — the source bundle is built and verified by
  `python3 scripts/make_arxiv_bundle.py --verify`, and every field of
  the submission form is written down in `paper/BIORXIV_SUBMISSION.md`
  §3a (see also `docs/JOURNAL_SUBMISSION.md` for the venue map).
- **Cite the software by its Zenodo DOI and the paper by its arXiv
  DOI.** arXiv is the only route left open: bioRxiv rejected the
  manuscript on 2026-11-25 under its affiliation rule, so there is no
  bioRxiv DOI to wait for.
- **The Zenodo archive already exists** — the current release, `v2.5.0`, is
  published as **10.5281/zenodo.24703803**, and every version of the
  concept record carries the same creator affiliation. The one stale
  detail the `v2.3.0` record used to carry — the creator affiliation,
  which still read as it stood at that tag — was **corrected in place on
  2026-12-01**:

  ```
  Independent Researcher (no institutional affiliation; verified email domain umich.edu)
  ```

  The parenthetical was the stale part, and it was wrong twice over. It
  named an institutional email domain in a record whose affiliation is
  "Independent", and it called that domain *verified* — the author has
  since graduated, so the domain is no longer evidence of anything
  current. Every other surface said "Independent Researcher" and
  nothing more, so the replacement was:

  ```
  Independent Researcher
  ```

  Editing the record did not change its DOI and did not create a
  version: 10.5281/zenodo.24453044 still resolves to the v2.3.0
  record, the concept still has three versions (v2.3.0, v2.4.0,
  v2.5.0), and all three now read "Independent Researcher". The next
  release's record carries the same string, so the two cannot drift
  apart.
