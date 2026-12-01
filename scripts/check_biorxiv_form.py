#!/usr/bin/env python3
"""Check that the submission form still matches the manuscript.

`paper/BIORXIV_SUBMISSION.md` is the field-by-field form Royce fills in on
the preprint server. It states the abstract's character count and repeats
the headline numbers, so it can go stale the moment `paper/paper.tex`
changes. This script compares the two and reports any drift.

Two kinds of drift are checked:

* the NUMBERS the form quotes, each resolved against the artifact it
  claims to come from, and
* the FIELD VALUES of the arXiv sheet -- the title, the byline, the
  affiliation, the ORCID, the categories, the DOI in the Comments field,
  the licence and the archive's name -- each read out of the repository
  and compared. The second kind is the one that puts a different paper on
  the arXiv page than the PDF carries: the numbers can all be right while
  the title is the one bioRxiv rejected on 2026-11-25.

The character count uses exactly the method the regression test
(`test/test_paper_numbers_match_artifacts.py::
test_abstract_fits_the_biorxiv_character_limit`) uses, so the form and the
test can never disagree about how long the abstract is.

It is a development helper, not part of the published package.
"""
from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.join(ROOT, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
import benchmark_numbers as _numbers  # noqa: E402
import generate_preprint_abstract as _abstract  # noqa: E402
import make_arxiv_bundle as _bundle  # noqa: E402

TEX = os.path.join(ROOT, "paper", "paper.tex")
FORM = os.path.join(ROOT, "paper", "BIORXIV_SUBMISSION.md")
CITATION = os.path.join(ROOT, "CITATION.cff")

LIMIT = 3000
MARGIN = 2950

# The licence options arXiv's form offers. The sheet has to name one of
# them, because the dropdown and the sheet are two places the same choice
# is written down.
ARXIV_LICENCES = (
    "CC BY 4.0",
    "CC BY-SA 4.0",
    "CC BY-NC-SA 4.0",
    "CC BY-NC-ND 4.0",
    "CC0",
)


def artifact_value(artifact: str, path) -> float | None:
    """The value an artifact holds at ``path`` (None if it does not)."""
    full = os.path.join(ROOT, "results", artifact)
    if not os.path.isfile(full):
        return None
    with open(full, encoding="utf-8") as fh:
        node = json.load(fh)
    for key in path:
        if isinstance(node, list):
            node = node[int(key)]
        elif isinstance(node, dict):
            node = node.get(key)
        else:
            return None
        if node is None:
            return None
    try:
        return float(node)
    except (TypeError, ValueError):
        return None


_METRIC_KEY = re.compile(
    r"auc|sens|spec|acc|rho|corr|fpr|tpr|precision|recall|ppv|npv|delta|"
    r"difference|_mean|_std|_median|\bci|permutation|^mean$|^std$|^median$|"
    r"^value$|^p$|_p$|^p_value$",
    re.I,
)


def _any_value(artifact: str, written: str) -> float | None:
    """The artifact's value for this written figure, if it holds one.

    The figure is looked up by VALUE rather than by path, because a row
    of the claim table names the artifact and the numbers it carries,
    not the path each number sits at. Only the keys that carry a
    measurement count, for the same reason the number guard uses the
    same rule: 545 is the tumour depth of a CADD match, and a check
    that counted every integer in every artifact would accept it.
    """
    full = os.path.join(ROOT, "results", artifact)
    if not os.path.isfile(full):
        return None
    with open(full, encoding="utf-8") as fh:
        node = json.load(fh)
    found: list[float] = []

    def walk(obj, key=None):
        if isinstance(obj, dict):
            for name, value in obj.items():
                walk(value, name)
        elif isinstance(obj, list):
            for value in obj:
                walk(value, key)
        elif key is not None and _METRIC_KEY.search(str(key)):
            try:
                found.append(float(obj))
            except (TypeError, ValueError):
                pass

    walk(node)
    for value in found:
        if matches(written, value):
            return value
    return None


def matches(written: str, value: float) -> bool:
    """Does the written number equal the artifact value at its precision?

    "0.9444" and 0.94444... match; "0.944" matches too, because it is
    the same number written more coarsely -- and a number that is
    genuinely different does not, because the tolerance is half a unit
    at the written precision.

    This is the rule the number guard uses for the documents
    (`scripts/benchmark_numbers.py::quotes`), so the form and the
    guard cannot disagree about what a written figure means. The
    rounding rule this replaces had a fault of its own: Python rounds
    0.6805 down to 0.68, so the form's "0.681" -- which is what every
    document in the repository says, and what the artifact rounds to
    by half-up -- was reported as a mismatch.
    """
    clean = written.replace(",", "")
    if "." not in clean:
        return abs(float(clean) - value) < 0.5
    decimals = len(clean.split(".")[1])
    tolerance = 0.5 * 10 ** -decimals + 1e-9
    return abs(float(clean) - value) <= tolerance


def abstract_text(tex: str) -> str:
    """The abstract as bioRxiv would receive it.

    This is the SAME renderer the paste-ready document
    (`docs/PREPRINT_ABSTRACT.md`, written by
    `scripts/generate_preprint_abstract.py`) and the regression test use,
    so the form, that document and the test cannot disagree about how
    long the abstract is. The previous measure deleted the maths, so it
    counted a string nobody would ever paste.
    """
    return _abstract.latex_abstract(tex)


def arxiv_sheet(form: str) -> dict[str, str]:
    """The arXiv sheet's rows, as field name -> value.

    The sheet holds two tables -- the registration form's fields and the
    submission form's -- and this reads both. The first row of a name
    wins, and the two tables name no field alike: the registration table
    says "Full name" where the submission table says "Authors", so one
    does not overwrite the other.
    """
    start = form.find("## 3a.")
    if start == -1:
        return {}
    end = form.find("\n## ", start + 1)
    section = form[start:end if end != -1 else len(form)]
    rows: dict[str, str] = {}
    for line in section.splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 2 or not cells[0]:
            continue
        if set(cells[0]) <= set("-: "):
            continue
        rows.setdefault(cells[0], cells[1])
    return rows


def manuscript_figures(tex: str) -> int:
    """How many figures the manuscript includes."""
    return len(re.findall(r"\\includegraphics", tex))


def submission_pdf_pages() -> int | None:
    """The committed submission PDF's page count (None without pypdf)."""
    try:
        import pypdf
    except ImportError:
        return None
    path = os.path.join(ROOT, "paper", "biorxiv_submission_v2.5.0.pdf")
    if not os.path.isfile(path):
        return None
    return len(pypdf.PdfReader(path).pages)


def main() -> int:
    if not os.path.isfile(FORM):
        print(f"the submission form is not present at {FORM} "
              f"(it is gitignored: it carries the author's details). "
              f"Nothing to check.")
        return 0
    tex = open(TEX, encoding="utf-8").read()
    form = open(FORM, encoding="utf-8").read()
    flat_form = re.sub(r"\s+", " ", form)

    abstract = abstract_text(tex)
    length = len(abstract)

    print(f"paper.tex abstract: {length} characters (the manuscript's own "
          f"abstract; arXiv does not truncate it)")

    problems = []
    if length > MARGIN:
        problems.append(
            f"the abstract is {length} characters -- over the {MARGIN} the "
            f"regression test insists on, and only {LIMIT - length} of "
            f"margin under bioRxiv's limit")

    # The form states the abstract's length. If it states a different one,
    # the form is stale -- and the author would copy the wrong number.
    stated = re.findall(r"abstract is (\d{3,4})[ ,]", flat_form)
    for value in stated:
        if int(value) != length:
            problems.append(
                f"the submission form says the abstract is {value} "
                f"characters; it is {length}")

    # The arXiv route has its own limit and it applies to the METADATA
    # FIELD, not to the paper: the generated abridged text has to fit in
    # 1,920 characters, and the form quotes that text's length. The two
    # lengths are different numbers about different things, so they are
    # checked separately -- and the form must quote the one the generator
    # produces now, not one it produced when the form was written.
    field_text = _abstract.arxiv_field_text()
    field_length = len(field_text)
    if field_length > _abstract.ARXIV_LIMIT:
        problems.append(
            f"the generated arXiv field text is {field_length} characters, "
            f"over arXiv's {_abstract.ARXIV_LIMIT}")
    for quoted, what in ((field_length, "arXiv metadata field"),
                         (length, "manuscript's own abstract")):
        if (f"{quoted:,} characters" not in flat_form
                and f"{quoted} characters" not in flat_form):
            problems.append(
                f"the form does not state the {what}'s length "
                f"({quoted:,} characters)")
    # Every "N characters" in the form is one of a known set: the two
    # lengths it states, arXiv's limit, bioRxiv's, and the password
    # rule's minimum. A number outside that set is a length nothing has
    # ever checked the form against.
    known = {field_length, length, _abstract.ARXIV_LIMIT, LIMIT, 8}
    for value in re.findall(r"(\d[\d,]*)\s+characters", flat_form):
        if int(value.replace(",", "")) not in known:
            problems.append(
                f"the form quotes a length of {value} characters; the known "
                f"lengths are {field_length} (the arXiv field), {length} "
                f"(the manuscript's own abstract), {_abstract.ARXIV_LIMIT} "
                f"(arXiv's limit), {LIMIT} (bioRxiv's) and 8 (the password "
                "rule's minimum)")
    for value in re.findall(r"arXiv's (\d[\d,]*)-character limit", flat_form):
        if int(value.replace(",", "")) != _abstract.ARXIV_LIMIT:
            problems.append(
                f"the form quotes arXiv's {value}-character limit; the "
                f"generator uses {_abstract.ARXIV_LIMIT}")

    # The form's headline table repeats numbers that live in artifacts.
    # Each one is RESOLVED against the artifact it claims to come from: a
    # form that quotes a number the artifact no longer holds would put a
    # stale figure on the bioRxiv page. The previous version of this
    # script only reported which numbers the form contained, and its
    # pairs still named the superseded external AUCs (0.9915, 0.8819),
    # so a stale form would have passed unnoticed.
    for number, artifact, path in (
        ("0.9444", "external_validation_finaledb.json",
         ("per_publication_auc", "7", "auc")),
        ("0.708", "external_validation_finaledb.json",
         ("per_publication_auc", "1", "auc")),
        ("0.7385", "external_validation_finaledb.json",
         ("pooled_external_auc_matched_publications_only", "auc")),
        ("0.9825", "fusion_regularized_smoke.json",
         ("summary", "regularized_late_fusion", "auc_mean")),
        ("0.9444", "methylation_cohort_channel.json",
         ("beta_summary_auc_loo",)),
        ("103,863", "methylation_channel_diagnosis.json",
         ("matched_locus_hmm_beta", "n_cpgs_tested")),
        # The form states the rest of the headline set too -- the pooled
        # cross-study figure, the two transfer directions, the neural
        # encoder's AUC and the LR baseline the comparison is drawn
        # against. Each is resolved here, so the form cannot quote a
        # figure the artifact has moved away from.
        ("0.9684", "cross_study_finallydb_gc_corrected.json",
         ("pooled", "harmonized", "auc_mean")),
        ("0.0027", "cross_study_finallydb_gc_corrected.json",
         ("pooled", "harmonized", "auc_std")),
        ("0.681", "cross_study_loso.json",
         ("loso", "2", "pooled_test_auc", "auc")),
        ("0.936", "cross_study_loso.json",
         ("loso", "0", "pooled_test_auc", "auc")),
        ("0.554", "fusion_regularized_smoke.json",
         ("baseline_reference", "foundation_auc")),
        ("0.9042", "fusion_regularized_smoke.json",
         ("summary", "lr_baseline", "auc_mean")),
    ):
        if number not in flat_form:
            continue
        where = f"{artifact}:{'.'.join(str(p) for p in path)}"
        value = artifact_value(artifact, path)
        if value is None:
            problems.append(
                f"the form quotes {number}, but {artifact} holds no value "
                f"at {where}")
            continue
        if not matches(number, value):
            problems.append(
                f"the form quotes {number} as {where}, but that artifact "
                f"holds {value}")
            continue
        print(f"  form quotes {number} ({where})")

    # The claim table is where the form states its figures, and each row
    # names the artifact its figures come from. Every figure in such a
    # row is resolved against THAT artifact, so a row that quotes a
    # number the artifact does not hold is caught wherever the form
    # states it. The list above resolves a number only where the form
    # happens to quote it, so a stale copy among several copies of the
    # same figure passed.
    #
    # The limit is the one the whole repository has: the figure is
    # looked up by value, so a wrong number that happens to coincide
    # with some other value in the same artifact is not caught. The
    # list above is the one that pins a figure to its path, and it
    # catches the drift that matters most -- the artifact's own value
    # moving away from what the form says.
    for row in re.findall(r"^\|(.+)\|\s*$", form, re.M):
        artifacts = re.findall(r"results/([A-Za-z0-9_.-]+\.json)", row)
        if not artifacts:
            continue
        for written in re.findall(r"(?<![\w.])(\d+\.\d{3,})(?![\d])", row):
            resolved = False
            for artifact in artifacts:
                value = _any_value(artifact, written)
                if value is not None:
                    resolved = True
                    break
            if not resolved:
                problems.append(
                    f"the claim table quotes {written}, which none of "
                    f"{', '.join(artifacts)} holds")

    # A form that quotes a figure the v2.3.0 regeneration superseded would
    # put a stale number on the bioRxiv page. The list of superseded
    # figures lives with the other quotable numbers, so the form and the
    # drift guard cannot disagree about what is stale.
    for value in _numbers.SUPERSEDED:
        if value in flat_form:
            problems.append(
                f"the form quotes {value}, which the v2.3.0 regeneration "
                f"superseded")

    # The arXiv sheet's FIELD VALUES -- the title, the byline, the
    # affiliation, the categories, the DOI in the Comments field, the
    # licence -- are what the author types into arXiv's form. Every one
    # of them is a fact the repository already holds, and each is checked
    # against it here: a sheet that carries an older title or a different
    # affiliation puts a different paper on the arXiv page than the one
    # the PDF carries. The sheet's NUMBERS were already resolved against
    # their artifacts; these are the words.
    sheet = arxiv_sheet(form)
    if sheet:
        cff = open(CITATION, encoding="utf-8").read()
        title = _abstract.latex_title(tex)
        name, _affiliation, _orcid = _abstract.latex_author(tex)
        cff_orcid = _abstract.citation_orcid(cff)
        declared = re.search(r'^\s*affiliation:\s*"(.*?)"', cff, re.M)
        declared = (declared.group(1).split("(")[0].strip()
                    if declared else "")
        doi = _abstract.citation_field(cff, "doi")
        repo = _abstract.citation_field(cff, "repository-code")

        def field(key: str) -> str:
            return sheet.get(key, "")

        title_cell = field("Title")
        if title and title not in title_cell:
            problems.append(
                f"the arXiv sheet's title is {title_cell[:70]!r}; the "
                f"manuscript's title is {title!r}")

        authors = field("Authors")
        if name and name not in authors:
            problems.append(
                f"the arXiv sheet's author line does not name {name!r}")
        if declared and declared not in authors:
            problems.append(
                f"the arXiv sheet's author line does not carry the declared "
                f"affiliation {declared!r}")

        affiliation_cell = field("Author affiliation")
        if declared and declared not in affiliation_cell:
            problems.append(
                f"the arXiv sheet's affiliation field is "
                f"{affiliation_cell[:60]!r}; the declared affiliation is "
                f"{declared!r}")

        orcid_cell = field("ORCID")
        if cff_orcid and cff_orcid not in orcid_cell:
            problems.append(
                f"the arXiv sheet's ORCID field does not carry {cff_orcid}")

        # The categories decide which moderators see the paper and which
        # archive's readers find it. A category outside the archive the
        # author registered with is not a field arXiv accepts, so the
        # sheet's categories are checked against the archive rather than
        # against taste.
        categories = field("Categories")
        # The cell states the categories and then explains them -- which
        # categories cover what, and why no computer-science one is named.
        # Only the value is the field, so only the part before the
        # explanation is read; otherwise the explanation's own mention of
        # a category would count as the field's content.
        value_part = categories.split("—")[0]
        named = set(re.findall(r"\b([a-z-]+\.[A-Z]{2})\b", value_part))
        if not named:
            named = set(re.findall(r"\b([a-z-]+\.[A-Z]{2})\b", categories))
        if not named:
            problems.append(
                "the arXiv sheet names no category; arXiv asks for a primary "
                "one")
        wrong = sorted(c for c in named if not c.startswith("q-bio."))
        if wrong:
            problems.append(
                f"the arXiv sheet names {', '.join(wrong)}; the paper is a "
                "q-bio paper, and the author registers with q-bio")
        if "q-bio.GN" not in named:
            problems.append(
                "the arXiv sheet does not name q-bio.GN as a category")

        comments = field("Comments")
        if doi and doi not in comments:
            problems.append(
                f"the arXiv sheet's Comments field does not carry the "
                f"released DOI {doi}")
        if repo and repo not in comments:
            problems.append(
                f"the arXiv sheet's Comments field does not carry the "
                f"repository URL {repo}")

        licence = field("License")
        if licence and not any(option in licence
                               for option in ARXIV_LICENCES):
            problems.append(
                "the arXiv sheet does not name one of arXiv's licence "
                f"options ({', '.join(ARXIV_LICENCES)})")
        # The sheet's RECOMMENDED option is the bolded one, and it is what
        # the author is expected to pick. A recommendation that is not one
        # of arXiv's options cannot be picked at all.
        first_bold = re.search(r"\*\*(.+?)\*\*", licence)
        if first_bold:
            choice = first_bold.group(1).strip()
            if choice not in ARXIV_LICENCES and "perpetual" not in choice:
                problems.append(
                    f"the arXiv sheet recommends {choice!r}; arXiv's "
                    f"options are {', '.join(ARXIV_LICENCES)} and the "
                    "arXiv perpetual non-exclusive licence")
        # When the manuscript states its own licence on the first page, the
        # sheet's recommended option has to be that one: the dropdown and
        # the paper are two places the same choice is written down, and a
        # reader who compares them must find the same licence.
        stated = re.search(r"licensed under (CC BY(?:-[A-Z]+)* 4\.0)", tex)
        recommended = re.search(
            r"\*\*(CC BY(?:-[A-Z]+)* 4\.0|CC0)\*\*", licence)
        if stated and recommended and stated.group(1) != recommended.group(1):
            problems.append(
                f"the manuscript states it is licensed under "
                f"{stated.group(1)}, but the arXiv sheet recommends "
                f"{recommended.group(1)}; the first page and the dropdown "
                "have to name the same licence")

        files = field("Files")
        if files and _bundle._STEM not in files:
            problems.append(
                f"the arXiv sheet does not name the archive the builder "
                f"writes ({_bundle._STEM}.tar.gz)")

        # arXiv's metadata fields accept ASCII only -- "Our metadata
        # fields only accept ASCII input" -- and the usual cause of the
        # rejection is a curly quote or an em dash copied out of a PDF
        # viewer. These are the values that are typed into the form, so
        # they are checked for the characters arXiv refuses. The sheet's
        # own prose may hold them; the value may not.
        author_value = re.search(r"`([^`]+)`", authors)
        pasted = {
            "the title": title,
            "the author line": (author_value.group(1) if author_value
                                else authors),
            "the abstract field": field_text,
            "the Comments field": comments,
        }
        for what, value in pasted.items():
            bad = sorted({c for c in value if ord(c) > 127})
            if bad:
                problems.append(
                    f"{what} holds the non-ASCII character(s) "
                    f"{', '.join(repr(c) for c in bad)}; arXiv's metadata "
                    "fields accept ASCII only")

        # arXiv asks for the length in its Comments field -- "Indicate
        # number of pages and number of figures" -- and the numbers have
        # to be the ones the submission actually has: the page count of
        # the committed PDF and the figure count of the manuscript.
        counts = re.search(r"(\d+)\s+pages\D+(\d+)\s+figures", comments)
        if not counts:
            problems.append(
                "the arXiv sheet's Comments field does not state the page "
                "and figure counts; arXiv asks for them ('Indicate number "
                "of pages and number of figures')")
        else:
            pages, figures = int(counts.group(1)), int(counts.group(2))
            actual = submission_pdf_pages()
            if actual is not None and pages != actual:
                problems.append(
                    f"the Comments field says {pages} pages; the committed "
                    f"submission PDF has {actual}")
            if figures != manuscript_figures(tex):
                problems.append(
                    f"the Comments field says {figures} figures; the "
                    f"manuscript includes {manuscript_figures(tex)}")

    if problems:
        print()
        for p in problems:
            print(f"  !! {p}")
        return 1
    print("the submission form agrees with the current manuscript")
    return 0


if __name__ == "__main__":
    sys.exit(main())
