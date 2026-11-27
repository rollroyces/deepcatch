"""The release DOI has to land in every place that cites the release.

Why this file exists
--------------------
`ZENODO_SETUP.md` says the minted DOI goes into three places besides
`CITATION.cff`: `MODEL.md`'s BibTeX entry, the manuscript's data and code
availability section, and the methods manuscript's availability section.
The JOSS paper cites the release too, in its own "Code availability" and
"Research impact statement" sections -- and JOSS's reviewers read the
ARCHIVE the paper points at, so a JOSS paper that cites an older release
is a paper whose archive does not contain the paper. Five files, one DOI,
one hand -- and nothing checked that they agree.

A half-done release is worse than no release: a reader who follows the
citation metadata to a Zenodo record and a reader who follows the
manuscript get different answers, and one of them is a link that
resolves to nothing. The failure is invisible to every other guard here:
the figure guards pin numbers, the count guards pin sizes, and a DOI
that appears in one file and not another is neither.

What this test checks, and what it deliberately does not
-------------------------------------------------------
* If `CITATION.cff` declares a DOI, the model card's BibTeX entry, the
  manuscript's availability section and the methods manuscript's
  availability section must contain that same DOI.
* None of the four may contain a placeholder DOI. The repository once
  carried `10.5281/zenodo.to-be-assigned-on-first-release`; it was
  removed, and this is what keeps it from coming back.
* A DOI that appears in one of the availability statements but in
  neither the citation metadata nor the list of public archives this
  repository cites is a DOI nobody declared -- most likely a release
  that was started and not finished.

The two public archives are named explicitly, because a data archive's
DOI belongs in the availability statement without being this project's
citation.
"""
from __future__ import annotations

import re
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent

_CITATION = _REPO_ROOT / "CITATION.cff"
_MODEL = _REPO_ROOT / "MODEL.md"
_TEX = _REPO_ROOT / "paper" / "paper.tex"
_METHODS = _REPO_ROOT / "paper" / "METHODS_PAPER.md"
_JOSS = _REPO_ROOT / "paper.md"

# A DOI-shaped string.
#
# The character class stops at a closing brace as well: a DOI inside a
# LaTeX macro -- \url{https://doi.org/10.5281/zenodo.24453044} -- is
# followed by the macro's own brace, and a pattern that swallows it
# reads the DOI as "10.5281/zenodo.24453044}", which is no record.
# A markdown link is the same trap: the DOI is followed by the link's
# own brackets, so the class stops at ']' and ')' too.
_DOI = re.compile(r"10\.\d{4,9}/[^\s\"'<>,\}\]\)]+")

# A DOI that is a promise rather than a record.
_PLACEHOLDER = re.compile(
    r"10\.\d{4,9}/[^\s\"'<>,\}\]\)]*"
    r"(to-be-assigned|to-be-minted|to-be-added|todo|tbd|xxx|placeholder)",
    re.I,
)

# The public archives this repository cites in its availability statements.
# They are data, not this project's citation.
_PUBLIC_ARCHIVES = frozenset({
    "10.5281/zenodo.14013719",   # FinaleDB
    "10.5281/zenodo.6914806",    # CRAG/Jiang chr22 BAMs
})


def _section(text: str, start: str, end: str) -> str:
    """The text between two markers, inclusive of the start marker."""
    i = text.find(start)
    if i == -1:
        return ""
    j = text.find(end, i + len(start))
    return text[i:j] if j != -1 else text[i:]


def _trim_doi(text: str) -> str:
    """Drop the punctuation a sentence put after a DOI.

    A DOI that ends a sentence is followed by a full stop, and the full
    stop is not part of the identifier: "10.5281/zenodo.24453044." is
    the record 10.5281/zenodo.24453044 followed by punctuation. The
    repository's own DOI checker trims the same set, so the two cannot
    disagree about what a DOI is.
    """
    return text.rstrip("`}*_.,;:\\，；：。（）、")


def _dois(text: str) -> list[str]:
    """The DOIs in a text, with the trailing punctuation removed."""
    return [_trim_doi(raw) for raw in _DOI.findall(text)]


def _citation_doi() -> str | None:
    """The DOI the citation metadata declares, if any."""
    text = _CITATION.read_text(encoding="utf-8")
    match = re.search(r'^doi:\s*"?([^"\n]+?)"?\s*$', text, re.M)
    return match.group(1) if match else None


def _model_dois() -> list[str]:
    """The DOIs in the model card's BibTeX entry."""
    text = _MODEL.read_text(encoding="utf-8")
    block = _section(text, "```bibtex", "```\n")
    return _dois(block)


def _tex_dois() -> list[str]:
    """The DOIs in the manuscript's data and code availability section."""
    text = _TEX.read_text(encoding="utf-8")
    section = _section(text, r"\section*{Data and code availability}",
                       r"\section*{")
    return _dois(section)


def _methods_dois() -> list[str]:
    """The DOIs in the methods manuscript's availability section."""
    text = _METHODS.read_text(encoding="utf-8")
    section = _section(text, "## 5. Availability", "\n## ")
    return _dois(section)


def _joss_dois() -> list[str]:
    """The DOIs in the JOSS paper's availability and impact sections.

    The JOSS paper cites the release twice -- in "Code availability" and
    in "Research impact statement" -- and its References section cites
    other people's papers, which are not this project's release. Only
    the two sections that speak about this release are read.
    """
    text = _JOSS.read_text(encoding="utf-8")
    found: list[str] = []
    for heading in ("# Code availability", "# Research impact statement"):
        section = _section(text, heading, "\n# ")
        found.extend(_dois(section))
    return found


def _citation_version() -> str | None:
    """The version the citation metadata declares."""
    text = _CITATION.read_text(encoding="utf-8")
    match = re.search(r'^version:\s*"?([\d.]+)"?\s*$', text, re.M)
    return match.group(1) if match else None


def _changelog_version() -> str | None:
    """The version the changelog's newest heading names."""
    text = (_REPO_ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    match = re.search(r"^## \[([\d.]+)\]", text, re.M)
    return match.group(1) if match else None


def _zenodo_setup_version() -> str | None:
    """The version the release guide calls the current one."""
    text = (_REPO_ROOT / "ZENODO_SETUP.md").read_text(encoding="utf-8")
    match = re.search(r"\*\*Current release:\s*`v?([\d.]+)`", text)
    return match.group(1) if match else None


def _readme_version() -> str | None:
    """The version the README's BibTeX citation block names."""
    text = (_REPO_ROOT / "README.md").read_text(encoding="utf-8")
    match = re.search(r"version\s*=\s*\{([\d.]+)\}", text)
    return match.group(1) if match else None


def _site_version() -> str | None:
    """The version the landing page's badge names.

    The badge element is matched rather than the first ``vX.Y.Z`` on the
    page: the page also mentions older versions in prose, and the first
    one on the page is not necessarily the current one.
    """
    path = _REPO_ROOT / "docs" / "site" / "index.html"
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    match = re.search(r'<span class="badge">v(\d+\.\d+\.\d+)', text)
    return match.group(1) if match else None


def test_the_release_doi_reaches_every_place_that_cites_it():
    """A declared DOI must appear in the model card and both manuscripts."""
    declared = _citation_doi()
    if declared is None:
        # No DOI has been minted yet; the other guards make sure a
        # placeholder cannot stand in for one.
        return

    for name, found in (
        ("MODEL.md's BibTeX entry", _model_dois()),
        ("paper/paper.tex's availability section", _tex_dois()),
        ("paper/METHODS_PAPER.md's availability section", _methods_dois()),
        ("paper.md's availability sections", _joss_dois()),
    ):
        assert declared in found, (
            f"{name} does not cite the DOI that CITATION.cff declares "
            f"({declared}). A release that cites a DOI in one place and not "
            "in another sends readers to two different answers."
        )

    # The version travels with the DOI, and it travels to more places
    # than the DOI does: the citation metadata, the changelog's newest
    # heading, the release guide, the README's badge and history table,
    # the landing page's badge, and the name of the release artefact
    # itself. Nothing checked that they agreed, so a release cut could
    # leave the changelog naming one version, the README another, and
    # the uploaded PDF a third -- with each file internally consistent
    # and no check anywhere.
    #
    # The tag is not consulted: CI's checkout fetches a single commit
    # without the tags, so a check that ran `git tag` would pass there
    # for the wrong reason or fail for no reason at all. The version
    # the documents agree on is the one that has to be right.
    version = _citation_version()
    assert version, "CITATION.cff declares no version"
    for name, found in (
        ("CHANGELOG.md's newest heading", _changelog_version()),
        ("ZENODO_SETUP.md's current release", _zenodo_setup_version()),
        ("README.md's citation block", _readme_version()),
        ("docs/site/index.html's badge", _site_version()),
    ):
        assert found == version, (
            f"{name} says {found or '(none)'}; CITATION.cff says {version}. "
            "A release has to be one version across every surface: a reader "
            "who reads the changelog and a reader who reads the landing "
            "page must be reading about the same release."
        )

    artefact = _REPO_ROOT / "paper" / f"biorxiv_submission_v{version}.pdf"
    assert artefact.exists(), (
        f"the release artefact {artefact.name} does not exist, but the "
        f"version {version} is the one every surface declares. The "
        "artefact is what the GitHub release attaches and what the "
        "Zenodo archive is built from."
    )


def test_no_placeholder_doi_survives_in_the_citation_metadata():
    """A promised DOI is not a DOI."""
    for name, path in (
        ("CITATION.cff", _CITATION),
        ("MODEL.md", _MODEL),
        ("paper/paper.tex", _TEX),
        ("paper/METHODS_PAPER.md", _METHODS),
        ("paper.md", _JOSS),
    ):
        text = path.read_text(encoding="utf-8")
        placeholders = _PLACEHOLDER.findall(text)
        assert not placeholders, (
            f"{name} still carries a placeholder DOI. A placeholder renders "
            "as a link to a record that does not exist; declare no DOI until "
            "one is minted."
        )


def test_a_doi_in_an_availability_statement_is_declared_somewhere():
    """A DOI nobody declared is a release that was not finished."""
    declared = _citation_doi()
    known = set(_PUBLIC_ARCHIVES)
    if declared:
        known.add(declared)

    for name, found in (
        ("paper/paper.tex's availability section", _tex_dois()),
        ("paper/METHODS_PAPER.md's availability section", _methods_dois()),
        ("paper.md's availability sections", _joss_dois()),
        ("MODEL.md's BibTeX entry", _model_dois()),
    ):
        undeclared = [doi for doi in found if doi not in known]
        assert not undeclared, (
            f"{name} cites a DOI that neither CITATION.cff nor the public "
            "archives declare: " + ", ".join(undeclared)
            + "\nEither the release is half done (add it to CITATION.cff) "
              "or the DOI is wrong."
        )
