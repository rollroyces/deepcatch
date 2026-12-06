"""The cost and evidence registry must not invent a number.

What this file checks
---------------------
Every price in the registry carries a source, every unsourced price is
``None``, and the cost-to-information ranking only compares panels whose
evidence was measured on populations where the comparison means
something.

Why this is a test and not a comment
------------------------------------
The registry is the economic argument of the whole triage layer. A
single wrong price -- an invented figure, a decimal point, a price
carried over from the wrong market -- silently becomes a ranking, and a
ranking is what a reader acts on. The guards below are the difference
between a registry that is checked and one that is trusted.
"""
from __future__ import annotations

import os
import sys

import pytest

_REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from src.triage.registry import (  # noqa: E402
    ASSAYS,
    EVIDENCE,
    canonical_features,
    cost_to_information_ratio,
    mutual_information_bits,
    panel_cost,
    rank_panels,
)


def test_every_cost_figure_carries_a_source():
    """A price without a source is an assertion, not a measurement."""
    for key, assay in ASSAYS.items():
        assert assay.costs, f"{key} has no cost figures at all"
        for market, figure in assay.costs.items():
            assert figure.source, (
                f"{key}/{market} has a price with no source"
            )
            assert figure.source.strip(), (
                f"{key}/{market} has a blank source"
            )


def test_no_cost_figure_is_invented():
    """Where a price is not sourced it is None, and stays None."""
    # HbA1c's US standalone price is not in any source read for this
    # registry, so it must be absent rather than estimated.
    assert ASSAYS["HBA1C"].cost_in("us_medicare") is None
    assert ASSAYS["HBA1C"].cost_in("us_selfpay") is None
    # HbA1c is not on the cited list of Hong Kong's free basic items, so
    # its public price is unknown rather than free.
    assert ASSAYS["HBA1C"].cost_in("hk_public") is None


def test_the_prices_that_are_sourced_have_the_values_the_sources_give():
    """Spot-check the figures the economics rest on."""
    # CMS 2026 Clinical Laboratory Fee Schedule.
    assert ASSAYS["CBC"].cost_in("us_medicare") == pytest.approx(8.0)
    assert ASSAYS["CMP"].cost_in("us_medicare") == pytest.approx(10.56)
    # The blood draw is charged once per venipuncture, so the two-panel
    # figure is the sum of the panels plus that fee.
    assert ASSAYS["CBC_CMP"].cost_in("us_medicare") == pytest.approx(18.56)
    # Hong Kong's public system lists both as free basic items.
    assert ASSAYS["CBC"].cost_in("hk_public") == 0.0
    assert ASSAYS["CMP"].cost_in("hk_public") == 0.0
    # The comparator the gate exists to reduce the volume of.
    assert ASSAYS["GALLERI"].cost_in("us_selfpay") == pytest.approx(949.0)


def test_a_free_panel_has_a_zero_cost_not_a_missing_one():
    """Free and unknown are different, and the ranking must tell them apart."""
    assert ASSAYS["CBC"].cost_in("hk_public") is not None
    assert ASSAYS["CBC"].cost_in("hk_public") == 0.0
    assert ASSAYS["LIPID"].cost_in("us_medicare") is None


def test_the_cost_to_information_ratio_is_dollars_per_auc_point():
    assert cost_to_information_ratio(8.0, 0.77) == pytest.approx(
        8.0 / 0.27
    )
    assert cost_to_information_ratio(8.0, 0.50) is None
    assert cost_to_information_ratio(None, 0.77) is None
    assert cost_to_information_ratio(8.0, None) is None


def test_the_ranking_never_prices_information_it_does_not_have():
    """A panel without a comparable AUC is not ranked -- and says so."""
    rows = rank_panels(market="us_medicare")
    by_panel = {row["panel"]: row for row in rows}
    assert by_panel["CBC"]["ranked"] is True
    assert by_panel["CBC"]["usd_per_auc_point"] is not None
    for panel in ("CMP", "CBC_CMP", "HBA1C", "LIPID"):
        row = by_panel[panel]
        assert row["ranked"] is False
        assert row["usd_per_auc_point"] is None
        assert row["not_ranked_reason"]


def test_the_ranking_excludes_evidence_from_a_different_prevalence():
    """The multiple-myeloma AUC is not comparable with a screening AUC."""
    myeloma = [e for e in EVIDENCE if e.panel == "CBC_CMP"]
    assert myeloma, "the chemistry evidence is missing from the registry"
    for entry in myeloma:
        assert entry.comparable_for_ranking is False
        assert entry.prevalence and entry.prevalence > 0.2, (
            "the excluded row is excluded because of its prevalence, so a "
            "future edit that lowers it has to revisit the flag"
        )


def test_the_stewardship_precedent_is_not_a_cancer_detection_measurement():
    """The procalcitonin study measures a lab result, not a cancer."""
    stewardship = [e for e in EVIDENCE if "procalcitonin" in e.endpoint]
    assert stewardship
    for entry in stewardship:
        assert entry.comparable_for_ranking is False


def test_every_evidence_row_carries_its_citation_and_cohort():
    for entry in EVIDENCE:
        assert entry.citation.strip()
        assert entry.cohort.strip()
        assert entry.n >= 0


def test_mutual_information_bits_converts_nats():
    assert mutual_information_bits(0.6931471805599453) == pytest.approx(1.0)


def test_canonical_features_cover_both_panels_and_reject_the_unknown():
    features = canonical_features("CBC_CMP")
    assert "hemoglobin" in features
    assert "albumin" in features
    assert len(set(features)) == len(features)
    with pytest.raises(KeyError):
        canonical_features("NOT_A_PANEL")


def test_panel_cost_raises_for_an_unknown_panel():
    assert panel_cost("CBC", "us_medicare") == pytest.approx(8.0)
    with pytest.raises(KeyError):
        panel_cost("NOT_A_PANEL", "us_medicare")
