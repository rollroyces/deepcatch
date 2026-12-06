"""Assay, cost and evidence registry for the low-cost triage layer.

Why this module exists
----------------------
The triage layer's whole argument is an economic one: it must earn its keep
against the expensive test it gates. That argument only works if the costs
and the predictive signal both come with a source attached, because both
numbers move: a lab price changes with the fee schedule, and an AUC moves
with the cohort it was measured on.

So this module keeps two registries side by side:

* ``ASSAYS`` — what a panel costs, in several markets, each figure carrying
  the source it came from.
* ``EVIDENCE`` — what each panel has been measured to achieve, with the
  cohort, the prevalence and the citation.

Every figure that is not in a cited source is ``None``. It is never
guessed and never back-filled from a neighbouring row: an unknown price is
an unknown price, and a ranking that quietly invented one would be worse
than no ranking.

The cost-to-information ratio
-----------------------------
``cost_to_information_ratio`` divides a panel's price by the predictive
signal it buys, expressed as AUC above chance (``AUC - 0.5``). It answers
"how many dollars does one point of discrimination cost", which is the
question a triage gate actually has to answer: the gate is not judged on
its own AUC, it is judged on whether it lets fewer people pay for the
expensive test.

Two cautions the callers must carry:

1. AUC above chance is not information in the Shannon sense. It is a
   comparable, monotone proxy that works across panels measured on
   different cohorts, which is what a ranking needs and what a proper
   mutual-information comparison (which needs the same cohort) does not.
   Where same-cohort data exist, ``mutual_information_bits`` is the better
   currency and the selector should use it.
2. The AUCs come from different cohorts, so the ratios compare panels
   measured under different conditions. They are a screening argument for
   which panel to try first, not a proof that one panel dominates.

Research use only. Not a clinical device.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Optional

__all__ = [
    "CostFigure",
    "Assay",
    "Evidence",
    "ASSAYS",
    "EVIDENCE",
    "PANEL_FEATURES",
    "PANEL_DRAWS",
    "canonical_features",
    "cost_to_information_ratio",
    "mutual_information_bits",
    "rank_panels",
    "panel_cost",
]


# ---------------------------------------------------------------------------
# Cost figures
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CostFigure:
    """One price for one assay in one market.

    ``amount`` is in the unit named by ``currency``. ``low``/``high`` carry
    the published range when the source gave one instead of a point.
    ``source`` names where the figure came from so a reader can check it.
    """

    amount: Optional[float]
    currency: str
    source: str
    low: Optional[float] = None
    high: Optional[float] = None
    note: str = ""

    @property
    def is_known(self) -> bool:
        return self.amount is not None

    def as_dict(self) -> dict:
        return {
            "amount": self.amount,
            "currency": self.currency,
            "low": self.low,
            "high": self.high,
            "source": self.source,
            "note": self.note,
        }


# ---------------------------------------------------------------------------
# Assays
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Assay:
    """A blood panel the triage layer can ask for.

    ``draws`` counts venipunctures, not analytes: a CBC and a CMP are two
    panels but can share one tube draw, and the cost that matters for a
    screening gate is the marginal cost of asking for one more test at the
    counter.
    """

    key: str
    name: str
    cpt: str
    draws: int
    costs: dict[str, CostFigure] = field(default_factory=dict)

    def cost_in(self, market: str) -> Optional[float]:
        figure = self.costs.get(market)
        return None if figure is None else figure.amount

    def as_dict(self) -> dict:
        return {
            "key": self.key,
            "name": self.name,
            "cpt": self.cpt,
            "draws": self.draws,
            "costs": {k: v.as_dict() for k, v in self.costs.items()},
        }


# Source shorthands, so a reader can see where a figure came from without
# leaving the file.
_CMS = ("CMS 2026 Clinical Laboratory Fee Schedule (national rates, "
        "no geographic adjustment), as reported in coveredusa.org/en/cost/"
        "blood-test and realcostreport.com/healthcare/medical-costs/"
        "lab-test-costs/ (both read 2026).")
_CMS_BUNDLE = ("CMS 2026 Clinical Laboratory Fee Schedule, as reported in "
               "vitaldecades.com/articles/blood-test-cost-without-"
               "insurance (file 26CLABQ4, read 2026-11-16).")
_SELFPAY = ("2026 self-pay cash prices, as reported in coveredusa.org/en/"
            "cost/blood-test and realcostreport.com (Quest / Labcorp "
            "published prices, read 2026).")
_HKA = ("Hong Kong Adventist Hospital published fee schedule, effective "
        "2026-10-14 (hkah.org.hk, Clinical Laboratory & Pathology).")
_HA = ("Hong Kong Hospital Authority charges for eligible persons, as "
       "quoted in hktransgenderdiverse.info/en/gac-expenditures (public "
       "healthcare fees reform effective 2026-01-01).")
_HKMKT = ("Hong Kong market reference price ranges, hkhowmuch.com "
          "(market reference only; not a published fee schedule).")

ASSAYS: dict[str, Assay] = {
    "CBC": Assay(
        key="CBC",
        name="Complete blood count",
        cpt="85025",
        draws=1,
        costs={
            "us_medicare": CostFigure(
                8.0, "USD", _CMS,
                note="Medicare pays the lab about $8; no deductible or "
                     "coinsurance for a covered clinical diagnostic test."),
            "us_selfpay": CostFigure(
                30.0, "USD", _SELFPAY,
                low=8.0, high=200.0,
                note="National median about $30. Independent / "
                     "direct-to-consumer labs bill $8-$45; hospital "
                     "outpatient chargemaster $60-$200."),
            "hk_public": CostFigure(
                0.0, "HKD", _HA,
                note="Listed as a basic blood item, free of charge for "
                     "eligible persons at HA clinics."),
            "hk_private": CostFigure(
                363.0, "HKD", _HKA,
                low=300.0, high=600.0,
                note="HK$363 standard room, HK$300 outpatient at HKAH. "
                     "Market reference range HK$150-HK$600 (hkhowmuch)."),
        },
    ),
    "CMP": Assay(
        key="CMP",
        name="Comprehensive metabolic panel",
        cpt="80053",
        draws=1,
        costs={
            "us_medicare": CostFigure(
                10.56, "USD", _CMS,
                note="National reference-lab rate for CPT 80053."),
            "us_selfpay": CostFigure(
                None, "USD", _SELFPAY,
                low=10.0, high=120.0,
                note="Published ranges conflict: coveredusa gives $10-$50 "
                     "at independent labs; realcostreport gives $40-$120 "
                     "for Quest/Labcorp self-pay. No median is published, "
                     "so no point figure is recorded."),
            "hk_public": CostFigure(
                0.0, "HKD", _HA,
                note="Liver function and renal function tests are listed "
                     "basic items, free of charge for eligible persons."),
            "hk_private": CostFigure(
                1979.0, "HKD", _HKA,
                note="Derived: HKAH renal function HK$805 + liver function "
                     "HK$1,174 = HK$1,979 at standard room rates. HKAH "
                     "bills these two tests separately rather than as a "
                     "CMP."),
        },
    ),
    "CBC_CMP": Assay(
        key="CBC_CMP",
        name="Complete blood count + comprehensive metabolic panel",
        cpt="85025 + 80053",
        draws=1,
        costs={
            "us_medicare": CostFigure(
                18.56, "USD", _CMS,
                note="CBC $8.00 + CMP $10.56. Excludes the $9.34 blood-draw "
                     "fee (CPT 36415), which is charged once per venipuncture."),
            "us_selfpay": CostFigure(
                None, "USD", _SELFPAY,
                low=18.0, high=170.0,
                note="Sum of the two published independent-lab ranges. No "
                     "published combined point figure."),
            "hk_public": CostFigure(
                0.0, "HKD", _HA,
                note="All of the components are basic items, free of charge "
                     "for eligible persons."),
            "hk_private": CostFigure(
                2342.0, "HKD", _HKA,
                note="Derived: CBC HK$363 + RFT HK$805 + LFT HK$1,174 = "
                     "HK$2,342 at standard room rates."),
        },
    ),
    "HBA1C": Assay(
        key="HBA1C",
        name="Glycated haemoglobin (HbA1c)",
        cpt="82947",
        draws=1,
        costs={
            "us_medicare": CostFigure(
                None, "USD", _CMS,
                note="Not separated from the four-panel bundle figure of "
                     "$50.77 in the sources read; no standalone point "
                     "figure recorded."),
            "us_selfpay": CostFigure(
                None, "USD", _SELFPAY,
                note="No standalone published figure in the sources read."),
            "hk_public": CostFigure(
                None, "HKD", _HA,
                note="HbA1c is not in the basic-items list quoted by this "
                     "source (liver function, renal function, fasting blood "
                     "glucose, lipid profile, CBC). Its HA charge is not "
                     "recorded here rather than assumed free."),
            "hk_private": CostFigure(
                502.0, "HKD", _HKA,
                low=415.0, high=800.0,
                note="HK$502 standard room, HK$415 outpatient at HKAH. "
                     "Market reference range HK$200-HK$800 (hkhowmuch)."),
        },
    ),
    "LIPID": Assay(
        key="LIPID",
        name="Lipid profile",
        cpt="80061",
        draws=1,
        costs={
            "us_medicare": CostFigure(
                None, "USD", _CMS,
                low=9.0, high=14.0,
                note="The sources give $9-$14 as the Medicare rate for a "
                     "panel of this class; no code-specific point figure."),
            "us_selfpay": CostFigure(
                None, "USD", _SELFPAY,
                note="No standalone published figure in the sources read."),
            "hk_public": CostFigure(
                0.0, "HKD", _HA,
                note="Lipid profile is a listed basic item, free of charge "
                     "for eligible persons."),
            "hk_private": CostFigure(
                847.0, "HKD", _HKA,
                low=700.0, high=800.0,
                note="HK$847 standard room, HK$700 outpatient at HKAH. "
                     "Market reference range HK$200-HK$800 (hkhowmuch)."),
        },
    ),
    "GALLERI": Assay(
        key="GALLERI",
        name="Galleri multi-cancer early detection test (methylation cfDNA)",
        cpt="LDT",
        draws=1,
        costs={
            "us_selfpay": CostFigure(
                949.0, "USD",
                "Published self-pay list prices: $949 list for Galleri, "
                "$599-$799 through providers and offers; Cancerguard "
                "$689 self-pay (keep.health and healthcheck.org, 2026).",
                low=599.0, high=949.0,
                note="The comparator this triage layer exists to reduce "
                     "the volume of. Not FDA-approved as of the writing "
                     "of this file; sold as a laboratory-developed test."),
        },
    ),
    "ONCOSEEK": Assay(
        key="ONCOSEEK",
        name="OncoSeek seven protein tumour markers (electrochemiluminescence)",
        cpt="panel",
        draws=1,
        costs={
            "us_selfpay": CostFigure(
                25.0, "USD",
                "Published affordability figure for the OncoSeek panel: "
                "'less than $25' (ASCO abstract, e-jmii.com S2589537023002183).",
                high=25.0,
                note="Upper bound, not a point price. Included because it "
                     "is the closest published cheap-but-panel-shaped "
                     "comparator: $25 buys seven tumour markers, not one "
                     "routine chemistry panel."),
        },
    ),
}


# ---------------------------------------------------------------------------
# Evidence
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Evidence:
    """What a panel has been measured to do, on a named cohort.

    ``prevalence`` matters more than the AUC here. A routine-chemistry
    panel measured at 0.72% prevalence (the CBC breast-cancer cohort) is a
    different instrument from the same panel measured at 48% prevalence
    (the multiple-myeloma referral cohort), and the AUCs are not
    interchangeable.

    ``comparable_for_ranking`` says whether this row may be used to rank
    panels against each other. It requires a cancer-detection endpoint
    measured on a screening-like population. The rows that fail that
    test are kept -- they are the evidence for *why* a panel is on the
    ladder -- but they are kept out of the ranking, because putting a
    referral-cohort AUC next to a screening-prevalence AUC produces a
    number that looks like a comparison and is not one.
    """

    panel: str
    citation: str
    cohort: str
    n: int
    prevalence: Optional[float]
    auc: Optional[float]
    auc_ci: tuple[Optional[float], Optional[float]] = (None, None)
    endpoint: str = "cancer vs control"
    comparable_for_ranking: bool = False
    role: str = "supporting"
    note: str = ""

    @property
    def auc_above_chance(self) -> Optional[float]:
        if self.auc is None:
            return None
        return max(0.0, self.auc - 0.5)

    def as_dict(self) -> dict:
        return {
            "panel": self.panel,
            "citation": self.citation,
            "cohort": self.cohort,
            "n": self.n,
            "prevalence": self.prevalence,
            "auc": self.auc,
            "auc_ci": list(self.auc_ci) if self.auc_ci else None,
            "auc_above_chance": self.auc_above_chance,
            "endpoint": self.endpoint,
            "comparable_for_ranking": self.comparable_for_ranking,
            "role": self.role,
            "note": self.note,
        }


EVIDENCE: tuple[Evidence, ...] = (
    Evidence(
        panel="CBC",
        citation=(
            "Los B, Rocha BA, et al. 'AI-driven pre-screening for colorectal "
            "cancer using complete blood counts: toward broader population "
            "impact.' Int J Colorectal Dis (2025). PMID 41251828."
        ),
        cohort="28,450 adults aged 45-75 with colonoscopy within 6 months of a CBC",
        n=28450,
        prevalence=0.018,
        auc=0.77,
        auc_ci=(0.75, 0.77),
        endpoint="colorectal cancer vs benign findings",
        comparable_for_ranking=True,
        role="headline",
        note=(
            "Ridge regression on age + red cell distribution width + "
            "systemic inflammation response index + haemoglobin. In the "
            "7.25% subgroup that also had a FIT result, FIT showed higher "
            "sensitivity for CRC (88% vs 64%) but lower specificity "
            "(77% vs 81%)."
        ),
    ),
    Evidence(
        panel="CBC",
        citation=(
            "Araujo DC, Rocha BA, Gomes KB, et al. 'Unlocking the complete "
            "blood count as a risk stratification tool for breast cancer "
            "using machine learning: a large scale retrospective study.' "
            "Sci Rep 14:10841 (2024). doi:10.1038/s41598-024-61215-y"
        ),
        cohort="396,848 women aged 40-70 with breast imaging or biopsy within 6 months of a CBC",
        n=396848,
        prevalence=0.0072,
        auc=0.64,
        auc_ci=(0.64, 0.65),
        endpoint="breast cancer vs BI-RADS 1-2",
        comparable_for_ranking=True,
        role="headline",
        note=(
            "Ridge regression on age + neutrophil-lymphocyte ratio + red "
            "blood cell count; LightGBM was slightly worse and less "
            "interpretable. Risk-group relative ratios 1.99 / 1.32 / 1.02 / "
            "0.42 across the four quartiles."
        ),
    ),
    Evidence(
        panel="CBC_CMP",
        citation=(
            "Erdogdu B, et al. 'Routine Laboratory-Based Machine Learning for "
            "Discriminating Multiple Myeloma from Clinical Mimickers: "
            "Development and Internal Validation of a Diagnostic Prediction "
            "Model.' Diagnostics 16(18):2928 (2026)."
        ),
        cohort="422 consecutive haematology referrals for suspected multiple myeloma",
        n=422,
        prevalence=0.481,
        auc=0.955,
        auc_ci=(0.950, 0.955),
        endpoint="multiple myeloma vs clinical mimickers",
        comparable_for_ranking=False,
        role="directional evidence for the chemistry tier",
        note=(
            "Total protein (adjusted OR 11.95), calcium (9.62), haemoglobin "
            "(4.34) and albumin (0.16) were the strongest independent "
            "predictors. Ensemble stacking had the best calibration "
            "(Brier 0.084, calibration slope 1.14). Prevalence is 48% "
            "because this is a referral cohort, not a screening "
            "population - the AUC is not comparable with the 1.8% and "
            "0.72% rows above."
        ),
    ),
    Evidence(
        panel="CBC",
        citation=(
            "Ispir E, Topcu DI, Sahin T. 'Machine Learning to Target "
            "Procalcitonin Testing.' Am J Manag Care."
        ),
        cohort="tertiary hospital, routine CBC + CRP + creatinine, temporally validated",
        n=0,
        prevalence=None,
        auc=0.90,
        auc_ci=None,
        endpoint="procalcitonin positivity (>= 0.50 ng/mL), not disease",
        comparable_for_ranking=False,
        role="pattern precedent for the cascade, not a cancer measurement",
        note=(
            "The precedent for this layer's shape, not for its endpoint: a "
            "cheap-panel model (AUROC 0.90) used to decide who gets the "
            "expensive test, cutting procalcitonin ordering by about 27% at "
            "similar per-patient cost, with a decision curve showing net "
            "benefit over testing everyone."
        ),
    ),
    Evidence(
        panel="ONCOSEEK",
        citation=(
            "Luo Q, et al. 'A panel of seven protein tumour markers for "
            "effective and affordable multi-cancer early detection by "
            "artificial intelligence.' J Microbiol Immunol Infect; ASCO "
            "abstract 226967; e-jmii.com S2589537023002183."
        ),
        cohort="1,959 cancer + 7,423 non-cancer across SeekIn, Sun Yat-sen and Johns Hopkins",
        n=9382,
        prevalence=None,
        auc=None,
        auc_ci=None,
        endpoint="multi-cancer detection",
        note=(
            "No AUC is published in the abstract; the reported operating "
            "points are sensitivity 51.7% overall (37.1%-77.6% by cancer "
            "type), specificity 92.9% (raised from 56.9% by the AI step) "
            "and tissue-of-origin accuracy 66.8%."
        ),
    ),
    Evidence(
        panel="GALLERI",
        citation=(
            "Nabavizadeh N, et al. 'Performance and safety of a multi-cancer "
            "early detection test: the PATHFINDER 2 study.' Nat Med "
            "32(10):3760 (2026); Sasieni P, et al. N Engl J Med 395(14):1374 "
            "(2026)."
        ),
        cohort="PATHFINDER 2 (32,007 adults) and the NHS-Galleri trial (142,250 people)",
        n=32007,
        prevalence=None,
        auc=None,
        auc_ci=None,
        endpoint="multi-cancer early detection",
        note=(
            "PATHFINDER 2: specificity 99.6%, sensitivity 39.3% of cancers "
            "diagnosed within a year, 13.6%-21.4% at stage I, and 60.3% of "
            "positives confirmed as cancer. NHS-Galleri: sensitivity 30.7%, "
            "52.0% of positives confirmed, and the randomised primary "
            "endpoint was not met (rate ratio 1.03), with stage IV "
            "diagnoses down 14% and early-stage diagnoses up 16%."
        ),
    ),
)


# ---------------------------------------------------------------------------
# Panel -> feature map
# ---------------------------------------------------------------------------

#: Canonical feature keys per panel. These are the column names the loader
#: in ``features.py`` expects. Every key is derived from ONE tube of blood:
#: the CBC keys share a draw, the CMP keys share a draw.
PANEL_FEATURES: dict[str, tuple[str, ...]] = {
    "CBC": (
        "hemoglobin",          # g/dL
        "hematocrit",           # %
        "red_cell_count",       # 10^12/L
        "rdw",                  # %
        "mcv",                  # fL
        "mch",                  # pg
        "wbc",                  # 10^9/L
        "neutrophils",          # %
        "lymphocytes",          # %
        "monocytes",            # %
        "platelets",            # 10^9/L
    ),
    "CMP": (
        "albumin",              # g/dL
        "total_protein",        # g/dL
        "calcium",              # mg/dL
        "glucose",              # mg/dL
        "creatinine",           # mg/dL
        "ast",                  # U/L
        "alt",                  # U/L
    ),
    "HBA1C": ("hba1c",),
    "LIPID": ("total_cholesterol", "ldl", "hdl", "triglycerides"),
}

#: How many venipunctures each panel costs. CBC and CMP can share one draw.
PANEL_DRAWS: dict[str, int] = {
    "CBC": 1,
    "CMP": 1,
    "CBC_CMP": 1,
    "HBA1C": 1,
    "LIPID": 1,
}


def canonical_features(panel: str) -> tuple[str, ...]:
    """The canonical feature keys for a panel.

    ``CBC_CMP`` is the union of the two panels. Unknown panels raise
    rather than returning an empty tuple: an empty feature set would
    train a model on nothing and report a confident number.
    """
    if panel in PANEL_FEATURES:
        return PANEL_FEATURES[panel]
    if panel == "CBC_CMP":
        return PANEL_FEATURES["CBC"] + PANEL_FEATURES["CMP"]
    raise KeyError(
        f"unknown panel {panel!r}; known panels: "
        f"{sorted(set(PANEL_FEATURES) | {'CBC_CMP'})}"
    )


# ---------------------------------------------------------------------------
# Cost-to-information
# ---------------------------------------------------------------------------

def panel_cost(panel: str, market: str) -> Optional[float]:
    """The price of a panel in one market, or ``None`` if not sourced."""
    assay = ASSAYS.get(panel)
    if assay is None:
        raise KeyError(f"unknown panel {panel!r}")
    return assay.cost_in(market)


def cost_to_information_ratio(cost: Optional[float],
                               auc: Optional[float]) -> Optional[float]:
    """Dollars per point of AUC above chance.

    ``cost / (auc - 0.5)``. ``None`` if either input is unknown, so an
    unsourced price never turns into a ranking.

    The unit is "US dollars per 0.1 of AUC above chance" divided by 10,
    i.e. dollars per one AUC point above chance. A panel with a price of
    $8 and an AUC of 0.77 costs about $29.6 per AUC point above chance;
    one with a price of $949 and a sensitivity-based operating point has no
    AUC in this registry at all, so it has no ratio either.
    """
    if cost is None or auc is None:
        return None
    signal = max(0.0, auc - 0.5)
    if signal <= 0.0:
        return None
    return cost / signal


def mutual_information_bits(mi_nats: float) -> float:
    """Mutual information in nats converted to bits.

    Used when same-cohort data exist and the panels can be compared in a
    currency that does not depend on the cohort mix. A model that emits a
    continuous score can have a large MI and a modest AUC, and vice
    versa; the ratio below is only meaningful when both numbers come from
    the same cohort.
    """
    return mi_nats / 0.6931471805599453


def rank_panels(market: str = "us_medicare",
                panels: Optional[Iterable[str]] = None) -> list[dict]:
    """Rank panels by cost-to-information ratio, cheapest information first.

    Uses the best-published AUC for each panel from ``EVIDENCE``. Because
    the AUCs come from different cohorts, the ranking is a screening
    argument for what to try first, not a proof of dominance; each row
    carries its citation and cohort so the reader can see the conditions
    the number was measured under.
    """
    if panels is None:
        panels = ["CBC", "CMP", "CBC_CMP", "HBA1C", "LIPID"]
    rows: list[dict] = []
    for panel in panels:
        assay = ASSAYS.get(panel)
        if assay is None:
            continue
        cost = assay.cost_in(market)
        comparable = [
            e for e in EVIDENCE
            if e.panel == panel and e.auc is not None
            and e.comparable_for_ranking
        ]
        if not comparable:
            rows.append({
                "panel": panel,
                "name": assay.name,
                "cost": cost,
                "currency": (
                    assay.costs[market].currency if market in assay.costs
                    else None
                ),
                "market": market,
                "auc": None,
                "auc_above_chance": None,
                "usd_per_auc_point": None,
                "ranked": False,
                "not_ranked_reason": (
                    "no cancer-detection AUC measured on a screening-like "
                    "population is available for this panel"
                ),
                "n": None,
                "prevalence": None,
                "citation": None,
                "cohort": None,
            })
            continue
        best = max(comparable, key=lambda e: e.auc_above_chance or 0.0)
        ratio = cost_to_information_ratio(cost, best.auc)
        rows.append({
            "panel": panel,
            "name": assay.name,
            "cost": cost,
            "currency": (
                assay.costs[market].currency if market in assay.costs else None
            ),
            "market": market,
            "auc": best.auc,
            "auc_above_chance": best.auc_above_chance,
            "usd_per_auc_point": ratio,
            "ranked": True,
            "not_ranked_reason": None,
            "n": best.n,
            "prevalence": best.prevalence,
            "citation": best.citation,
            "cohort": best.cohort,
        })
    ranked = [row for row in rows if row["ranked"]]
    unranked = [row for row in rows if not row["ranked"]]
    ranked.sort(key=lambda r: (r["usd_per_auc_point"] is None,
                                r["usd_per_auc_point"] or float("inf")))
    return ranked + unranked
