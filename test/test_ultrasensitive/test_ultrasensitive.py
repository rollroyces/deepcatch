"""
CANCER-SEEK ultra-sensitive module smoke tests.

These tests guard against regression in the v2.3.0-port of `cancer-screening`
siblings. They are intentionally lightweight (no real-data binding); the
fast-path gate verifies that ``import src.ultrasensitive`` works and that
each module's primary classes construct + produce a non-trivial output.

See ``docs/CANCER_SEEK_ARCHITECTURE.md`` for the full module map.
"""

import pytest

try:
    import numpy as np
    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False


pytestmark = pytest.mark.ultra


def test_ultra_package_importable():
    """The src.ultrasensitive package itself imports cleanly."""
    from src.ultrasensitive import (
        UMICorrector,
        UMIFamily,
        UMIRead,
        DuplexConsensus,
        CNVAnalyzer,
        LowVAFVariantFilter,
        VariantCaller,
        VariantCall,
        MethylationProcessor,
        SpikeInSimulator,
        SpikeInConfig,
        run_lod_validation,
    )
    assert UMICorrector is not None
    assert CNVAnalyzer is not None
    assert LowVAFVariantFilter is not None
    assert MethylationProcessor is not None
    assert SpikeInSimulator is not None


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_umi_corrector_hamming_distance():
    """``UMICorrector.hamming_distance`` is the entry point for Hamming clustering."""
    from src.ultrasensitive.umi import UMICorrector

    c = UMICorrector()
    assert c.hamming_distance("ACGT", "ACGT") == 0
    assert c.hamming_distance("ACGT", "ACGA") == 1
    # "ACGT" vs "TCGA": position 1 (A/T) and position 4 (T/A) differ,
    # position 2 (C/C) and position 3 (G/G) match -> 2. The ported test
    # expected 4, which is the distance to "TGCA", not to "TCGA"; it never
    # ran because the file was named __init__.py and pytest does not
    # collect that.
    assert c.hamming_distance("ACGT", "TCGA") == 2
    assert c.hamming_distance("ACGT", "TGCA") == 4


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_cnv_analyzer_construction():
    """``CNVAnalyzer`` constructs with non-default parameters."""
    from src.ultrasensitive.cnv_analyzer import CNVAnalyzer

    a = CNVAnalyzer(bin_size=100_000, segmentation_alpha=1e-3)
    assert a.bin_size == 100_000
    assert a.segmentation_alpha == 1e-3


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_low_vaf_variant_filter_pvalue_floor():
    """Background-error p-value floor; binomial/Poisson boundary at 100."""
    from src.ultrasensitive.variant_calling import LowVAFVariantFilter

    f = LowVAFVariantFilter(background_error_rate=1e-7, binomial_pval_threshold=1e-6)
    p_small = f.compute_binomial_pvalue(alt_count=5, total_count=10, error_rate=1e-7)
    p_large = f.compute_binomial_pvalue(alt_count=5, total_count=1000, error_rate=1e-7)
    assert 0.0 <= p_small <= 1.0
    assert 0.0 <= p_large <= 1.0


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_methylation_beta_value_smoothing():
    """Beta-value computation honors the smoothing alpha."""
    from src.ultrasensitive.methylation import MethylationProcessor

    mp = MethylationProcessor(smoothing_constant=100.0)
    beta = mp.compute_beta_values([80], [20])  # ground truth = 0.8
    # With alpha=100 smoothing the result is (80+100)/(80+20+200) = 180/300 = 0.6
    assert abs(beta[0] - 0.6) < 1e-6


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_spike_in_simulator_runs(monkeypatch, capsys):
    """The simulator stays non-empty, depth-driven and honest about 0.001%.

    ``run_spike_in_experiment`` produces a non-empty summary, and the model
    behind it is the corrected one. The ported version drew mutant reads from
    the molecules physically present in a 100 bp window -- 50,000 genome
    equivalents put 0.0016 molecules in such a window -- so the Poisson mean
    was ~1e-8 and it detected nothing at any VAF, while the power analysis
    (computed genome-wide) reported power 1.0. The two columns of the same
    output row contradicted each other, and the "0.001% VAF confirmed" claim
    that rested on the simulator had no support. The corrected model samples
    ``depth`` reads at a target site, so the expected mutant count is
    ``depth * VAF`` and power rises with depth.
    """
    from src.ultrasensitive.spike_in_simulator import (
        SpikeInConfig, SpikeInSimulator,
    )

    cfg = SpikeInConfig(tumor_fraction=1e-3, genome_equivalents=50_000, n_samples=3)
    sim = SpikeInSimulator(cfg)
    summary, _ = sim.run_spike_in_experiment()
    assert len(summary) == 3
    assert "target_vaf" in summary.columns

    def power_at(depth: int, vaf: float = 1e-3) -> float:
        return SpikeInSimulator(SpikeInConfig(
            tumor_fraction=vaf,
            genome_equivalents=50_000,
            n_samples=5,
            sequencing_depth=depth,
        )).power_analysis()["single_sample_power"]

    # 1,000x is far too shallow for 0.1% VAF: 1 expected mutant read.
    assert power_at(1_000) < 0.2
    # 100,000x gives 100 expected mutant reads -- comfortable.
    assert power_at(100_000) > 0.9
    # Power is monotonically non-decreasing in depth.
    assert power_at(10_000) <= power_at(100_000) <= power_at(1_000_000)

    # And 0.001% VAF is NOT reachable at 100,000x, which is the honest
    # result. At 50,000 genome equivalents it is 0.5 mutant molecules in the
    # whole genome, and 100,000x yields one mutant read at a site -- below
    # the three-supporting-read calling threshold.
    deep = SpikeInSimulator(SpikeInConfig(
        tumor_fraction=1e-5,
        genome_equivalents=50_000,
        n_samples=10,
        sequencing_depth=100_000,
    ))
    counts = deep.compute_molecule_counts()
    power = deep.power_analysis()
    assert abs(counts["expected_mutant_molecules_genome_wide"] - 0.5) < 1e-9
    assert abs(counts["expected_mutant_reads"] - 1.0) < 1e-9
    assert power["single_sample_power"] < 0.5
    # The depth that would actually clear the threshold is reported, and it
    # is far above 100,000x.
    assert power["depth_for_80pct_power"] > 100_000

    # ``power_analysis()`` defaults to an allele frequency of 1.0 -- a mutation
    # clonal in the tumour -- but ``generate_sample`` multiplies the target VAF
    # by each hotspot's real frequency. The panel mean is the quantity that
    # matches what the simulator actually detects, so it is reported separately.
    afs = sim.hotspot_allele_frequencies()
    assert len(afs) == 15
    assert min(afs) == pytest.approx(0.02)
    assert max(afs) == pytest.approx(0.25)

    per_hotspot = [
        sim.power_analysis(allele_frequency=af)["single_sample_power"] for af in afs
    ]
    assert sim.mean_hotspot_power() == pytest.approx(sum(per_hotspot) / len(per_hotspot))

    # It is the mean of the per-hotspot powers, not the power of a hypothetical
    # hotspot at the mean allele frequency. At 0.1% VAF and 100,000x the two
    # differ by ~0.11, and only the first one matches the simulated detector.
    mean_af = sum(afs) / len(afs)
    power_at_mean_af = sim.power_analysis(allele_frequency=mean_af)["single_sample_power"]
    assert sim.mean_hotspot_power() < power_at_mean_af - 0.05

    # The depth that lifts the panel mean to 80% power is the smallest one that
    # does so, and it is deeper than the depth that would do it for that
    # hypothetical mean-frequency hotspot.
    d80_panel = sim.depth_for_mean_hotspot_power(0.80)
    assert d80_panel > sim.depth_for_power(0.80, allele_frequency=mean_af)
    assert sim.mean_hotspot_power(d80_panel) >= 0.80
    assert sim.mean_hotspot_power(d80_panel - 1) < 0.80

    # The fallback line of the CLI summary quotes one row of the ladder, and
    # it has to name the right end of it. It quotes the HIGHEST VAF -- the
    # cheapest one to detect -- and it printed it under the label "Lowest
    # VAF tested", which named the other end: at 1,000x depth the summary
    # read "Lowest VAF tested: 1.0e-02" while the ladder's lowest rung was
    # 1.0e-06. The lowest rung cannot be quoted at all, because its
    # depth_for_80pct_power is -1 when even a 50,000,000x depth cannot
    # reach it, and a depth of -1 is not something a reader can act on.
    import pandas as pd
    from src.ultrasensitive import spike_in_simulator as sis

    rows = pd.DataFrame([
        {"target_vaf": 1e-2, "detection_rate_mean": 0.10,
         "depth_for_80pct_power": 7_470, "lod_achieved": False},
        {"target_vaf": 1e-3, "detection_rate_mean": 0.00,
         "depth_for_80pct_power": 74_700, "lod_achieved": False},
        {"target_vaf": 1e-6, "detection_rate_mean": 0.00,
         "depth_for_80pct_power": -1, "lod_achieved": False},
    ])
    quoted = sis.fallback_vaf_row(rows)
    assert quoted["target_vaf"] == 1e-2
    assert quoted["depth_for_80pct_power"] > 0

    monkeypatch.setattr(sis, "run_lod_validation", lambda *a, **k: rows)
    assert sis.main(["--n-samples", "1"]) == 0
    printed = capsys.readouterr().out
    assert "Highest VAF tested: 1.0e-02" in printed
    assert "Lowest VAF tested" not in printed

    # The LOD is the lowest VAF that can be detected, and the ladder only
    # ever BRACKETS it: the LOD lies above the highest VAF that failed and
    # at or below the lowest VAF that reached the threshold. The summary
    # printed the highest achieved VAF instead -- the top of the ladder --
    # so at 1,000,000x depth, where 0.01, 0.001 and 0.0005 all reached
    # 100% and 0.0001 reached 89.0%, it reported an LOD of 1.0e-02 when the
    # truth lay between 1.0e-04 and 5.0e-04.
    bracketed = pd.DataFrame([
        {"target_vaf": 1e-2, "detection_rate_mean": 1.00, "lod_achieved": True},
        {"target_vaf": 1e-3, "detection_rate_mean": 1.00, "lod_achieved": True},
        {"target_vaf": 5e-4, "detection_rate_mean": 1.00, "lod_achieved": True},
        {"target_vaf": 1e-4, "detection_rate_mean": 0.89, "lod_achieved": False},
        {"target_vaf": 1e-5, "detection_rate_mean": 0.12, "lod_achieved": False},
    ])
    lower_row, upper_row = sis.lod_bracket(bracketed)
    assert upper_row["target_vaf"] == pytest.approx(5e-4)
    assert lower_row["target_vaf"] == pytest.approx(1e-4)
    assert upper_row["detection_rate_mean"] == pytest.approx(1.00)
    assert lower_row["detection_rate_mean"] == pytest.approx(0.89)

    monkeypatch.setattr(sis, "run_lod_validation", lambda *a, **k: bracketed)
    assert sis.main(["--n-samples", "1"]) == 0
    printed = capsys.readouterr().out
    assert "between 1.0e-04 and 5.0e-04" in printed
    assert "5.0e-04 reached 100.0%" in printed
    assert "the next VAF down, 1.0e-04, reached 89.0%" in printed
    # The top of the ladder is not the LOD and must not be reported as one.
    assert "LOD reached at this depth (>=95% of hotspots called): 1.0e-02" not in printed


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_run_lod_validation_smoke():
    """``run_lod_validation`` runs at a single VAF, and its columns agree.

    The observed detection rate and the modelled power must not diverge: the
    old model reported ``detection_rate_mean = 0.0`` next to
    ``single_sample_power = 1.0``, and the module's own entry point printed
    ``Confirmed LOD (>=95% detection): nan``. At a depth where the model says
    the mutation is comfortably detectable, the simulated detector has to
    find it.

    The power column is also computed at the hotspots' real allele
    frequencies, because that is what the simulation uses. The clonal default
    reported 0.997 next to a 13.7% detection rate at 0.01% VAF; the panel mean
    is 0.105, which is what 200 replicates measure.
    """
    from src.ultrasensitive.spike_in_simulator import (
        SpikeInConfig, SpikeInSimulator, run_lod_validation,
    )

    df = run_lod_validation([1e-3], n_samples=3)
    assert len(df) == 1
    assert "target_vaf" in df.columns
    assert "lod_achieved" in df.columns

    deep = run_lod_validation([1e-2], n_samples=10, sequencing_depth=100_000)
    row = deep.iloc[0]
    assert row["single_sample_power"] > 0.9
    assert row["detection_rate_mean"] > 0.9

    mid = run_lod_validation([1e-4], n_samples=200)
    row = mid.iloc[0]
    assert "mean_allele_frequency" in mid.columns
    assert row["mean_allele_frequency"] == pytest.approx(0.0953333, abs=1e-6)
    # The modelled power and the simulated detection rate are the same
    # quantity, so they agree to within Monte Carlo error (SE ~0.005 at 200
    # replicates) instead of contradicting each other.
    assert abs(row["single_sample_power"] - row["detection_rate_mean"]) < 0.02
    assert row["single_sample_power"] < 0.2
    # The read budget the row implies is the panel's, not the clonal one.
    assert row["expected_mutant_reads"] == pytest.approx(
        100_000 * 1e-4 * 0.0953333, rel=1e-6
    )

    # Each power-derived column is the simulator's panel-mean quantity.
    sim = SpikeInSimulator(SpikeInConfig(
        tumor_fraction=1e-4,
        genome_equivalents=50_000,
        n_samples=1,
        sequencing_depth=100_000,
    ))
    assert row["single_sample_power"] == pytest.approx(sim.mean_hotspot_power())
    assert row["depth_for_80pct_power"] == sim.depth_for_mean_hotspot_power(0.80)
    assert row["depth_for_95pct_power"] == sim.depth_for_mean_hotspot_power(0.95)
    assert row["depth_for_80pct_power"] > sim.depth_for_power(
        0.80, allele_frequency=row["mean_allele_frequency"]
    )


@pytest.mark.skipif(not HAS_NUMPY, reason="requires numpy")
def test_xgboost_has_dep_guard():
    """XGBoost classifier should raise a friendly ``ImportError`` without [ultra] extras."""
    from src.ultrasensitive.xgboost_classifier import XGBoostCancerClassifier

    # The module-level ``HAS_DEPS = False`` path is the no-xgboost build;
    # the .train() call should raise ImportError with our explanatory message.
    clf = XGBoostCancerClassifier()
    if not clf.__class__.__module__.endswith(".xgboost_classifier"):
        return  # pragma: no cover -- guards against pytest collection false-positive
    # We don't actually invoke train() here because it requires xgboost;
    # just confirm the class exists and its DEFAULT_PARAMS schema is sane.
    assert "n_estimators" in XGBoostCancerClassifier.DEFAULT_PARAMS
    assert "scale_pos_weight" in XGBoostCancerClassifier.DEFAULT_PARAMS
