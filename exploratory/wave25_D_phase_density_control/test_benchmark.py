import math
import random

import pytest

from benchmark import PhaseControl, piecewise_phase, quadrature_slope, quartic_phase, tilted_samples


def test_constant_density_fourier_normalization():
    # The denominator is the interval length. The moment is negative here.
    cutoff = 4.0
    width = cutoff / 10
    assert piecewise_phase([0.0] * 10, width) == pytest.approx(math.sin(cutoff) / cutoff,
                                                               abs=1e-14)


def test_linear_log_density_against_closed_form():
    width = 0.2
    rate = -0.7
    cutoff = 6
    numerator = (-rate + math.exp(rate * cutoff)
                 * (rate * math.cos(cutoff) + math.sin(cutoff))) / (1 + rate**2)
    expected = numerator / (math.expm1(rate * cutoff) / rate)
    assert piecewise_phase([rate * width] * 30, width) == pytest.approx(expected, abs=1e-13)


def test_gaussian_slope_and_smoothed_phase():
    control = PhaseControl("test", 3.0, 0.0)
    width = 0.25
    centers = [(index + 0.5) * width for index in range(56)]
    slopes = [quadrature_slope(control, center, width) for center in centers]
    assert slopes == pytest.approx([-width * center / control.variance for center in centers],
                                   abs=3e-10)
    assert quartic_phase(slopes, width) == pytest.approx(control.truth, abs=1e-9)


def test_restricted_sampler_cancels_gaussian_tilt():
    rng = random.Random(19)
    control = PhaseControl("test", 3.0, 0.0)
    center, width = 5.0, 0.75
    slope = -width * center / control.variance
    samples, proposals = tilted_samples(control, center, width, slope, 8000, rng)
    assert all(-0.5 <= value <= 0.5 for value in samples)
    assert abs(math.fsum(samples) / len(samples)) < 0.015
    assert proposals > len(samples)


def test_tilted_tail_window_has_efficient_rejection_bound():
    control = PhaseControl("tail", 1.25, 0.0)
    center, width = 8.65, 0.5
    slope = -width * center / control.variance
    samples, proposals = tilted_samples(control, center, width, slope, 1000, random.Random(31))
    assert len(samples) == 1000
    assert proposals < 1100


@pytest.mark.parametrize("slope", [-2.5, 0.0, 2.5])
def test_mixture_envelope_dominates_tilted_density(slope):
    control = PhaseControl("mixture", 8.0, 2.3)
    center, width = 6.0, 0.5
    bound = control.tilted_envelope(center, width, slope)
    for index in range(101):
        u = index / 100 - 0.5
        assert control.density(center + width * u) * math.exp(-slope * u) <= bound
