from fractions import Fraction
from math import pi

import mpmath as mp
import pytest
from scipy.integrate import quad

from audit import gauge_factor, regulator_factor
from sm_flow import GUT, hypercharge_only, integrate_sm
from spectral import bonanno_continuum, fehre_fit, knorr_continuum, knorr_eta_pi_over_g


def test_fehre_fit_has_positive_cut_and_divergent_moment():
    assert fehre_fit(0) == pytest.approx(3.56)
    moment = 1 + quad(lambda w: w*fehre_fit(w)/pi, 0, 100)[0]
    assert moment == pytest.approx(305.08087346, rel=1e-8)


def test_knorr_exact_cut_matches_published_infrared_and_uv_checks():
    with mp.workdps(65):
        ir = knorr_continuum(mp.mpf("0.001"), mp.mpf(-1), mp.mpf("0.5"))
        assert float(ir) == pytest.approx(29/120, rel=1e-5)
        assert knorr_continuum(mp.mpf("0.5"), mp.mpf(2), mp.mpf("0.5")) < 0
    coeffs = knorr_eta_pi_over_g()
    assert sum(a*Fraction(1, 2)**i for i, a in enumerate(coeffs)) == Fraction(13, 12)


def test_bonanno_background_cancels_pole_weight():
    assert bonanno_continuum(2, background=True) < 0
    total = 1 + quad(lambda w: w*bonanno_continuum(w, background=True)/pi, 0, 1000,
                     points=[1, 2, 10], epsabs=1e-10)[0]
    assert abs(total) < 2e-8


def test_litim_and_exponential_share_sign_at_zero_lambda():
    for shape, expected in (("Litim", 1/6), ("exponential", 1/2)):
        assert regulator_factor(1, shape) == expected
        for amplitude in (.01, .1, 1, 10, 100):
            factor = regulator_factor(amplitude, shape)
            assert factor*gauge_factor(0)/pi > 0 > factor*gauge_factor(2)/pi


def test_sm_reference_reaches_published_planck_point():
    # Eq. (61) is rounded, and the App. B replay omits three-loop small Yukawa terms.
    point = integrate_sm(173.34, 125.15, 0.1184, 3, 2e-11)["at_planck"]
    assert point[:5] == pytest.approx([0.6154, 0.5055, 0.4873, 0.3825, -0.0143], abs=0.001)


def test_positive_fg_alone_does_not_guarantee_hypercharge_uv_safety():
    g_y = .61607 / GUT
    assert hypercharge_only(g_y, .00847)["log10_pole_GeV"] > 19
    assert hypercharge_only(g_y, .013)["uv_limit"] == 0
