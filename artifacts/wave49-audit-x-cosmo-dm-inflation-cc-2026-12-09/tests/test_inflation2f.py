"""Validation tests for the W49-XCOSMO independent inflation engine inflation2f.py (delegate D4).

Fast subset of ``python3 -I -B inflation2f.py --validate`` (whole file well under three minutes on one core).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import inflation2f as I  # noqa: E402

BENCH = I.W48_PRINTED
XI_H, XI_S = BENCH["xi_H"], BENCH["xi_S"]


def bench_couplings():
    c = BENCH["couplings_at_N55"]
    return I.Couplings.constant(c["lH"], c["lHS"], c["lS"])


def running_couplings(slope=0.05):
    t = np.linspace(math.log(1e8), I.LN_MP + 3.0, 120)
    return I.Couplings(t, 0.05 * (1.0 - 0.3 * slope * (t - 40.0)), 3e-4 * (1.0 + slope * (t - 40.0)),
                       5e-7 * (1.0 + slope * (t - 40.0) + 0.01 * (t - 40.0) ** 2))


@pytest.fixture(scope="module")
def bench_single():
    return I.single_field_valley(bench_couplings(), XI_S, N_list=(55,))


@pytest.fixture(scope="module")
def bench_two():
    return I.two_field(bench_couplings(), XI_H, XI_S, N_list=(55,))


# ---------------------------------------------------------------------------------------------- API pieces
def test_couplings_cubic_exact_and_clamped():
    t = np.linspace(10.0, 20.0, 15)
    f = lambda x: 1e-3 + 2e-4 * (x - 15.0) + 3e-5 * (x - 15.0) ** 2 - 4e-6 * (x - 15.0) ** 3
    c = I.Couplings(t[::-1], f(t[::-1]), 2.0 * f(t[::-1]), 3.0 * f(t[::-1]))
    for x in (10.3, 14.1, 19.9):
        v, d1, d2 = c.eval_d(x)
        assert v[0] == pytest.approx(f(x), rel=1e-12)
        assert v[2] == pytest.approx(3.0 * f(x), rel=1e-12)
        assert d1[1] == pytest.approx(2.0 * (2e-4 + 6e-5 * (x - 15.0) - 12e-6 * (x - 15.0) ** 2), rel=1e-10)
        assert d2[0] == pytest.approx(6e-5 - 24e-6 * (x - 15.0), rel=1e-9)
    lo, hi = c(5.0), c(25.0)
    assert lo[0] == pytest.approx(f(10.0)) and hi[2] == pytest.approx(3.0 * f(20.0))
    assert c.eval_d(25.0)[1] == (0.0, 0.0, 0.0)
    k = I.Couplings.constant(0.1, 0.2, 0.3)
    assert k(3.0) == (0.1, 0.2, 0.3) and k.swapped()(0.0) == (0.3, 0.2, 0.1)


def test_mu_of():
    assert I.mu_of(1.5, 4.0, "einstein") == pytest.approx(I.MP * 0.75)
    assert I.mu_of(1.5, 4.0, "jordan") == pytest.approx(I.MP * 1.5)
    with pytest.raises(ValueError):
        I.mu_of(1.0, 1.0, "frame")


@pytest.mark.parametrize("presc", ["einstein", "jordan"])
def test_potential_derivatives_with_running(presc):
    """Analytic U_I, U_IJ (running quartics through t(h, s)) against central finite differences."""
    m = I._TwoField(running_couplings(), 2.0, 30.0, presc)
    for h, s in ((0.07, 1.3), (0.4, 0.2), (0.0, 1.1)):
        U, Uh, Us, Uhh, Uhs, Uss = m.pot(h, s)
        d = 1e-5
        fh = lambda a, b: m.pot(a, b, second=False)
        assert Uh == pytest.approx((fh(h + d, s)[0] - fh(h - d, s)[0]) / (2 * d), rel=1e-6, abs=1e-12 * abs(U))
        assert Us == pytest.approx((fh(h, s + d)[0] - fh(h, s - d)[0]) / (2 * d), rel=1e-6)
        assert Uhh == pytest.approx((fh(h + d, s)[1] - fh(h - d, s)[1]) / (2 * d), rel=1e-5, abs=1e-9 * abs(U))
        assert Uss == pytest.approx((fh(h, s + d)[2] - fh(h, s - d)[2]) / (2 * d), rel=1e-5)
        assert Uhs == pytest.approx((fh(h, s + d)[1] - fh(h, s - d)[1]) / (2 * d), rel=1e-5, abs=1e-9 * abs(U))
    v = I._Valley(running_couplings(), 30.0, presc)
    for s in (0.3, 1.2):
        U, Us, Uss = v.pot(s)
        U2 = m.pot(0.0, s)
        assert (U, Us, Uss) == pytest.approx((U2[0], U2[2], U2[5]), rel=1e-12)
        d = 1e-5
        assert Uss == pytest.approx((v.pot(s + d)[1] - v.pot(s - d)[1]) / (2 * d), rel=1e-6)


def test_field_space_curvature_closed_form():
    """Closed-form Ricci scalar against R = 2 R_hshs / det G from finite-difference Christoffels."""
    m = I._TwoField(I.Couplings.constant(0.1, 0.0, 0.1), 1.7, 23.0, "einstein")

    def gam(h, s):
        g = m.geom(h, s, curvature=False)
        G = {("h", "h", "h"): g[7], ("h", "h", "s"): g[8], ("h", "s", "h"): g[8], ("h", "s", "s"): g[9],
             ("s", "h", "h"): g[10], ("s", "h", "s"): g[11], ("s", "s", "h"): g[11], ("s", "s", "s"): g[12]}
        return G, g
    for h, s in ((0.2, 0.9), (0.05, 0.3)):
        d = 1e-5
        G0, g0 = gam(h, s)
        dG = {"h": [gam(h + d, s)[0], gam(h - d, s)[0]], "s": [gam(h, s + d)[0], gam(h, s - d)[0]]}

        def dgam(a, b, c, wrt):
            return (dG[wrt][0][(a, b, c)] - dG[wrt][1][(a, b, c)]) / (2 * d)
        F = "hs"
        # R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{ce} Gam^e_{db} - Gam^a_{de} Gam^e_{cb}
        Riem = lambda a, b, c, dd: (dgam(a, dd, b, c) - dgam(a, c, b, dd)
                                    + sum(G0[(a, c, e)] * G0[(e, dd, b)] - G0[(a, dd, e)] * G0[(e, c, b)] for e in F))
        Ghh, Ghs = g0[0], g0[1]
        R_hshs = Ghh * Riem("h", "s", "h", "s") + Ghs * Riem("s", "s", "h", "s")
        assert 2.0 * R_hshs / g0[6] == pytest.approx(m.geom(h, s)[13], rel=1e-6)


# ---------------------------------------------------------------------------------------------- validation 1-3
def test_minimal_coupling_phi4():
    out = I.validation_test1()
    assert out["pass"], out


def test_large_xi_attractor():
    out = I.validation_test2()
    assert out["pass"], out


def test_ms_vs_stewart_lyth(bench_single):
    out = I.validation_test3(bench_single)
    assert out["pass"], out
    assert abs(out["rows"]["w48_benchmark_constant"]["dev_rel"]) < 2e-3


# ---------------------------------------------------------------------------------------------- validation 4
def test_two_field_valley_reproduces_single(bench_single, bench_two):
    a, b = bench_two["N"]["55"], bench_single["N"]["55"]
    assert bench_two["ok"] and bench_two["valley_relaxed"] is True
    assert abs(a["A_s_ms"] / b["A_s_ms"] - 1.0) < 1e-4
    assert abs(a["n_s_ms"] - b["n_s_ms"]) < 1e-5
    assert abs(a["r_ms"] / b["r_ms"] - 1.0) < 1e-4
    assert abs(a["A_s_sr"] / b["A_s_sr"] - 1.0) < 1e-8
    # heavy h direction: decoupled, isocurvature at the numerical floor
    assert a["m2_iso_over_H2"] > 1e5 and a["beta_iso"] < 1e-15


def test_two_field_higgs_direction():
    c = I.Couplings.constant(4.9e-4, 0.0, 5e-7)
    single = I.single_field_valley(c.swapped(), 1000.0, N_list=(55,))["N"]["55"]
    two = I.two_field(c, 1000.0, 0.0, alpha0=0.0, N_list=(55,))
    a = two["N"]["55"]
    assert two["ok"]
    assert abs(a["A_s_ms"] / single["A_s_ms"] - 1.0) < 1e-4
    assert abs(a["n_s_ms"] - single["n_s_ms"]) < 1e-5
    assert abs(a["r_ms"] / single["r_ms"] - 1.0) < 1e-4


# ---------------------------------------------------------------------------------------------- validation 5-6
def test_benchmark_constant_close_to_w48_targets(bench_single):
    """Diagnostic sanity only (not a pass/fail on W48): engine lands within the audit's ms tolerances."""
    b = bench_single["N"]["55"]
    w = BENCH["N55"]
    assert abs(b["A_s_ms"] / w["A_s_ms"] - 1.0) < 0.02
    assert abs(b["n_s_ms"] - w["n_s_ms"]) < 5e-4
    assert abs(b["r_ms"] / w["r_ms"] - 1.0) < 0.03


def test_tune_xi_single_conventions():
    c = bench_couplings()
    res = {conv: I.tune_xi_single(c, convention=conv) for conv in ("sr", "hf", "ms")}
    for conv, r in res.items():
        assert r["converged"] and abs(r["A_s"] / 2.10e-9 - 1.0) < 1e-6, (conv, r)
    assert res["sr"]["xi_S"] < res["hf"]["xi_S"] < res["ms"]["xi_S"]
    chk = I.single_field_valley(c, res["hf"]["xi_S"], N_list=(55,), ms=False)["N"]["55"]
    assert chk["A_s_hf"] == pytest.approx(2.10e-9, rel=1e-8)


def test_tune_xi_extremes():
    for lam, xi_lo, xi_hi in ((1e-9, 0.5, 5.0), (0.1, 1e4, 3e4)):
        r = I.tune_xi_single(I.Couplings.constant(0.0, 0.0, lam), convention="sr")
        assert r["converged"] and xi_lo < r["xi_S"] < xi_hi, r


def test_valley_offset_relaxes():
    res = I.two_field(bench_couplings(), XI_H, XI_S, alpha0=math.pi / 2 - 0.05, N_list=(55,), ms=False)
    assert res["ok"] and res["valley_relaxed"] is True
    b = res["N"]["55"]
    assert abs(b["h_over_s_star"]) < 1e-3
    est = 6.0 * BENCH["couplings_at_N55"]["lHS"] * XI_S / BENCH["couplings_at_N55"]["lS"] - 12.0 * XI_H
    assert b["m2_iso_over_H2"] == pytest.approx(est, rel=0.05)


# ---------------------------------------------------------------------------------------------- convergence
def test_tolerance_halving(bench_single, bench_two):
    saved = (I.BG_RTOL, I.BG_ATOL, I.MODE_RTOL, I.MODE_ATOL)
    try:
        I.BG_RTOL, I.BG_ATOL, I.MODE_RTOL, I.MODE_ATOL = (v / 2.0 for v in saved)
        s = I.single_field_valley(bench_couplings(), XI_S, N_list=(55,))["N"]["55"]
        t = I.two_field(bench_couplings(), XI_H, XI_S, N_list=(55,))["N"]["55"]
    finally:
        I.BG_RTOL, I.BG_ATOL, I.MODE_RTOL, I.MODE_ATOL = saved
    for new, old in ((s, bench_single["N"]["55"]), (t, bench_two["N"]["55"])):
        assert abs(new["A_s_ms"] / old["A_s_ms"] - 1.0) < 1e-4
        assert abs(new["n_s_ms"] - old["n_s_ms"]) < 1e-5


def test_x_start_doubling(bench_single):
    saved = I.X_START
    try:
        I.X_START = 2.0 * saved
        s = I.single_field_valley(bench_couplings(), XI_S, N_list=(55,))["N"]["55"]
    finally:
        I.X_START = saved
    b = bench_single["N"]["55"]
    assert abs(s["A_s_ms"] / b["A_s_ms"] - 1.0) < 1e-4 and abs(s["n_s_ms"] - b["n_s_ms"]) < 1e-5


# ---------------------------------------------------------------------------------------------- hygiene
def _banned():
    return bytes([111, 114, 120]).decode()


def test_source_hygiene_and_independence():
    src = (LANE / "inflation2f.py").read_text(encoding="utf-8")
    for txt in (src, Path(__file__).read_text(encoding="utf-8")):
        assert _banned() not in txt.lower()
        assert "/" + "Users/" not in txt and "/" + "home/" not in txt
    for lane in ("wave48_cosmo", "wave47_desert"):
        assert lane not in src
    assert "np.trapezoid" not in src


def test_validation_json_strict_if_present():
    path = LANE / "results" / "inflation2f_validation.json"
    if not path.exists():
        pytest.skip("validation json not generated yet")
    txt = path.read_text(encoding="utf-8")

    def bad(x):
        raise ValueError("non-finite constant %s" % x)
    obj = json.loads(txt, parse_constant=bad)
    assert txt == json.dumps(obj, allow_nan=False, sort_keys=True, indent=1) + "\n"
    assert _banned() not in txt.lower() and "/" + "Users/" not in txt
    assert obj["all_pass"] is True
