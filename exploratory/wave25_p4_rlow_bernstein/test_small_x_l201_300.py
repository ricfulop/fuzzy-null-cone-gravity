"""Tests for the small-x slice l = 201..300 on [0, 1/10] (small_x_l201_300.py, cipher #4893). No skips; no target code is imported.

The results file is pinned by sha256 and read strictly (no NaN or Infinity, no duplicate keys). Spot checks rebuild
certificates from the lane's exact code and compare verdict, depth, pieces and degree with the stored entries. The
remainder check compares the lower polynomial with direct quadrature at 300 digits for l = 201 and l = 300 at x = 1/10.

Run: python3 -B -m pytest -p no:cacheprovider -W error -q test_small_x_l201_300.py
"""
import hashlib
import json
import math
import pathlib
import shutil
import sys
from fractions import Fraction as F

import mpmath as mp
import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import middle_rays_rlow as M  # noqa: E402
import p4_core as core  # noqa: E402
import small_x_l201_300 as S  # noqa: E402  (importing it widens core._BINOM to degree 320)

RESULTS = HERE / "small_x_l201_300_results.json"
RESULTS_SHA256 = "bcdc6a2cfc05355914edf6645c019787dbc0530319c1cfbc5080a373f5e63e26"
RAYS = ["5pi/8", "3pi/4", "7pi/8", "pi/2", "pi"]
K1_KEYS = {str(l) for l in range(202, 301, 2)}
K2_KEYS = {str(l) for l in range(201, 301)}
SPOT = [("3pi/4", "K2_low", 201), ("3pi/4", "K2_low", 300), ("3pi/4", "K1", 202),
        ("pi", "K1", 300), ("pi/2", "K2_low", 250)]
_CTX = {}


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)


def _no_dup_no_nan(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError("duplicate key in results JSON")
    return dict(pairs)


def _reject_constant(name):
    raise ValueError("non-finite constant in results JSON: " + name)


def _ctx(name):
    if name not in _CTX:
        _CTX[name] = S.ray_context(name)
    return _CTX[name]


def _to_mp(q):
    return mp.mpf(q.numerator) / q.denominator


def _horner_exact(coeffs, x):
    acc = F(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def _mp_int(P, x):
    """int_0^1 P(p) / (1 + x p^2) dp for an exact monomial list P and exact x; the caller sets the precision."""
    pc = [_to_mp(c) for c in P]
    xm = _to_mp(x)

    def integrand(p):
        acc = mp.mpf(0)
        for c in reversed(pc):
            acc = acc * p + c
        return acc / (1 + xm * p * p)

    return mp.quad(integrand, [0, 1])


@pytest.fixture(scope="module")
def results():
    raw = RESULTS.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == RESULTS_SHA256
    text = raw.decode("utf-8")
    return json.loads(text, object_pairs_hook=_no_dup_no_nan, parse_constant=_reject_constant)


def test_results_file_is_pinned_strict_and_has_no_duplicate_keys(results):
    assert set(results) == {"scope", "target_commit", "x_top", "l_range", "K_tail", "rays", "counts"}


def test_scope_and_pins_are_as_declared(results):
    assert results["target_commit"] == "d8fe83d7"
    assert results["x_top"] == "1/10"
    assert results["l_range"] == [201, 300]
    assert results["K_tail"] == M.K_TAIL == 200
    assert "[0, 1/10]" in results["scope"] and "201" in results["scope"] and "300" in results["scope"]
    assert set(results["rays"]) == set(RAYS)
    assert set(results["counts"]) == set(RAYS)


def test_every_entry_is_certified_and_counts_are_full(results):
    for name in RAYS:
        rec = results["rays"][name]
        assert set(rec["K1"]) == K1_KEYS, name
        assert set(rec["K2_low"]) == K2_KEYS, name
        for kind in ("K1", "K2_low"):
            for key, entry in rec[kind].items():
                assert set(entry) == {"verdict", "depth", "pieces", "degree"}, (name, kind, key)
                assert entry["verdict"] == "CERTIFIED", (name, kind, key)
                assert 0 <= entry["depth"] <= M.MAX_DEPTH, (name, kind, key)
        assert results["counts"][name] == {"K1": [50, 50], "K2_low": [100, 100]}, name


def test_tail_bounds_and_roles_match_the_lane(results):
    for name in RAYS:
        data = M.ray_data(name)
        MA, MB = M.tail_bounds(data["c"], data["d"], M.K_TAIL)
        rec = results["rays"][name]
        assert rec["MA"] == str(MA) and rec["MB"] == str(MB), name
        assert rec["role"] == M.RAYS[name]["role"], name


@pytest.mark.parametrize("name, kind, l", SPOT)
def test_spot_certificates_rebuilt_from_code_match_stored_entries(results, name, kind, l):
    ctx = _ctx(name)
    coeffs = S.k2_low(ctx, l) if kind == "K2_low" else S.k1_poly(ctx, l)
    fresh = S.certify_small_x(coeffs)
    assert fresh == results["rays"][name][kind][str(l)], (name, kind, l)


@pytest.mark.parametrize("name", RAYS)
def test_certified_polynomials_are_positive_at_sample_points(name):
    ctx = _ctx(name)
    xs = [F(0), F(1, 100), F(1, 20), F(1, 10)]
    for l in (201, 300):
        low = S.k2_low(ctx, l)
        for x in xs:
            assert _horner_exact(low, x) > 0, (name, "K2_low", l, x)
    for l in (202, 300):
        k1 = S.k1_poly(ctx, l)
        for x in xs:
            assert _horner_exact(k1, x) > 0, (name, "K1", l, x)


@pytest.mark.parametrize("name, l", [("3pi/4", 201), ("pi", 300)])
def test_lower_polynomial_matches_direct_quadrature_within_the_remainder_at_one_tenth(name, l):
    # K2_l = P_l + x^2 F_A + l(l+1) x^3 F_B, and Low_l = P_l + (alternating terms) - (M_A + l(l+1) M_B) x^202.
    # The exact difference K2_l - Low_l lies in [0, 2 * bound] with bound = x^202 (M_A + l(l+1) M_B).
    x = F(1, 10)
    with mp.workdps(300):
        ctx = _ctx(name)
        data = ctx["data"]
        K = M.K_TAIL
        Pq = M.k2_poly_part(l, ctx["mu"], ctx["psi"], M.jacobi_closed(l))
        low = M.k2_lower_poly(l, Pq, ctx["a"], ctx["b"], ctx["MA"], ctx["MB"], K)
        xm = _to_mp(x)
        poly_mp = _to_mp(sum((c * x ** k for k, c in enumerate(Pq)), F(0)))
        low_mp = _to_mp(sum((c * x ** k for k, c in enumerate(low)), F(0)))
        PA, PB = M.kernel_polys(data["phi_g"], data["phi_0"])
        L = l * (l + 1)
        k2 = poly_mp + xm ** 2 * _mp_int(PA, x) + L * xm ** 3 * _mp_int(PB, x)
        bound = xm ** (K + 2) * (_to_mp(ctx["MA"]) + L * _to_mp(ctx["MB"]))
        slack = mp.mpf("1e-260")
        gap = k2 - low_mp
        assert -slack <= gap <= 2 * bound + slack, (name, l)
        assert low_mp > 0, (name, l)


def test_widened_binomial_table_is_exact_at_the_degrees_used():
    assert len(core._BINOM) == 321
    assert core._BINOM[299][150] == math.comb(299, 150)
    assert core._BINOM[320][160] == math.comb(320, 160)


def test_scaling_maps_the_unit_interval_onto_the_small_x_range():
    coeffs = [F(3), F(-5, 2), F(7, 3), F(1, 11)]
    q = S.scaled_on_t(coeffs)
    for t in (F(0), F(1, 3), F(1)):
        assert _horner_exact(q, t) == _horner_exact(coeffs, S.X_TOP * t), t


# Direct check at l > 200 (cipher #4893 slice, D28). The target's own kernel integrands are copied by hand from its
# _direct_quad_K (no target code is imported). A control that shifts l(l+1) by 2 must be visible.
def _poly_mp(coeffs_mp, p):
    acc = mp.mpf(0)
    for c in reversed(coeffs_mp):
        acc = acc * p + c
    return acc


def _mp_phi(ctx):
    return [_to_mp(c) for c in ctx["data"]["phi_g"]], [_to_mp(c) for c in ctx["data"]["phi_0"]]


def _k2_lane(ctx, l, x, extra=0):
    """The lane's K2_l(x) = P_l(x) + x^2 F_A + l(l+1) x^3 F_B at the caller's precision; extra shifts l(l+1)."""
    Pq = M.k2_poly_part(l, ctx["mu"], ctx["psi"], M.jacobi_closed(l))
    PA, PB = M.kernel_polys(ctx["data"]["phi_g"], ctx["data"]["phi_0"])
    xm = _to_mp(x)
    L = l * (l + 1) + extra
    return _to_mp(_horner_exact(Pq, x)) + xm ** 2 * _mp_int(PA, x) + L * xm ** 3 * _mp_int(PB, x)


def _ig2_target(phig, phi0, l, x, extra=0):
    """The target's Ig2 - I02 integrand (its _direct_quad_K, branch s_idx != 1), integrated over p in [0, 1]."""
    L = l * (l + 1) + extra
    xm = _to_mp(x)

    def integrand(p):
        y = xm * p * p
        J = mp.jacobi(l - 2, 0, 4, 1 - 2 * y)
        ig2 = J + y / (1 + y)
        i02 = -(L * y * y) / (1 + y) + y * (1 + 7 * y - (1 + y) * J) / (1 + y)
        return _poly_mp(phig, p) * ig2 - _poly_mp(phi0, p) * i02

    return mp.quad(integrand, [0, 1])


def _ig1_target(phig, phi0, l, x, extra=0):
    """The target's Ig1 - I01 integrand (its _direct_quad_K, branch s_idx == 1), integrated over p in [0, 1]."""
    L = l * (l + 1) + extra
    xm = _to_mp(x)

    def integrand(p):
        y = xm * p * p
        Pl = mp.legendre(l, 1 - 2 * y)
        ig1 = (Pl - y) / (1 - y)
        i01 = (L * y * y) / (1 - y) - y * (1 - Pl) / ((1 - y) ** 2)
        return _poly_mp(phig, p) * ig1 - _poly_mp(phi0, p) * i01

    return mp.quad(integrand, [0, 1])


def test_closed_jacobi_matches_the_target_recurrence_for_large_l():
    table = M.jacobi_target_recurrence(300)
    assert [l for l in range(201, 301) if M.jacobi_closed(l) != table[l]] == []


def test_k2_decomposition_matches_the_target_ig2_integrand_for_large_l():
    x = F(1, 10)
    with mp.workdps(150):
        for name in ("3pi/4", "pi"):
            ctx = _ctx(name)
            phig, phi0 = _mp_phi(ctx)
            for l in (201, 250, 300):
                direct = _ig2_target(phig, phi0, l, x)
                assert abs(_k2_lane(ctx, l, x) - direct) <= mp.mpf("1e-100"), (name, l)
                if l == 201:
                    assert abs(_k2_lane(ctx, l, x, extra=2) - direct) > mp.mpf("1e-10"), name


def test_k1_polynomial_matches_the_target_ig1_integrand_for_large_even_l():
    with mp.workdps(150):
        for name in ("3pi/4", "pi"):
            ctx = _ctx(name)
            phig, phi0 = _mp_phi(ctx)
            for l in (202, 300):
                for x in (F(1, 10), F(1, 2)):
                    lane = _to_mp(_horner_exact(S.k1_poly(ctx, l), x))
                    assert abs(lane - _ig1_target(phig, phi0, l, x)) <= mp.mpf("1e-100"), (name, l, x)
            control = _to_mp(_horner_exact(S.k1_poly(ctx, 202), F(1, 10))) - _ig1_target(
                phig, phi0, 202, F(1, 10), extra=2)
            assert abs(control) > mp.mpf("1e-10"), name
