"""Tests for the middle-ray R_low slice (middle_rays_rlow.py). No skips; no target code is imported.

Pins are copied from the target's pinned results at commit d8fe83d7
(exploratory/wave25_XA1_ex2_beta_g2_cert/results/e2_allspin_certification.json: the rays[*] exact
strings and the t4_spotchecks rows). The full run writes middle_rays_rlow_results.json, which the
last test reads strictly.

Run: python3 -B -m pytest -p no:cacheprovider -W error -q test_middle_rays.py
"""
import json
import pathlib
import shutil
import sys
from fractions import Fraction as F

import mpmath as mp
import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import middle_rays_rlow as M  # noqa: E402

PINS = {
    "pi/2": {"c": ["46", "6313/100", "-31131/50", "36231/100"], "d": ["-1445", "7174", "-76803/7", "36571/7"],
             "mu0": "16703/84000", "mu1": "-1/4", "psi6": "-7507/2522520", "k1_spot": 0.9488452380952381},
    "5pi/8": {"c": ["47", "276/5", "-6051/10", "1756/5"], "d": ["-1449", "7193", "-384777/35", "365961/70"],
              "mu0": "283/1400", "mu1": "-699/2800", "psi6": "-1517/485100", "k1_spot": 0.9510714285714286},
    "3pi/4": {"c": ["77/2", "973/10", "-349/5", "-2539/10"], "d": ["674", "-3111", "31771/7", "-14860/7"],
              "mu0": "17987/8400", "mu1": "229/1260", "psi6": "-1609/420420", "k1_spot": 1.5960714285714286},
    "7pi/8": {"c": ["1629/100", "4487/100", "396/25", "-5173/100"], "d": ["689", "-3194", "874746/175", "-936563/350"],
              "mu0": "125221/84000", "mu1": "10351/42000", "psi6": "-92408/7882875", "k1_spot": 0.7513690476190477},
    "pi": {"c": ["109/10", "3031/100", "203/20", "-2576/75"], "d": ["506", "-2384", "130899/35", "-138487/70"],
           "mu0": "1", "mu1": "463/2800", "psi6": "-89891/12612600", "k1_spot": 0.5039285714285714},
}
MIDDLE = ["5pi/8", "3pi/4", "7pi/8"]
RESULTS = HERE / "middle_rays_rlow_results.json"
# Target spot rows (t4_spotchecks, region R_low, channel ig2, l = 4, x = 1): exact quadrature values.
K2_SPOT_L4_X1 = {
    "pi/2": 0.028653161918772933,
    "5pi/8": 0.029659486228856786,
    "3pi/4": 0.004116634241367746,
    "7pi/8": 0.0017960921345264592,
    "pi": 0.016946856261221752,
}


@pytest.fixture(scope="session", autouse=True)
def _teardown_bytecode():
    yield
    for p in HERE.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)


def _to_mp(q):
    return mp.mpf(q.numerator) / q.denominator


def _mp_int(P, x):
    """int_0^1 P(p) / (1 + x p^2) dp for a monomial list P with exact coefficients; x a Fraction or number."""
    pc = [_to_mp(c) for c in P]
    xm = _to_mp(x) if isinstance(x, F) else mp.mpf(x)
    return mp.quad(lambda p: sum(pc[i] * p ** i for i in range(len(pc))) / (1 + xm * p * p), [0, 1])


def _no_dup_no_nan(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError("duplicate key in results JSON")
    return dict(pairs)


def _reject_constant(name):
    raise ValueError("non-finite constant in results JSON: " + name)


def test_pinned_ray_data_matches_target_exactly():
    for name, pin in PINS.items():
        c, d = M.ray_weights(name)
        data = M.ray_data(name)
        assert [str(x) for x in c] == pin["c"], name
        assert [str(x) for x in d] == pin["d"], name
        assert str(data["mu0"]) == pin["mu0"], name
        assert str(data["mu1"]) == pin["mu1"], name
        assert str(data["psi6"]) == pin["psi6"], name


def test_sum_rules_hold_exactly():
    for name in PINS:
        data = M.ray_data(name)
        assert data["mu1"] == M.moment(data["phi_0"], 2), name
        assert M.moment(data["phi_0"], 4) == 0, name
        assert data["mu0"] > 0 and data["psi6"] < 0, name


def test_k1_at_l2_matches_target_spot_rows_on_all_rays():
    # q0 vanishes identically at l = 2 (L y^2 (1-y) + y (P_2(y) - 1) = 0 with L = 6), so K1_2(x) = mu0 - 6 mu1 x.
    for name, pin in PINS.items():
        data = M.ray_data(name)
        coeffs = M.k1_coeffs(2, [M.moment(data["phi_g"], 2 * k) for k in range(5)],
                             [M.moment(data["phi_0"], 2 * k) for k in range(5)])  # needs l + 3 moments
        assert coeffs == [data["mu0"], -6 * data["mu1"]], name
        k1_half = data["mu0"] - 6 * data["mu1"] * F(1, 2)
        assert abs(float(k1_half) - pin["k1_spot"]) < 1e-15, name


def test_k1_polynomial_matches_direct_quadrature_at_l10():
    mp.mp.dps = 60
    name, l, x = "5pi/8", 10, F(1, 2)
    data = M.ray_data(name)
    Kn = l + 3
    mu = [M.moment(data["phi_g"], 2 * k) for k in range(Kn)]
    psi = [M.moment(data["phi_0"], 2 * k) for k in range(Kn)]
    coeffs = M.k1_coeffs(l, mu, psi)
    xm = _to_mp(x)
    poly = sum(_to_mp(c) * xm ** k for k, c in enumerate(coeffs))
    P = [_to_mp(c) for c in M.legendre_y(l)]
    L = l * (l + 1)
    pg = [_to_mp(c) for c in data["phi_g"]]
    p0 = [_to_mp(c) for c in data["phi_0"]]

    def ev(cs, t):
        acc = mp.mpf(0)
        for c in reversed(cs):
            acc = acc * t + c
        return acc

    def integrand(p):
        y = p * p * xm
        Py = ev(P, y)
        qg = (Py - y) / (1 - y)
        q0 = (L * y * y * (1 - y) + y * (Py - 1)) / (1 - y) ** 2
        return ev(pg, p) * qg - ev(p0, p) * q0

    direct = mp.quad(integrand, [0, 1])
    assert abs(direct - poly) < mp.mpf("1e-40")


def test_k2_representation_matches_target_spot_rows_on_all_rays():
    mp.mp.dps = 50
    l, x = 4, mp.mpf(1)
    for name, target in K2_SPOT_L4_X1.items():
        data = M.ray_data(name)
        mu = [M.moment(data["phi_g"], 2 * k) for k in range(l + 3)]
        psi = [M.moment(data["phi_0"], 2 * k) for k in range(l + 3)]
        Pq = M.k2_poly_part(l, mu, psi, M.jacobi_closed(l))
        poly = sum(_to_mp(c) * x ** k for k, c in enumerate(Pq))
        PA, PB = M.kernel_polys(data["phi_g"], data["phi_0"])
        val = poly + x * x * _mp_int(PA, x) + l * (l + 1) * x ** 3 * _mp_int(PB, x)
        assert abs(float(val) - target) < 1e-15, name


def test_shift_to_upper_half_is_exact():
    low = [F(3), F(-5, 2), F(7, 3), F(-1, 11), F(2, 9)]
    q = M.shift_to_upper_half(low)
    for t in (F(0), F(1, 3), F(1), F(-2, 5)):
        x = (1 + t) / 2
        assert sum(c * t ** k for k, c in enumerate(q)) == sum(c * x ** k for k, c in enumerate(low)), t


def test_k2_lower_polynomial_within_remainder_bound_and_positive_on_unit_interval():
    mp.mp.dps = 160
    name, K = "7pi/8", M.K_TAIL
    data = M.ray_data(name)
    n_terms = 200 + 9                                  # moments for l up to 200
    mu = [M.moment(data["phi_g"], 2 * k) for k in range(n_terms)]
    psi = [M.moment(data["phi_0"], 2 * k) for k in range(n_terms)]
    PA, PB = M.kernel_polys(data["phi_g"], data["phi_0"])
    a = [sum((PA[i] / (i + 2 * j + 1) for i in range(len(PA))), F(0)) for j in range(K)]
    b = [sum((PB[i] / (i + 2 * j + 1) for i in range(len(PB))), F(0)) for j in range(K)]
    MA, MB = M.tail_bounds(data["c"], data["d"], K)
    samples = [F(1, 20), F(1, 2), F(3, 4), F(1)]
    FA = {x: _mp_int(PA, x) for x in samples}
    FB = {x: _mp_int(PB, x) for x in samples}
    slack = mp.mpf("1e-100")
    for l in (2, 23, 200):
        L = l * (l + 1)
        Pq = M.k2_poly_part(l, mu, psi, M.jacobi_closed(l))
        low = M.k2_lower_poly(l, Pq, a, b, MA, MB, K)
        for x in samples:
            xm = _to_mp(x)
            # Sum the polynomials exactly. At l = 200 and x = 1/2 the largest term of P_l(x) is about 1e105, so
            # float summation at 160 digits leaves an error near 1e-56, above the remainder (about 1e-62).
            low_mp = _to_mp(sum((c * x ** k for k, c in enumerate(low)), F(0)))
            poly = _to_mp(sum((c * x ** k for k, c in enumerate(Pq)), F(0)))
            k2 = poly + xm ** 2 * FA[x] + L * xm ** 3 * FB[x]
            bound = xm ** (K + 2) * (_to_mp(MA) + L * _to_mp(MB))
            gap = k2 - low_mp                          # K2 - Low lies in [0, 2 * bound] on [0, 1]
            assert -slack <= gap <= 2 * bound + slack, (l, x)
            assert low_mp > 0, (l, x)


def test_k1_and_k2_small_l_recertified_fresh():
    for name in MIDDLE:
        res = M.certify_ray(name, lmax=12)
        assert M.count(res["K1"]) == (7, 7), name
        assert M.count(res["K2_low_half"]) == (11, 11), name
        assert M.count(res["K2_low_upper_half"]) == (11, 11), name


def test_jacobi_closed_form_matches_target_recurrence():
    table = M.jacobi_target_recurrence(60)
    for l in range(2, 61):
        assert M.jacobi_closed(l) == table[l], l


def test_results_file_is_complete_strict_and_consistent_with_code():
    assert RESULTS.exists(), "run middle_rays_rlow.py first"
    text = RESULTS.read_text(encoding="utf-8")
    data = json.loads(text, object_pairs_hook=_no_dup_no_nan, parse_constant=_reject_constant)
    assert "K2_l > 0 on [0,1]" in data["scope"]
    assert set(data["rays"]) == set(PINS)
    k1_keys = {"0"} | {str(l) for l in range(2, 201, 2)}
    k2_keys = {str(l) for l in range(2, 201)}
    for name, rec in data["rays"].items():
        assert set(rec["K1"]) == k1_keys, name
        assert set(rec["K2_low_half"]) == k2_keys and set(rec["K2_low_upper_half"]) == k2_keys, name
        assert rec["K1_total"] == 101 and rec["K1_certified"] == 101, name
        assert rec["K2_low_half_total"] == 199 and rec["K2_low_half_certified"] == 199, name
        assert rec["K2_low_upper_half_total"] == 199 and rec["K2_low_upper_half_certified"] == 199, name
        for key in ("K1", "K2_low_half", "K2_low_upper_half"):
            assert all(v["verdict"] == "CERTIFIED" for v in rec[key].values()), (name, key)
        assert rec["mu0"] == PINS[name]["mu0"] and rec["mu1"] == PINS[name]["mu1"], name
        assert rec["psi6"] == PINS[name]["psi6"], name
        assert rec["c"] == PINS[name]["c"] and rec["d"] == PINS[name]["d"], name
        MA, MB = M.tail_bounds([F(x) for x in rec["c"]], [F(x) for x in rec["d"]], M.K_TAIL)
        assert rec["tail_MA"] == str(MA) and rec["tail_MB"] == str(MB), name
