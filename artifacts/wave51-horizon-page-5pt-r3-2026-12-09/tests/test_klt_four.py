"""Fast regressions for the KLT four-point residue blocks (klt_four.py)."""
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import klt_four as K  # noqa: E402
import verdict as V  # noqa: E402

D = V.DESIGN["h2"]


def beta(a, b):
    return Fraction(math.factorial(a) * math.factorial(b), math.factorial(a + b + 1))


def test_legacy_determinant_is_minus_one_ninetieth():
    # R2's hand integrals over x in [0, 1] ...
    g = 7 * (beta(0, 6) - 6 * beta(1, 6))
    f = 7 * sum(c * (beta(j, 5) + Fraction(3, 2) * beta(j + 1, 3)) for j, c in enumerate((1, -10, 15)))
    off = 7 * (2 * beta(1, 5) - 6 * beta(2, 5))
    assert g * f - Fraction(5, 2) * off ** 2 == Fraction(-1, 90)
    # ... and the general exact projector applied to the legacy ansatz: R_ik = sqrt(f_i f_k) r_ik
    st, blk = K.legacy_exact_block(1, 3)
    assert st == ["gg", "pp"]
    f = [math.isqrt(blk[i][i][0]) for i in range(2)]
    assert all(f[i] ** 2 == blk[i][i][0] for i in range(2)) and blk[0][1][0] == f[0] * f[1]
    r = [[blk[i][k][1] for k in range(2)] for i in range(2)]
    assert f[0] * f[1] * (r[0][0] * r[1][1] - r[0][1] * r[1][0]) == Fraction(-1, 90)
    assert K.legacy_section()[0]["det_n1_J3"] == [-1, 90]


def test_klt_level_one_spin_three_block():
    st, d2, q = K.exact_block(1, 3)
    assert st == ("gg", "pp")
    g, f = d2[0] * q[0][0], d2[1] * q[1][1]
    off2 = d2[0] * d2[1] * q[0][1] ** 2
    assert (g, f, off2) == (Fraction(1, 4), Fraction(1, 8), Fraction(5, 288))
    assert g * f - off2 == Fraction(1, 72)
    assert (q[0][0] * q[1][1] - q[0][1] ** 2) * d2[0] * d2[1] == Fraction(1, 72)


def test_kernel_reproduces_hinted_angular_structure():
    raw, eta, eff = K.kernel()
    assert eta == -1
    for a in K.STATES:
        for c in K.STATES:
            assert abs(raw[a, c]["K"]) == 1
            assert (raw[a, c]["p"], raw[a, c]["q"]) == K.hint_exponents(a, c)
    order = {s: i for i, s in enumerate(K.STATES)}
    # In the (l_a >= l_c) orientation every effective coupling is +1: legacy differs only by (gg,pp) sign
    assert all(eff[a, c] == 1 for a in K.STATES for c in K.STATES if order[a] <= order[c])
    assert all(eff[a, a] == 1 for a in K.STATES)  # universal forward limit +s^2/(-t)


@pytest.mark.parametrize("n", K.LEVELS)
def test_every_fixed_block_is_exactly_psd(n):
    for j in range(1, 2 * n + 5):
        st, d2, q = K.exact_block(n, j)
        assert list(st) == V.states_for(j)
        assert all(q[i][k] == q[k][i] for i in range(len(st)) for k in range(len(st)))
        assert all(m >= 0 for m in K.principal_minors([list(r) for r in q]))
        if j > 2 * n + 2:
            assert all(v == 0 for r in q for v in r)
        elif j == 2 * n + 2:
            assert K.exact_rank(q) == 1
    assert K.schur_certificate(n)["certified"]


def test_hermiticity_of_the_angular_amplitudes():
    """M(c->a)(theta) = (-1)^(l_a - l_c) M(a->c)(theta) for the rotation-covariant basis."""
    with mp.workdps(30):
        for theta in (mp.mpf("0.6"), mp.mpf("2.2")):
            for a in K.STATES:
                for c in K.STATES:
                    la, ra = K.numeric_factors(a, c, theta)
                    lc, rc = K.numeric_factors(c, a, theta)
                    forward, backward = -la * ra, -lc * rc
                    assert abs(backward - (-1) ** (K.LAM[a] - K.LAM[c]) * forward) < mp.mpf(10) ** -25 * abs(forward)


def test_residue_formula_against_numeric_contour():
    with mp.workdps(30):
        r = mp.mpf("0.25")
        count = 0
        for n in (1, 3, 5):
            for a, c in (("hh", "hh"), ("gg", "pp"), ("pp", "hh"), ("hh", "gg")):
                theta = mp.mpf("1.1")
                left, right = K.numeric_factors(a, c, theta)
                acc = sum(K.m4_open_product(n + r * mp.expjpi(2 * mp.mpf(k) / 48), theta, left, right)
                          * r * mp.expjpi(2 * mp.mpf(k) / 48) for k in range(48)) / 48
                target = K.analytic_residue(a, c, n, theta)
                assert abs(acc - target) <= 1e-12 * abs(target)
                count += 1
        assert count >= 10
    ids = K.vs_identity_checks()
    assert ids["klt_vs"] < 1e-25 and ids["spinor_vs_exact"] < 1e-25


def test_hinted_virasoro_shapiro_residue():
    with mp.workdps(30):
        for n in (1, 2, 4):
            for t in (mp.mpf("-0.17"), mp.mpf("-0.61")):
                f = lambda s: (mp.gamma(1 - s) * mp.gamma(1 - t) * mp.gamma(1 + s + t) * mp.rgamma(1 + s)
                               * mp.rgamma(1 + t) * mp.rgamma(1 - s - t) / (s * t * (-s - t)))
                # fixed t: the massless u-pole sits at s = -t, so keep the radius well inside it
                pts = [n + mp.mpf("0.15") * mp.expjpi(2 * mp.mpf(k) / 96) for k in range(96)]
                res = sum(f(p) * (p - n) for p in pts) / 96
                target = -mp.fprod((a + t) ** 2 for a in range(1, n)) / (n * mp.factorial(n - 1) * mp.factorial(n))
                assert abs(res - target) < 1e-20 * abs(target)


def test_factorization_cross_check():
    worst = 0.0
    with mp.workdps(40):
        for n in (1, 2, 3):
            for j in range(1, 2 * n + 5):
                st, fac = K.factorized_block(n, j)
                _, d2, q = K.exact_block(n, j)
                for i in range(len(st)):
                    for k in range(len(st)):
                        direct = mp.sqrt(K.mpq(d2[i] * d2[k])) * K.mpq(q[i][k])
                        worst = max(worst, float(abs(fac[i, k] - direct)))
    assert worst < 1e-30


def test_wigner_conventions_agree():
    from partial_waves import wigner  # copied R2 module (legacy d^j_{m p} with x = sin^2(theta/2))
    with mp.workdps(30):
        for j, m1, m2 in ((3, 2, 1), (5, 4, 1), (6, 4, 2), (4, 1, 1), (7, 1, 4), (2, 0, 2)):
            big_f, terms = K.wigner_terms(j, m1, m2)
            for z in (mp.mpf("-0.7"), mp.mpf("0.1"), mp.mpf("0.85")):
                c, g = mp.sqrt((1 + z) / 2), mp.sqrt((1 - z) / 2)
                exact = mp.sqrt(big_f) * sum(K.mpq(v) * c ** a * g ** b for v, a, b in terms)
                assert abs(exact - K.wigner_jacobi(j, m1, m2, z)) < 1e-25
                if m1 >= m2 >= 0:
                    legacy = wigner(j, m1, m2, np.array([float(g * g)]))[0]
                    assert abs(float(exact) - legacy) < 1e-12


def test_smeared_weights_from_deformed_contour():
    """(1/pi) Im of the tension-smeared Virasoro-Shapiro factor equals sum_n w_n(s) (-Res_n) / (K P)."""
    s, x = 2.25, mp.mpf("0.3")
    with mp.workdps(30):
        nodes = K.tension_contour(s, 5, mp.mpf("0.15"), 30)
        direct = K.density_factor(nodes, x) * K.mpq(Fraction("2.25")) / (x * (1 - x))
        total = mp.mpf(0)
        for n in K.smear_levels(s):
            total += K.weight(s, n, 30) * n ** 4 * sum(K.mpq(v) * x ** e for e, v in enumerate(K.common(n)))
        assert abs(direct - total) < 1e-18 * abs(total)


def fast_four():
    fixed = [{"n": n, "blocks": K.fixed_level(n)[0]} for n in K.LEVELS]
    smeared = []
    for s in K.SMEARED_S:
        levels = K.smear_levels(s)
        top = 2 * levels[-1] + 2
        smeared.append({"s": s, "levels": levels, "blocks": [
            {"J": j, "states": V.states_for(j), "matrix": [[float(v) for v in r] for r in K.smeared_from_levels(s, j)]}
            for j in range(1, top + 3)]})
    st, d2, q = K.exact_block(1, 3)
    det = (q[0][0] * q[1][1] - q[0][1] * q[1][0]) * d2[0] * d2[1]
    legacy, _ = K.legacy_section()
    with mp.workdps(30):
        contour = []
        for n in (1, 2):
            for a, c in (("hh", "hh"), ("gg", "gg"), ("pp", "pp"), ("hh", "pp"), ("gg", "pp"), ("pp", "gg")):
                theta = mp.mpf("0.8")
                left, right = K.numeric_factors(a, c, theta)
                r = mp.mpf("0.25")
                acc = sum(K.m4_open_product(n + r * mp.expjpi(2 * mp.mpf(k) / 48), theta, left, right)
                          * r * mp.expjpi(2 * mp.mpf(k) / 48) for k in range(48)) / 48
                target = K.analytic_residue(a, c, n, theta)
                contour.append(float(abs(acc - target) / abs(target)))
    return {"fixed": fixed, "smeared": smeared, "klt_det_n1_J3": [det.numerator, det.denominator],
            "gram_defect": 0.0, "contour": contour, "legacy": legacy}


def four_flags(four):
    """The four-point part of verdict.h2_flags, using the frozen reducer's own helpers."""
    fixed = four["fixed"]
    assert [row["n"] for row in fixed] == D["levels"]
    coupled_fixed = True
    for row in fixed:
        n, blocks = row["n"], row["blocks"]
        assert [b["J"] for b in blocks] == list(range(1, 2 * n + 5))
        level_size, trace = 0.0, 0.0
        for b in blocks:
            psd, _, size = V.check_block(b, b["J"], True)
            if b["J"] <= 2 * n + 2:
                coupled_fixed &= psd
                level_size = max(level_size, size)
                trace += sum(b["matrix"][i][i] for i in range(len(b["states"])))
        assert trace > 0
        for b in blocks[2 * n + 2:]:
            assert all(V.rational(v) == 0 for r in b["exact"] for v in r)
            assert all(abs(v) <= D["beyond_relative"] * level_size for r in b["matrix"] for v in r)
    coupled_smeared = True
    assert [row["s"] for row in four["smeared"]] == D["smeared_s"]
    for row in four["smeared"]:
        levels = [n for n in range(1, 1000) if 1.0 < row["s"] / n < 2.5]
        assert row["levels"] == levels
        top = 2 * levels[-1] + 2
        assert [b["J"] for b in row["blocks"]] == list(range(1, top + 3))
        level_size = 0.0
        for b in row["blocks"]:
            psd, _, size = V.check_block(b, b["J"], False)
            if b["J"] <= top:
                coupled_smeared &= psd
                level_size = max(level_size, size)
        assert level_size > 0
        for b in row["blocks"][top:]:
            assert all(abs(V.number(v)) <= D["beyond_relative"] * level_size for r in b["matrix"] for v in r)
    legacy = four["legacy"]
    legacy_ok = [V.integer(v) for v in legacy["det_n1_J3"]] == D["legacy_det_n1_J3"]
    legacy_ok &= all(abs(V.number(x) - y) <= D["legacy_tolerance"]
                     for r, ref in zip(legacy["minima"], D["legacy_minima"]) for x, y in zip(r, ref))
    det = [V.integer(v) for v in four["klt_det_n1_J3"]]
    block = fixed[0]["blocks"][2]
    q = [[V.rational(v) for v in r] for r in block["exact"]]
    scaled = float(V.determinant(q)) * math.prod(v * v for v in block["scale"])
    assert math.isclose(det[0] / det[1], scaled, rel_tol=1e-9)
    assert len(four["contour"]) >= D["contour_min"] and max(map(V.residual, four["contour"])) <= D["contour_tolerance"]
    return {"coupled_fixed": coupled_fixed, "coupled_smeared": coupled_smeared, "legacy_control": legacy_ok,
            "factorization": V.residual(four["gram_defect"]) <= D["gram_tolerance"] and det[0] > 0}


def test_reducer_checks_pass_on_fast_section():
    four = fast_four()
    assert four["klt_det_n1_J3"] == [1, 72]
    assert four_flags(four) == {"coupled_fixed": True, "coupled_smeared": True,
                                "legacy_control": True, "factorization": True}


def test_direct_smeared_projection_matches_level_sum():
    levels, blocks, _ = K.smeared_direct(1.5, m=6, depth="0.15", prec=30)
    assert levels == [1]
    for j, st, mat in blocks:
        ref = K.smeared_from_levels(1.5, j)
        size = max(abs(float(v)) for r in ref for v in r) or 1.0
        assert max(float(abs(mat[i][k] - ref[i][k])) for i in range(len(st)) for k in range(len(st))) < 1e-20 * size
        if j <= 4:
            psd, _, _ = V.check_block({"J": j, "states": st, "matrix": [[float(v) for v in r] for r in mat]}, j, False)
            assert psd


def test_written_section_if_present():
    path = HERE / "results" / "spark_payload.json"
    if not path.exists():
        pytest.skip("results/spark_payload.json not harvested yet")
    four = V.parse(path.read_bytes())["h2"]["four"]
    assert four_flags(four) == {"coupled_fixed": True, "coupled_smeared": True,
                                "legacy_control": True, "factorization": True}
    assert four["gram_defect"] <= 1e-30 and four["klt_det_n1_J3"] == [1, 72]
    assert json.dumps(four, allow_nan=False)
